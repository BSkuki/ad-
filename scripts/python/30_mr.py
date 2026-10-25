"""
30_mr.py — Phase 5: 两样本孟德尔随机化 (菌群属 -> AD), 全离线。

暴露: MiBioGen all-hits (p<1e-4, 211 taxa, 18309 欧洲人)
      molgenis26.gcc.rug.nl/downloads/MiBioGen/MBG.allHits.p1e4.txt
结局: Bellenguez 2022 AD GWAS (GCST90027158, harmonised, 487,511 欧洲人)

流程:
  1. 工具变量选择: 每 taxon 取 p<5e-8; 不足则放宽至 1e-5 并标记
  2. 距离剪枝代替 LD clumping (500 kb, 保留 p 最小者) — 本机无 PLINK/1000G
  3. 按 rsID 对齐结局, 统一效应等位基因; 丢弃回文/模糊 SNP
  4. 估计: IVW(固定+乘性随机效应)、MR-Egger、加权中位数、加权众数
  5. 敏感性: Cochran Q / I²、Egger 截距、留一法、F 统计量
  6. 跨 taxon BH-FDR

输出:
  results/mr/mr_all_taxa.tsv        全部 taxon 的估计
  results/mr/mr_candidates.tsv      Phase 3 候选菌的 MR 结果
  results/mr/mr_harmonised.tsv      用于 MR 的 SNP 对 (可溯源)
  results/mr/mr_summary.tsv         汇总指标

用法:
  python -I scripts/python/30_mr.py
  python -I scripts/python/30_mr.py --min-snps 1     # 放宽到单 SNP (仅探索)
"""
import argparse
import csv
import gzip
import io
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
MR = os.path.join(ROOT, "data", "mr")
OUT = os.path.join(ROOT, "results", "mr")
TAB = os.path.join(ROOT, "results", "tables")

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

P_STRICT = 5e-8
P_RELAX = 1e-5
# 距离剪枝窗口。没有 LD 参考面板, 用"同一染色体内窗口只留 p 最小者"近似 LD 独立。
# 实测 (MBG.allHits.p1e4.txt, 131 个 genus taxon, p<1e-5):
#     kb=  500 -> 1764 个 SNP, 中位 13 SNP/taxon
#     kb=10000 -> 1699 个 SNP, 中位 13 SNP/taxon   (只少 3.7%)
# 说明 MiBioGen 的 p<1e-5 命中本身就很分散、不在紧密 LD 块里, 故窗口从 500 kb 放宽到
# 10 Mb 几乎不改变工具变量集。取文献常规值 10 Mb; 500 kb 的结果可作敏感性对照。
#
# 另一个实测结论: **p<5e-8 对属水平几乎不可用** —— 131 个 genus taxon 里只有 **1 个**
# 能凑出 >=2 个独立 SNP。故属水平 MR 事实上只能走 p<1e-5, 与文献一致。
# select_instruments() 的"先严后宽"因此对 130/131 个 taxon 都会落到放宽档。
CLUMP_KB = 10000
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


# ---------------------------------------------------------------- 工具函数
def mkey(name):
    """MiBioGen / SILVA 属名 -> 可比的字母数字 key。

    MiBioGen: 'genus..Eubacteriumeligensgroup.id.14372'
              -> 去前缀/后缀 -> 'eubacterium eligens group' -> 'eubacteriumeligens'
    SILVA:    '[Eubacterium] eligens group' -> 'eubacteriumeligens'
    """
    s = str(name)
    s = re.sub(r"\.id\.\d+$", "", s)
    s = re.sub(r"^(genus|family|order|class|phylum|species)\.+", "", s)
    s = s.lower()
    s = re.sub(r"[^a-z0-9]+", "", s)
    s = re.sub(r"group$", "", s)
    return s


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def is_palindromic(a, b):
    return (COMPLEMENT.get(a) == b) and (COMPLEMENT.get(b) == a)


# ---------------------------------------------------------------- 1. 暴露
def load_exposure():
    path = os.path.join(MR, "MBG.allHits.p1e4.txt")
    df = pd.read_csv(path, sep="\t")
    df = df.rename(columns={
        "bac": "taxon", "rsID": "rsid", "ref.allele": "oa",
        "eff.allele": "ea", "beta": "beta", "SE": "se",
        "P.weightedSumZ": "p", "N": "n", "chr": "chr", "bp": "bp",
    })
    for c in ("rsid", "oa", "ea"):
        df[c] = df[c].astype(str).str.strip().str.strip('"')
    # 等位基因统一大写
    df["oa"] = df["oa"].str.upper()
    df["ea"] = df["ea"].str.upper()
    df["taxon"] = df["taxon"].astype(str)
    df["level"] = df["taxon"].str.split(".").str[0]
    df["tkey"] = [mkey(t) for t in df["taxon"]]
    df["n_snps_taxon"] = df.groupby("taxon")["rsid"].transform("size")
    print(f"[暴露] MiBioGen: {len(df):,} 行 | {df.taxon.nunique()} taxa "
          f"(genus {(df.level=='genus').sum():,} 行)")
    return df


def select_instruments(ex, min_snps):
    """每个 taxon 选工具变量: 严格阈值 -> 放宽 -> 距离剪枝。"""
    rows = []
    for taxon, sub in ex.groupby("taxon", sort=False):
        for thr, tag in ((P_STRICT, "p<5e-8"), (P_RELAX, "p<1e-5")):
            sel = sub[sub["p"] < thr].copy()
            if len(sel) >= min_snps:
                break
        else:
            continue
        sel = sel.sort_values("p")
        # 距离剪枝: 同一染色体 500 kb 窗口内只保留 p 最小者
        keep = []
        for chrom, g in sel.groupby("chr", sort=False):
            g = g.sort_values("p")
            chosen = []
            for _, r in g.iterrows():
                if all(abs(r["bp"] - c["bp"]) > CLUMP_KB * 1000 for c in chosen):
                    chosen.append(r)
            keep.extend(chosen)
        sel = pd.DataFrame(keep)
        sel["threshold"] = tag
        rows.append(sel)
    inst = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    print(f"[暴露] 工具变量: {len(inst):,} SNP-taxon 对 | "
          f"{inst.taxon.nunique()} taxa 有可用工具 | 中位 SNP 数 "
          f"{inst.groupby('taxon').size().median():.0f}")
    return inst


# ---------------------------------------------------------------- 2. 结局
def detect_cols(path):
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
    print(f"[结局] 列 ({len(hdr)}): {', '.join(hdr[:14])}{' ...' if len(hdr)>14 else ''}")

    def pick(*cands):
        for c in cands:
            if c in hdr:
                return c
        return None

    m = {
        "rsid": pick("hm_rsid", "all_rsid", "rsid", "SNP", "rs_id"),
        "ea": pick("hm_effect_allele", "all_effect_allele", "effect_allele", "EA"),
        "oa": pick("hm_other_allele", "all_other_allele", "other_allele", "NEA", "OA"),
        "beta": pick("hm_beta", "all_beta", "beta", "BETA"),
        "se": pick("hm_standard_error", "all_standard_error", "standard_error", "SE"),
        "eaf": pick("hm_effect_allele_frequency", "all_effect_allele_frequency",
                    "effect_allele_frequency", "EAF", "FRQ_A_"),
        "ci_lo": pick("hm_ci_lower", "all_ci_lower", "ci_lower", "CI_lower"),
        "ci_hi": pick("hm_ci_upper", "all_ci_upper", "ci_upper", "CI_upper"),
        "or": pick("hm_odds_ratio", "all_odds_ratio", "odds_ratio", "OR"),
    }
    if not m["rsid"] or not m["ea"] or not m["oa"]:
        raise SystemExit(f"[error] 无法识别关键列, 表头: {hdr}")

    # SE 的来源: 优先显式 SE 列; 没有就用置信区间反推。
    #
    # 已知事实 (2026-10-22 在 GCST90027158 上实测前 30 万有效行):
    #   * 本文件**没有** hm_standard_error, 但**有** standard_error, 所以 pick() 会
    #     落到 standard_error —— 即 "harmonised 的 beta" 配 "未 harmonised 的 SE"。
    #     这**是安全的**: 实测 |hm_beta| == |beta| 占 100.00%, 即 GWAS Catalog 的
    #     调和只翻符号、不重新标定; 而翻转等位基因不改变 SE。故两者同尺度可配对。
    #     (但 hm_beta 与 beta **同号只有 62.8%** —— 所以必须用 hm_ 那一组的等位基因
    #      去配 hm_beta, 不能混用两组, 否则符号错一半、MR 结果纯属噪声。)
    #   * 用 CI 反推的 SE 与 standard_error 相对差中位 0.09%、P95 1.3%, 差异来自
    #     文件里 CI 只保留 3 位小数。二者互为校验。
    if m["se"] is None:
        if m["ci_lo"] and m["ci_hi"]:
            # 二分类结局的 hm_ci_* 是 **OR 区间** (与 hm_odds_ratio 同尺度),
            # 而 hm_beta 是 log(OR), 故 SE 必须在对数尺度上算:
            #   se = (ln(hi) - ln(lo)) / (2 * 1.959964)
            # 用算术尺度会把 SE 高估数倍, 直接毁掉整个 MR。
            m["se_from_ci"] = "log" if m["or"] else "linear"
            print(f"[结局] 无标准误列 -> 由置信区间反推 "
                  f"({'对数尺度(log OR)' if m['se_from_ci']=='log' else '线性尺度'}), "
                  f"CI = {m['ci_lo']} / {m['ci_hi']}")
        else:
            raise SystemExit("[error] 既无标准误列也无置信区间列, 无法得到 SE")
    return m, hdr


Z_975 = 1.959963984540054


def load_outcome(path, wanted_rsids):
    cols, hdr = detect_cols(path)
    # 只把这些**列名**键映射到下标; cols 里还可能有 se_from_ci 这类非列名键,
    # 一并索引会 KeyError。
    idx = {k: hdr.index(cols[k])
           for k in ("rsid", "ea", "oa", "beta", "se", "eaf", "ci_lo", "ci_hi")
           if cols.get(k)}
    use_or = cols["beta"] is None
    or_col = None
    if use_or:
        for c in ("hm_odds_ratio", "all_odds_ratio", "odds_ratio", "OR"):
            if c in hdr:
                or_col = hdr.index(c)
                break
        if or_col is None:
            raise SystemExit("[error] 既无 beta 也无 odds_ratio")

    rows = []
    n_lines = 0
    n_bad_se = 0
    with gzip.open(path, "rt") as f:
        next(f)
        for line in f:
            n_lines += 1
            parts = line.rstrip("\n").split("\t")
            rs = parts[idx["rsid"]]
            if rs not in wanted_rsids:
                continue
            try:
                if use_or:
                    orv = float(parts[or_col])
                    if not np.isfinite(orv) or orv <= 0:
                        continue
                    beta, se = np.log(orv), np.nan
                else:
                    beta = float(parts[idx["beta"]])
                    se = np.nan
                    if "se" in idx:
                        se = float(parts[idx["se"]])
                    elif cols.get("se_from_ci"):
                        lo = float(parts[idx["ci_lo"]])
                        hi = float(parts[idx["ci_hi"]])
                        if not (np.isfinite(lo) and np.isfinite(hi) and lo > 0 and hi > lo):
                            n_bad_se += 1
                            continue
                        if cols["se_from_ci"] == "log":
                            se = (np.log(hi) - np.log(lo)) / (2 * Z_975)
                        else:
                            se = (hi - lo) / (2 * Z_975)
                        # 反推的 SE 必须为正, 否则该 SNP 无法进入 MR
                        if not (np.isfinite(se) and se > 0):
                            n_bad_se += 1
                            continue
                row = {
                    "rsid": rs,
                    "ea": parts[idx["ea"]].upper(),
                    "oa": parts[idx["oa"]].upper(),
                    "beta_ad": beta,
                    "se_ad": se,
                }
                if "eaf" in idx:
                    try:
                        row["eaf"] = float(parts[idx["eaf"]])
                    except (ValueError, TypeError):
                        row["eaf"] = np.nan
                rows.append(row)
            except (ValueError, IndexError):
                continue

    out = pd.DataFrame(rows)
    if use_or:
        # 只有 OR 时用 CI 反推 SE; 若无 CI 则该 SNP 无法做 MR
        print("[结局] 仅发现 odds_ratio, 需要用 CI 反推 SE")
    if n_bad_se:
        print(f"[结局] {n_bad_se:,} 个 SNP 的 CI 无效, 已剔除")
    if len(out) and out["se_ad"].isna().all():
        raise SystemExit("[error] 所有命中 SNP 的 SE 都是 NA —— 列识别有误, 中止")
    print(f"[结局] 扫描 {n_lines:,} 行 | 命中目标 rsID {len(out):,} / {len(wanted_rsids):,}")
    return out


def load_mibg_eaf():
    """从 MiBioGen 属水平全 summary stats 中取每个 SNP 的效应等位基因频率。

    有这个才能正确处理回文 SNP (A/T、C/G): 光靠等位基因匹配无法判链,
    但如果暴露与结局的 EAF 同侧 (>0.5 或 <0.5), 说明链一致, 可保留;
    跨 0.5 则需翻转; 接近 0.5 (0.42–0.58) 无法判定, 必须丢弃。
    没有这个文件时全部回文 SNP 只能丢弃, 会大幅削弱工具变量。
    """
    zp = os.path.join(MR, "MiBioGen_QmbQTL_summary_genus.zip")
    if not os.path.exists(zp):
        print("[暴露EAF] 无 MiBioGen genus zip — 回文 SNP 将全部丢弃 (保守)")
        return None
    import zipfile
    try:
        z = zipfile.ZipFile(zp)
    except zipfile.BadZipFile:
        print("[暴露EAF] MiBioGen genus zip 损坏/未下载完 — 回文 SNP 将全部丢弃")
        return None

    frames = []
    for name in z.namelist():
        try:
            with z.open(name) as fh:
                d = pd.read_csv(io.TextIOWrapper(fh, encoding="utf-8", errors="replace"),
                                sep="\t", low_memory=False)
        except Exception as e:                                  # noqa: BLE001
            print(f"[暴露EAF] 跳过 {name}: {e}")
            continue
        cols = {c.lower(): c for c in d.columns}
        rs = cols.get("rsid") or cols.get("rs_id") or cols.get("markername")
        eaf = (cols.get("eaf") or cols.get("effect_allele_frequency")
               or cols.get("freq") or cols.get("maf"))
        ea = cols.get("eff.allele") or cols.get("effect_allele") or cols.get("a1")
        if rs is None or eaf is None:
            print(f"[暴露EAF] {name}: 找不到 rsID/EAF 列 ({list(d.columns)[:8]})")
            continue
        sub = pd.DataFrame({"rsid": d[rs].astype(str).str.strip(), "eaf_exp": d[eaf]})
        if ea is not None:
            sub["ea_exp"] = d[ea].astype(str).str.strip().str.upper()
        sub["_file"] = name
        frames.append(sub)
    if not frames:
        print("[暴露EAF] 未能从 zip 中解析出 EAF")
        return None
    e = pd.concat(frames, ignore_index=True)
    e = e.dropna(subset=["eaf_exp"])
    # 同一 rsID 可能在多个 taxon 里出现; 取众数附近的取值即可 (EAF 与 taxon 无关)
    e = e.groupby("rsid", as_index=False).agg(
        eaf_exp=("eaf_exp", "median"),
        ea_exp=("ea_exp", "first"))
    print(f"[暴露EAF] 解析出 {len(e):,} 个 SNP 的暴露侧等位基因频率")
    return e


# ---------------------------------------------------------------- 3. 调和
def harmonise(inst, out, eaf=None):
    m = inst.merge(out, on="rsid", how="inner", suffixes=("_x", "_y"))
    print(f"[调和] rsID 匹配上: {len(m):,} / {len(inst):,} 个暴露工具变量")

    if eaf is not None:
        m = m.merge(eaf, on="rsid", how="left")

    # 等位基因对齐
    def align(r):
        if r["ea_x"] == r["ea_y"] and r["oa_x"] == r["oa_y"]:
            return r["beta_ad"], 1
        if r["ea_x"] == r["oa_y"] and r["oa_x"] == r["ea_y"]:
            return -r["beta_ad"], -1
        return np.nan, 0

    res = m.apply(align, axis=1, result_type="expand")
    m["beta_ad_aligned"] = res[0]
    m["flip"] = res[1]

    n0 = len(m)
    m = m[m["flip"] != 0].copy()
    print(f"[调和] 等位基因一致/可翻转: {len(m):,} (丢弃 {n0-len(m):,})")

    m["palindromic"] = [is_palindromic(a, b) for a, b in zip(m["ea_x"], m["oa_x"])]
    n_pal = int(m["palindromic"].sum())
    dropped_pal = n_pal
    if n_pal:
        if eaf is not None and "eaf_exp" in m.columns and "eaf" in m.columns:
            # 用两侧 EAF 是否同侧来判链
            e1 = m["eaf_exp"].astype(float)
            e2 = m["eaf"].astype(float)
            both_hi = (e1 > 0.5) & (e2 > 0.5)
            both_lo = (e1 <= 0.5) & (e2 <= 0.5)
            ambiguous = (~both_hi) & (~both_lo)          # 跨 0.5 -> 链不一致, 需翻转结局
            near_half = ((e1 - 0.5).abs() < 0.08) | ((e2 - 0.5).abs() < 0.08)
            keep_pal = m["palindromic"] & (both_hi | both_lo) & ~near_half
            # 跨 0.5 的: 翻转结局 beta 后保留
            flip_pal = m["palindromic"] & ambiguous & ~near_half
            m.loc[flip_pal, "beta_ad_aligned"] = -m.loc[flip_pal, "beta_ad_aligned"]
            keep = (~m["palindromic"]) | keep_pal | flip_pal
            dropped_pal = n_pal - int((keep_pal | flip_pal).sum())
            print(f"[调和] 回文 SNP: {n_pal:,} 个 (EAF 判链) -> 保留 "
                  f"{int((keep_pal|flip_pal).sum()):,} (其中翻转 "
                  f"{int(flip_pal.sum()):,}), 因接近 0.5 丢弃 {dropped_pal:,}")
            m = m[keep].copy()
        else:
            m = m[~m["palindromic"]].copy()
            print(f"[调和] 丢弃回文 SNP: {n_pal:,} (无暴露侧 EAF, 无法判链)")

    m = m[np.isfinite(m["beta_ad_aligned"]) & np.isfinite(m["se_ad"])].copy()
    m["wald"] = m["beta_ad_aligned"] / m["beta"]
    m["wald_se"] = np.abs(m["se_ad"] / m["beta"])
    print(f"[调和] 最终可用 SNP-taxon 对: {len(m):,} | {m.taxon.nunique()} taxa")
    return m


# ---------------------------------------------------------------- 4. 估计
def ivw(bx, by, sx, sy):
    w = 1.0 / (sy ** 2 / bx ** 2)          # 1 / se_wald^2
    theta = np.sum(w * (by / bx)) / np.sum(w)
    se_fixed = np.sqrt(1.0 / np.sum(w))
    q = np.sum(w * (by / bx - theta) ** 2)
    df = len(bx) - 1
    # 乘性随机效应: Q > df 时膨胀
    phi = max(1.0, q / df) if df > 0 else 1.0
    se_re = se_fixed * np.sqrt(phi)
    i2 = max(0.0, (q - df) / q) * 100 if q > 0 else 0.0
    return theta, se_fixed, se_re, q, df, i2


def egger(bx, by, sy):
    """加权线性回归 beta_y ~ beta_x, 权重 1/se_y^2; 截距 = 定向多效性。"""
    w = 1.0 / sy ** 2
    X = np.column_stack([np.ones_like(bx), bx])
    W = np.diag(w)
    try:
        XtWX = X.T @ W @ X
        cov = np.linalg.inv(XtWX)
        coef = cov @ (X.T @ W @ by)
        resid = by - X @ coef
        dof = max(len(bx) - 2, 1)
        sigma2 = (w * resid ** 2).sum() / dof
        se = np.sqrt(np.diag(cov) * sigma2)
        return coef[1], se[1], coef[0], se[0]
    except np.linalg.LinAlgError:
        return np.nan, np.nan, np.nan, np.nan


def weighted_median(bx, by, sy, n_boot=2000, seed=1):
    """Bowden 2015 加权中位数; SE 用 bootstrap。"""
    ratio = by / bx
    w = 1.0 / (sy ** 2 / bx ** 2)
    w = w / w.sum()
    order = np.argsort(ratio)
    r, cw = ratio[order], np.cumsum(w[order])
    def wm(r_, cw_):
        k = np.searchsorted(cw_, 0.5)
        if k == 0:
            return r_[0]
        if k >= len(r_):
            return r_[-1]
        return (r_[k - 1] + r_[k]) / 2.0
    est = wm(r, cw)
    rng = np.random.default_rng(seed)
    n = len(bx)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        rr, ww = ratio[idx], w[idx]
        ww = ww / ww.sum()
        o = np.argsort(rr)
        boots[i] = wm(rr[o], np.cumsum(ww[o]))
    return est, float(np.std(boots, ddof=1))


def weighted_mode(bx, by, sy, n_boot=2000, seed=2):
    """Hartwig 2017 众数估计, 带宽 phi=1。"""
    def mode_est(ratio, w, phi=1.0):
        kde = np.array([np.sum(w * np.exp(-0.5 * ((ratio - r0) / phi) ** 2))
                        for r0 in ratio])
        return ratio[np.argmax(kde)]
    ratio = by / bx
    w = 1.0 / (sy ** 2 / bx ** 2)
    w = w / w.sum()
    est = mode_est(ratio, w)
    rng = np.random.default_rng(seed)
    n = len(bx)
    boots = np.empty(n_boot)
    for i in range(n_boot):
        idx = rng.integers(0, n, n)
        ww = w[idx] / w[idx].sum()
        boots[i] = mode_est(ratio[idx], ww)
    return est, float(np.std(boots, ddof=1))


def per_taxon(g):
    bx = g["beta"].values
    by = g["beta_ad_aligned"].values
    sx = g["se"].values
    sy = g["se_ad"].values
    J = len(bx)
    f_stat = float(np.sum(bx ** 2 / sx ** 2) / J)

    theta, se_f, se_re, q, df, i2 = ivw(bx, by, sx, sy)
    p_ivw = 2 * (1 - _norm_cdf(abs(theta / se_re))) if se_re > 0 else np.nan
    p_ivw_f = 2 * (1 - _norm_cdf(abs(theta / se_f))) if se_f > 0 else np.nan

    eg_b, eg_se, eg_a, eg_a_se = (np.nan,) * 4
    p_eg = p_eg_int = np.nan
    if J >= 3:
        eg_b, eg_se, eg_a, eg_a_se = egger(bx, by, sy)
        if np.isfinite(eg_b) and eg_se > 0:
            p_eg = 2 * (1 - _norm_cdf(abs(eg_b / eg_se)))
        if np.isfinite(eg_a) and eg_a_se > 0:
            p_eg_int = 2 * (1 - _norm_cdf(abs(eg_a / eg_a_se)))

    wm_b = wm_se = wmode_b = wmode_se = np.nan
    p_wm = p_wmode = np.nan
    if J >= 3:
        try:
            wm_b, wm_se = weighted_median(bx, by, sy)
            p_wm = 2 * (1 - _norm_cdf(abs(wm_b / wm_se))) if wm_se > 0 else np.nan
        except Exception:
            pass
        if J >= 4:
            try:
                wmode_b, wmode_se = weighted_mode(bx, by, sy)
                p_wmode = 2 * (1 - _norm_cdf(abs(wmode_b / wmode_se))) if wmode_se > 0 else np.nan
            except Exception:
                pass

    p_q = 1 - _chisq_cdf(q, df) if df > 0 else np.nan

    return pd.Series({
        "n_snp": J, "threshold": g["threshold"].iloc[0], "F_stat": f_stat,
        "ivw_beta": theta, "ivw_se_fixed": se_f, "ivw_se_re": se_re,
        "ivw_p": p_ivw, "ivw_p_fixed": p_ivw_f,
        "ivw_or": np.exp(theta),
        "ivw_or_lo": np.exp(theta - 1.96 * se_re),
        "ivw_or_hi": np.exp(theta + 1.96 * se_re),
        "egger_beta": eg_b, "egger_se": eg_se, "egger_p": p_eg,
        "egger_intercept": eg_a, "egger_intercept_se": eg_a_se,
        "egger_intercept_p": p_eg_int,
        "wmedian_beta": wm_b, "wmedian_se": wm_se, "wmedian_p": p_wm,
        "wmode_beta": wmode_b, "wmode_se": wmode_se, "wmode_p": p_wmode,
        "Q": q, "Q_df": df, "Q_p": p_q, "I2_pct": i2,
        "dir_consistent": _dir_consistent([theta, eg_b, wm_b, wmode_b]),
    })


def _dir_consistent(vals):
    v = [x for x in vals if x is not None and np.isfinite(x)]
    if len(v) < 2:
        return np.nan
    return bool(all(x > 0 for x in v) or all(x < 0 for x in v))


def _norm_cdf(z):
    from math import erfc, sqrt
    return 0.5 * erfc(-z / sqrt(2))


def _chisq_cdf(x, k):
    """卡方 CDF, k 自由度, 用正则化下不完全 gamma (纯 Python 避免额外依赖)。"""
    if x <= 0:
        return 0.0
    from math import exp, lgamma, log
    a, xx = k / 2.0, x / 2.0
    if xx < a + 1:
        term = 1.0 / a
        s = term
        n = a
        for _ in range(500):
            n += 1
            term *= xx / n
            s += term
            if abs(term) < abs(s) * 1e-14:
                break
        return s * exp(-xx + a * log(xx) - lgamma(a))
    # 连分数 (上不完全 gamma)
    tiny = 1e-300
    b = xx + 1 - a
    c = 1 / tiny
    d = 1 / b if abs(b) > tiny else 1 / tiny
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        if abs(d) < tiny:
            d = tiny
        c = b + an / c
        if abs(c) < tiny:
            c = tiny
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-14:
            break
    return 1 - exp(-xx + a * log(xx) - lgamma(a)) * h


# ---------------------------------------------------------------- 5. 留一法
def leave_one_out(g):
    bx, by = g["beta"].values, g["beta_ad_aligned"].values
    sx, sy = g["se"].values, g["se_ad"].values
    base = ivw(bx, by, sx, sy)[0]
    rows = []
    for i in range(len(bx)):
        m = np.ones(len(bx), bool)
        m[i] = False
        t = ivw(bx[m], by[m], sx[m], sy[m])[0]
        rows.append({"dropped_rsid": g["rsid"].values[i], "ivw_beta": t,
                     "delta": t - base})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-snps", type=int, default=3)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--no-eaf", action="store_true",
                    help="不用 MiBioGen 等位基因频率, 回文 SNP 全部丢弃 (保守对照)")
    args = ap.parse_args()

    os.makedirs(OUT, exist_ok=True)
    ad_path = os.path.join(MR, "GCST90027158_AD_h.tsv.gz")
    if not os.path.exists(ad_path):
        print("[error] 缺 AD GWAS: " + ad_path)
        return 1

    ex = load_exposure()
    inst = select_instruments(ex, args.min_snps)
    if inst.empty:
        print("[error] 无可用工具变量")
        return 1

    wanted = set(inst["rsid"])
    out = load_outcome(ad_path, wanted)
    if out.empty:
        print("[error] 结局中未匹配到任何 rsID")
        return 1

    eaf = None if args.no_eaf else load_mibg_eaf()
    harm = harmonise(inst, out, eaf=eaf)
    harm.to_csv(os.path.join(OUT, "mr_harmonised.tsv"), sep="\t",
                index=False, float_format="%.6g")
    if harm.empty:
        print("[error] 调和后无可用 SNP")
        return 1

    print("\n[估计] 逐 taxon MR ...")
    res = (harm.groupby("taxon", sort=False)
           .filter(lambda g: len(g) >= args.min_snps)
           .groupby("taxon", sort=False)
           .apply(per_taxon, include_groups=False)
           .reset_index())
    res["level"] = res["taxon"].str.split(".").str[0]
    res["tkey"] = [mkey(t) for t in res["taxon"]]
    res["fdr_ivw"] = bh(res["ivw_p"].values)
    res["fdr_egger"] = bh(res["egger_p"].fillna(1).values)
    res["significant"] = res["fdr_ivw"] < args.fdr
    res = res.sort_values("ivw_p")
    res.to_csv(os.path.join(OUT, "mr_all_taxa.tsv"), sep="\t",
               index=False, float_format="%.6g")
    print(f"[估计] {len(res)} taxa 完成 MR -> results/mr/mr_all_taxa.tsv")

    # 留一法: 只对 FDR 显著者 (省时间)
    sig = res[res["significant"]]
    loo_rows = []
    for t in sig["taxon"]:
        g = harm[harm["taxon"] == t]
        l = leave_one_out(g)
        l["taxon"] = t
        loo_rows.append(l)
    if loo_rows:
        pd.concat(loo_rows).to_csv(os.path.join(OUT, "mr_leave_one_out.tsv"),
                                   sep="\t", index=False, float_format="%.6g")
        print(f"[留一法] {len(sig)} 个显著 taxon -> results/mr/mr_leave_one_out.tsv")

    # ---- 候选菌的 MR ----
    cand_hits = {}
    for fn, lab in (("candidates_protective.tsv", "protective"),
                    ("candidates_risk.tsv", "risk")):
        p = os.path.join(TAB, fn)
        if os.path.exists(p):
            c = pd.read_csv(p, sep="\t")
            cand_hits[lab] = set(mkey(x) for x in c["genus"])
    if cand_hits:
        allc = set().union(*cand_hits.values())
        cr = res[res["tkey"].isin(allc)].copy()
        cr["candidate_role"] = cr["tkey"].map(
            lambda k: "+".join(sorted(l for l, s in cand_hits.items() if k in s)))
        cr.to_csv(os.path.join(OUT, "mr_candidates.tsv"), sep="\t",
                  index=False, float_format="%.6g")
        print(f"[候选菌] {len(cr)}/{len(allc)} 个候选属能进入 MR "
              f"(需 >= {args.min_snps} 个工具变量)")
        if len(cr):
            cols = ["taxon", "candidate_role", "n_snp", "ivw_beta", "ivw_p",
                    "fdr_ivw", "egger_p", "wmedian_p", "dir_consistent", "I2_pct"]
            print(cr[cols].head(25).to_string(index=False))

    pd.DataFrame([
        {"metric": "n_taxa_total", "value": ex.taxon.nunique()},
        {"metric": "n_taxa_with_instruments", "value": inst.taxon.nunique()},
        {"metric": "n_taxa_tested", "value": len(res)},
        {"metric": "n_snp_taxon_pairs", "value": len(harm)},
        {"metric": "n_taxa_fdr_sig", "value": int(res["significant"].sum())},
        {"metric": "n_genera_tested", "value": int((res.level == "genus").sum())},
        {"metric": "median_F_stat", "value": float(res["F_stat"].median())},
    ]).to_csv(os.path.join(OUT, "mr_summary.tsv"), sep="\t", index=False)

    print("\n=== MR 结论 (FDR<0.05, top 20) ===")
    if len(res[res.significant]):
        cols = ["taxon", "n_snp", "ivw_beta", "ivw_p", "fdr_ivw", "egger_p",
                "egger_intercept_p", "wmedian_p", "dir_consistent", "I2_pct"]
        print(res[res.significant][cols].head(20).to_string(index=False))
    else:
        print("(无; 这是常见结果 — 属水平菌群对 AD 的因果证据普遍很弱)")
    return 0


if __name__ == "__main__":
    sys.exit(main())