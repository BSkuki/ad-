"""
26_species_level.py — Phase 4a: 种水平分析 (直接来自已产出的 ASV 表, 无需 WGS 工具链)。

依据: DADA2 的 assignTaxonomy 在 SILVA 138.1 上给出 7 级注释 (含 Species),
      因此 AD 端天然具备种水平信息。用它回答"候选属里是哪个种在驱动信号"。

长寿端**也**能做种水平: GMLP 随论文提供的 LEfSe 表
  `level7_20-44_100-117vs66-85-subclass.txt` 就是种水平丰度表 (997 样本 x 1638 特征),
  由 15_gmlp_species_prepare.py 归一化。故两端都做种水平, 可直接取种级交集。
  (早期判断"GMLP 只到属"是基于它的 taxonomy.txt 只到属, 现已被该表推翻。)

**两端种名必须用同一套规则**: 见 scripts/python/_taxon_names.py。最容易出错的是
SILVA 第 7 级字段 —— 它大量是 "uncultured bacterium" 这类环境参考名 (实测是全库
最常见的取值, 139,638 次)。若照抄该字段当种名, 所有未定种 ASV 会被聚成一个巨大的
伪"种", 横跨所有属, 其差异丰度毫无意义且看不出来。故一律降为 "<属> sp."。

流程:
  1. 每个队列: ASV 表 + taxonomy -> 种水平相对丰度 (无种的种标为 "<属> sp.")
  2. 种水平差异丰度 (与 23_ad_differential.py 同法)
  3. 种水平跨队列 meta (与 24_ad_meta.py 同法)
  4. 落到 Phase 3 候选属名下的种, 单独汇总 -> "候选菌种" 清单

输出:
  results/tables/ad_<ACC>_species_stats.tsv
  results/tables/ad_meta_species.tsv
  results/tables/species_within_candidates.tsv

用法: python -I scripts/python/26_species_level.py
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = r"D:\AD_brain_gut_project"
ASV = os.path.join(ROOT, "results", "asv")
TAB = os.path.join(ROOT, "results", "tables")

MIN_PREVALENCE = 0.10
MIN_MEAN_RELAB = 1e-5
ALPHA = 0.05
MIN_COHORTS = 2

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def _load_shared():
    """按路径导入 _taxon_names.py。

    脚本用 `python -I` 运行, 而 -I 会连带启用 -P, 即**不把脚本所在目录加进
    sys.path**, 所以不能直接 `from _taxon_names import ...`。
    """
    import importlib.util
    path = os.path.join(ROOT, "scripts", "python", "_taxon_names.py")
    spec = importlib.util.spec_from_file_location("_taxon_names", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_tn = _load_shared()


# ---------------------------------------------------------------- 统计
def bh(p):
    p = np.asarray(p, float)
    n = p.size
    if n == 0:
        return p
    o = np.argsort(p)
    r = p[o] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(r, 0, 1)
    return out


def clr(mat):
    x = np.asarray(mat, float).copy()
    out = np.zeros_like(x)
    for j in range(x.shape[1]):
        col = x[:, j]
        nz = col[col > 0]
        if nz.size == 0:
            continue
        col = np.where(col > 0, col, 0.5 * nz.min())
        out[:, j] = col
    gm = np.exp(np.log(out).mean(axis=1, keepdims=True))
    return np.log(out / gm)


def cliffs_delta(a, b):
    a, b = np.asarray(a), np.asarray(b)
    gt = (a[:, None] > b[None, :]).sum()
    lt = (a[:, None] < b[None, :]).sum()
    return (gt - lt) / (a.size * b.size)


def hedges_g(a, b):
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return np.nan, np.nan
    sa, sb = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = np.sqrt(((na - 1) * sa + (nb - 1) * sb) / (na + nb - 2))
    if sp == 0:
        return np.nan, np.nan
    d = (np.mean(a) - np.mean(b)) / sp
    J = 1 - 3 / (4 * (na + nb) - 9)
    g = J * d
    se = np.sqrt((na + nb) / (na * nb) + g ** 2 / (2 * (na + nb - 3.6)))
    return g, se


def dl_random_effects(y, se):
    y, se = np.asarray(y, float), np.asarray(se, float)
    ok = np.isfinite(y) & np.isfinite(se) & (se > 0)
    y, se = y[ok], se[ok]
    k = y.size
    if k < 2:
        return (np.nan,) * 6
    w = 1.0 / se ** 2
    yf = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - yf) ** 2))
    df = k - 1
    p_Q = float(stats.chi2.sf(Q, df)) if df > 0 else np.nan
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0
    wr = 1.0 / (se ** 2 + tau2)
    return (float(np.sum(wr * y) / np.sum(wr)),
            float(np.sqrt(1.0 / np.sum(wr))), tau2, I2, Q, p_Q)


# ---------------------------------------------------------------- 种水平表
def species_relab(acc):
    d = os.path.join(ASV, acc)
    f_asv = os.path.join(d, "asv_table.tsv")
    f_tax = os.path.join(d, "taxonomy.tsv")
    if not (os.path.exists(f_asv) and os.path.exists(f_tax)):
        print(f"[skip] {acc}: 缺 asv_table/taxonomy")
        return None, None

    tax = pd.read_csv(f_tax, sep="\t")
    asv = pd.read_csv(f_asv, sep="\t")
    meta = pd.read_csv(os.path.join(d, "read_tracking.tsv"), sep="\t")

    # 等级列 = ASV, sequence 之后的所有列 (7 级)
    lvlcols = list(tax.columns[2:])
    # 归并: 去掉空串/NA
    for c in lvlcols:
        tax[c] = tax[c].replace({"": np.nan, "NA": np.nan})

    fam_c = lvlcols[4] if len(lvlcols) >= 5 else None
    gen_c = lvlcols[5] if len(lvlcols) >= 6 else None
    sp_c = lvlcols[6] if len(lvlcols) >= 7 else None

    # 种标签**必须**走 _taxon_names.species_from_fields() —— 与 GMLP 端同一套规则。
    # 旧版直接照抄 SILVA 第 7 级字段, 只排除了 "na"/"unclassified" 两个值, 于是:
    #   * "uncultured bacterium" (全库最常见, 139,638 次) 会成为**一个横跨所有属的
    #     巨大伪"种"** —— Blautia / Bacteroides / Streptococcus 的未定种 ASV 全被
    #     加在一起, 其差异丰度是多个属的平均值, 看起来却像一条正常结果;
    #   * "unidentified"、"metagenome"、"uncultured rumen bacterium" 同样漏过;
    #   * 属与种自相矛盾时 (SILVA 属 Lachnoclostridium 配种 Clostridium symbiosum)
    #     会拼出 "Lachnoclostridium symbiosum" 这种不存在的种名。
    # 共用规则后这些一律降为 "<属> sp.", 两端也能按同一种名取交集。
    sp_cache = {}
    sp_labels, gn_labels = [], []
    has_sp = bool(gen_c and sp_c)
    for i, (g_raw, s_raw) in enumerate(zip(tax[gen_c], tax[sp_c]) if has_sp
                                         else [(None, None)] * len(tax)):
        fam_raw = tax[fam_c].iloc[i] if fam_c else None
        key = (str(g_raw), str(s_raw), str(fam_raw))
        if key not in sp_cache:
            g2, e2, k2 = _tn.species_from_fields(g_raw, s_raw)
            if g2:
                gh = _tn.harmonize_genus(g2)
                sp_cache[key] = (_tn.format_species(gh, e2, k2), gh)
            elif isinstance(fam_raw, str) and fam_raw.strip():
                # 属都定不到 -> 退到 "<科>_unclassified"。
                # 必须保留这一步: 否则这些 reads 全落进单个 "unclassified" 桶,
                # 既与 22_dada2_denoise.R 的属表口径不一致 (那张表用的正是
                # "<科>_unclassified"), 也让种表的属标签无法与 genus_relab.tsv 对齐。
                fl = f"{fam_raw.strip()}_unclassified"
                sp_cache[key] = (fl, fl)
            else:
                sp_cache[key] = ("unclassified", "unclassified")
        sp_labels.append(sp_cache[key][0])
        gn_labels.append(sp_cache[key][1])

    tax["species_label"] = sp_labels
    tax["genus_label"] = gn_labels

    sample_cols = [c for c in asv.columns if c not in ("ASV", "sequence")]
    M = asv[sample_cols].values.astype(float)          # ASV x samples
    lab = tax.set_index("ASV").loc[asv["ASV"], "species_label"].values
    lab = np.where(pd.isna(lab), "unclassified", lab)

    # 按种标签聚合
    keys = pd.unique(lab)
    out = np.zeros((M.shape[1], len(keys)))
    for k, key in enumerate(keys):
        out[:, k] = M[lab == key, :].sum(axis=0)
    relab = pd.DataFrame(out / np.maximum(out.sum(1, keepdims=True), 1),
                         index=sample_cols, columns=keys)

    # 属 -> 种 映射
    gm = (tax[["genus_label", "species_label"]].drop_duplicates()
          .rename(columns={"genus_label": "genus", "species_label": "species"}))
    return relab, (meta, gm)


def differential(acc, relab, meta):
    m = meta[meta["group"].isin(["AD", "CTRL"])].copy()
    m = m[m["run"].isin(relab.index)]
    if m["group"].nunique() < 2 or len(m) < 10:
        print(f"[skip] {acc}: 分组不足")
        return None
    relab = relab.loc[m["run"]]
    prev = (relab > 0).mean(0)
    mean_r = relab.mean(0)
    keep = (prev >= MIN_PREVALENCE) & (mean_r >= MIN_MEAN_RELAB)
    taxa = relab.columns[keep]
    if len(taxa) < 5:
        print(f"[skip] {acc}: 通过过滤的种太少 ({len(taxa)})")
        return None
    R = relab[taxa]
    C = clr(R.values)

    is_ad = (m["group"] == "AD").values
    rows = []
    for k, t in enumerate(taxa):
        a, b = C[is_ad, k], C[~is_ad, k]
        try:
            _, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        except ValueError:
            p = np.nan
        g, seg = hedges_g(a, b)
        rows.append({
            "species": t,
            "prevalence": float(prev[t]), "mean_relab": float(mean_r[t]),
            "diff_clr": float(np.median(a) - np.median(b)),
            "p": float(p) if np.isfinite(p) else np.nan,
            "cliffs_delta": cliffs_delta(a, b),
            "hedges_g": g, "se_g": seg,
            "n_case": int(is_ad.sum()), "n_ctrl": int((~is_ad).sum()),
            "cohort": acc,
        })
    df = pd.DataFrame(rows)
    df["fdr"] = bh(df["p"].fillna(1).values)
    df["direction"] = np.where(df["diff_clr"] > 0, "AD_enriched", "AD_depleted")
    df.to_csv(os.path.join(TAB, f"ad_{acc}_species_stats.tsv"), sep="\t",
              index=False, float_format="%.6g")
    print(f"{acc}: {len(df)} 个种通过过滤 | FDR<0.05: {(df.fdr<ALPHA).sum()} "
          f"(AD 富集 {int(((df.fdr<ALPHA)&(df.diff_clr>0)).sum())}, "
          f"耗竭 {int(((df.fdr<ALPHA)&(df.diff_clr<0)).sum())})")
    return df


def main():
    accs = sorted(os.path.basename(p) for p in glob.glob(os.path.join(ASV, "PRJ*"))
                  if os.path.isdir(p))
    accs = [a for a in accs if os.path.exists(os.path.join(ASV, a, "asv_table.tsv"))]
    if not accs:
        print("[error] 尚无任何队列完成 DADA2")
        return 1
    print(f"可用队列: {', '.join(accs)}\n")

    per, maps = {}, {}
    for acc in accs:
        relab, extra = species_relab(acc)
        if relab is None:
            continue
        meta, gm = extra
        maps[acc] = gm
        d = differential(acc, relab, meta)
        if d is not None:
            per[acc] = d

    if not per:
        print("[error] 无种水平差异结果")
        return 1

    # ---- 跨队列 meta ----
    allsp = sorted(set().union(*[set(d["species"]) for d in per.values()]))
    print(f"\n跨队列种并集: {len(allsp)}")
    rows = []
    for s in allsp:
        ys, ses, cohs = [], [], []
        for acc, d in per.items():
            r = d[d["species"] == s]
            if len(r) and np.isfinite(r["hedges_g"].iloc[0]) and r["se_g"].iloc[0] > 0:
                ys.append(float(r["hedges_g"].iloc[0]))
                ses.append(float(r["se_g"].iloc[0]))
                cohs.append(acc)
        if len(ys) < MIN_COHORTS:
            continue
        pooled, sep, tau2, I2, Q, p_Q = dl_random_effects(ys, ses)
        if not np.isfinite(pooled):
            continue
        z = pooled / sep
        rows.append({
            "species": s, "k_cohorts": len(ys), "cohorts": ",".join(cohs),
            "pooled_g": pooled, "se_pooled": sep,
            "ci_lo": pooled - 1.96 * sep, "ci_hi": pooled + 1.96 * sep,
            "z": z, "p": 2 * stats.norm.sf(abs(z)),
            "tau2": tau2, "I2_pct": I2, "Q": Q, "p_Q": p_Q,
            "n_cohorts_positive": int(np.sum(np.array(ys) > 0)),
            "consistent": abs(int(np.sum(np.array(ys) > 0)) - (len(ys) - int(np.sum(np.array(ys) > 0)))) == len(ys),
            "per_cohort_g": ";".join(f"{a}={v:.3f}" for a, v in zip(cohs, ys)),
        })
    if not rows:
        print("[warn] 没有种在 >=2 个队列中可合并")
        return 1
    meta = pd.DataFrame(rows)
    meta["fdr"] = bh(meta["p"].values)
    meta["direction"] = np.where(meta["pooled_g"] > 0, "AD_enriched", "AD_depleted")
    meta = meta.sort_values("pooled_g", ascending=False)
    meta.to_csv(os.path.join(TAB, "ad_meta_species.tsv"), sep="\t",
                index=False, float_format="%.6g")
    print(f"种水平 meta: {len(meta)} 个种 | FDR<0.05: {(meta.fdr<ALPHA).sum()}")
    print(f"  AD 富集 {(meta[meta.fdr<ALPHA].direction=='AD_enriched').sum()} | "
          f"AD 耗竭 {(meta[meta.fdr<ALPHA].direction=='AD_depleted').sum()}")

    # ---- 落到候选属下的种 ----
    cand = []
    for fn, role in (("candidates_protective.tsv", "protective"),
                     ("candidates_risk.tsv", "risk")):
        p = os.path.join(TAB, fn)
        if os.path.exists(p):
            c = pd.read_csv(p, sep="\t")
            for g in c["genus"]:
                cand.append({"genus": g, "role": role})

    if cand:
        cd = pd.DataFrame(cand)
        gms = []
        for acc, gm in maps.items():
            g2 = gm.copy(); g2["cohort"] = acc
            gms.append(g2)
        allgm = pd.concat(gms, ignore_index=True)
        merged = allgm.merge(cd, on="genus", how="inner")
        # 只保留在 meta 里被检验过的种
        merged = merged[merged["species"].isin(set(meta["species"]))]
        merged = merged.merge(
            meta[["species", "pooled_g", "se_pooled", "fdr", "k_cohorts",
                  "consistent", "I2_pct", "direction"]], on="species", how="left")
        merged = merged.sort_values(["role", "pooled_g"])
        merged.to_csv(os.path.join(TAB, "species_within_candidates.tsv"),
                      sep="\t", index=False, float_format="%.6g")
        print(f"\n候选属下的种: {merged['species'].nunique()} 个 "
              f"(覆盖 {merged['genus'].nunique()} 个候选属)")
        if len(merged):
            print(merged.drop_duplicates("species")[
                ["genus", "species", "role", "pooled_g", "fdr", "k_cohorts"]
            ].head(30).to_string(index=False))
    else:
        print("\n[warn] 尚无 Phase 3 候选表, 跳过候选属下的种汇总")

    pd.DataFrame([
        {"metric": "n_cohorts", "value": len(per)},
        {"metric": "n_species_meta", "value": len(meta)},
        {"metric": "n_species_fdr_sig", "value": int((meta.fdr < ALPHA).sum())},
        {"metric": "n_species_consistent_sig",
         "value": int(((meta.fdr < ALPHA) & meta.consistent).sum())},
        {"metric": "median_I2_species", "value": float(meta["I2_pct"].median())},
    ]).to_csv(os.path.join(TAB, "ad_meta_species_summary.tsv"), sep="\t", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())