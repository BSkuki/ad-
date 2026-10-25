"""
23_ad_differential.py — Phase 2: 每个 AD 队列内的属水平差异丰度分析。

与 Phase 1 (GMLP) 保持完全一致的方法学, 以便两侧效应量可直接比较:
  零值替换 (0.5 * 最小非零) -> CLR -> Mann-Whitney U + Cliff's delta + BH-FDR
  + 协变量校正 OLS (若队列有元数据)

对比:
  AD vs CTRL   (主对比)
  AD+MCI vs CTRL (若存在 MCI)

输出: results/tables/ad_<ACC>_genus_stats.tsv
      results/tables/ad_summary.tsv  (各队列汇总)

用法: python -I scripts/python/23_ad_differential.py
"""
import os
import sys
import glob

import numpy as np
import pandas as pd
from scipy import stats

ROOT = r"D:\AD_brain_gut_project"
ASV = os.path.join(ROOT, "results", "asv")
TAB = os.path.join(ROOT, "results", "tables")

MIN_PREVALENCE = 0.10
MIN_MEAN_RELAB = 1e-4
ALPHA = 0.05


def clr(mat):
    """mat: samples x taxa (相对丰度). 零值替换 + CLR。"""
    x = mat.astype(float).copy()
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


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p)
    r = p[order] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(r, 0, 1)
    return out


def cliffs_delta(a, b):
    """a=病例组, b=对照组; 正值表示病例组更高。"""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    n1, n2 = a.size, b.size
    if n1 == 0 or n2 == 0:
        return np.nan
    gt = sum((a[:, None] > b[None, :]).sum(1))
    lt = sum((a[:, None] < b[None, :]).sum(1))
    return (gt - lt) / (n1 * n2)


def welch_smd(a, b):
    """Hedges' g 近似 (用于跨队列 meta 分析)。"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    n1, n2 = a.size, b.size
    if n1 < 2 or n2 < 2:
        return np.nan, np.nan
    s1, s2 = a.var(ddof=1), b.var(ddof=1)
    sp = np.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2))
    if sp == 0:
        return np.nan, np.nan
    d = (a.mean() - b.mean()) / sp
    J = 1 - 3 / (4 * (n1 + n2) - 9)
    g = J * d
    se = np.sqrt((n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2)))
    return g, se


def contrast(X, taxa, cases, ctrls, label, relab=None):
    """X = CLR 矩阵 (samples x taxa); relab = 对应的相对丰度矩阵 (可选, 用于报告真实中位丰度)。"""
    rows = []
    for k, t in enumerate(taxa):
        a, b = X[cases, k], X[ctrls, k]
        try:
            u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        except ValueError:
            p = np.nan
        g, se = welch_smd(a, b)
        row = {
            "genus": t,
            "contrast": label,
            "n_case": len(a), "n_ctrl": len(b),
            "mean_clr_case": float(np.mean(a)), "mean_clr_ctrl": float(np.mean(b)),
            # diff_clr = 均值差; diff_clr_median = 中位数差 (与 GMLP 端 02 脚本同定义,
            # 用于两侧尺度一致的比较; 四象限图坐标轴改用 hedges_g, 二者都保留以备核对)
            "diff_clr": float(np.mean(a) - np.mean(b)),
            "diff_clr_median": float(np.median(a) - np.median(b)),
            "cliffs_delta": float(cliffs_delta(a, b)),
            "hedges_g": g, "se_g": se,
            "p": float(p),
        }
        if relab is not None:
            row["median_relab_case"] = float(np.median(relab[cases, k]))
            row["median_relab_ctrl"] = float(np.median(relab[ctrls, k]))
        rows.append(row)
    df = pd.DataFrame(rows).set_index("genus")
    df["fdr"] = bh(df["p"].values)
    df["direction"] = np.where(df["diff_clr"] > 0, "AD_enriched", "AD_depleted")
    return df


def ols_adjusted(X, meta, taxa, cases, ctrls, label):
    """协变量校正 OLS: CLR ~ is_case (+ 可用协变量)。

    两个必须记住的坑 (2026-10-25):

    (1) **索引方式**: 调用方传进来的是 `np.where(...)[0]` 出来的**整数位置**, 不是 run 名。
        原先写 `meta.loc[cases + ctrls]` -> 按标签查整数 -> 三批队列全部抛出
        ValueError: None of [Index([0, 1, 2, ...], name='run')] are in the [index],
        又因为调用处是 try/except, 只打一行 [warn], 交付表里压根没有 beta_adj / p_adj。
        这里必须用 .iloc。

    (2) **没有协变量时不要假装校正**: 本项目的 read_tracking.tsv 只有 run/group/reads,
        ENA 原始提交也只要 collection_date 与 host —— **不存在** age/sex/BMI。
        所以 cov_cols 恒为空。此时直接返回空表并打 [info], 而不是产出一个名叫
        beta_adj、实为**未校正** OLS 的列; 后者会被下游误当成"已校正的效应量"。
    """
    import numpy.linalg as la
    m = meta.iloc[list(cases) + list(ctrls)].copy()
    m["is_case"] = [1] * len(cases) + [0] * len(ctrls)
    cov_cols = []
    for c in ["age_num", "is_male", "bmi_num"]:
        if c in m.columns and m[c].notna().sum() >= 0.8 * len(m) and m[c].nunique() > 1:
            cov_cols.append(c)
    if not cov_cols:
        print(f"    [info] {label}: 队列无 age/sex/BMI 协变量可用 -> 跳过校正 "
              f"(不做伪校正, 见报告 §9.3)")
        return pd.DataFrame()
    idx = np.where(m[cov_cols].notna().all(axis=1))[0] if cov_cols else np.arange(len(m))
    if len(idx) < 10:
        return pd.DataFrame()
    m = m.iloc[idx]
    D = m[["is_case"] + cov_cols].astype(float).values
    D = np.column_stack([np.ones(len(D)), D])
    out = {}
    for t in taxa:
        y = X[m.index.map({s: i for i, s in enumerate(meta.index)}).values, taxa.index(t)]
        try:
            coef, *_ = la.lstsq(D, y, rcond=None)
            resid = y - D @ coef
            dof = len(y) - D.shape[1]
            s2 = (resid @ resid) / dof
            cov = s2 * la.inv(D.T @ D)
            se = np.sqrt(np.diag(cov))
            tstat = coef[1] / se[1]
            p = 2 * stats.t.sf(abs(tstat), dof)
            out[t] = (coef[1], p)
        except Exception:                                   # noqa: BLE001
            out[t] = (np.nan, np.nan)
    df = pd.DataFrame(out, index=["beta_adj", "p_adj"]).T
    df["fdr_adj"] = bh(df["p_adj"].values)
    df["contrast"] = label
    return df


def main():
    os.makedirs(TAB, exist_ok=True)
    summaries = []
    for d in sorted(glob.glob(os.path.join(ASV, "PRJ*"))):
        acc = os.path.basename(d)
        relab_f = os.path.join(d, "genus_relab.tsv")
        track_f = os.path.join(d, "read_tracking.tsv")
        if not (os.path.exists(relab_f) and os.path.exists(track_f)):
            print(f"[skip] {acc}: 缺少 genus_relab.tsv 或 read_tracking.tsv")
            continue

        relab = pd.read_csv(relab_f, sep="\t", index_col=0)
        track = pd.read_csv(track_f, sep="\t")
        track = track[track["run"].isin(relab.index)]
        if track.empty:
            print(f"[skip] {acc}: run 名对不上")
            continue
        meta = track.set_index("run")
        relab = relab.loc[meta.index]

        # ---- 过滤 (与 Phase 1 同标准) ----
        prev = (relab > 0).mean(axis=0)
        mean_ab = relab.mean(axis=0)
        taxa = [t for t in relab.columns
                if prev[t] >= MIN_PREVALENCE and mean_ab[t] >= MIN_MEAN_RELAB]
        print(f"=== {acc}: {relab.shape[0]} 样本 x {relab.shape[1]} 属 -> 纳入 {len(taxa)} 属")
        print(f"    分组: {dict(meta['group'].value_counts())}")
        if len(taxa) < 5:
            continue

        X = clr(relab[taxa].values)
        A = relab[taxa].values

        cases = np.where(meta["group"].values == "AD")[0]
        ctrls = np.where(meta["group"].values == "CTRL")[0]
        if len(cases) < 5 or len(ctrls) < 5:
            print(f"[skip] {acc}: AD={len(cases)} CTRL={len(ctrls)} 太少")
            continue

        df = contrast(X, taxa, cases, ctrls, "AD_vs_CTRL", relab=A)
        try:
            adj = ols_adjusted(X, meta, taxa, list(cases), list(ctrls), "AD_vs_CTRL")
            if not adj.empty:
                df = df.join(adj[["beta_adj", "p_adj", "fdr_adj"]])
        except Exception as exc:                            # noqa: BLE001
            print(f"    [warn] 协变量校正失败: {exc}")

        # AD+MCI vs CTRL
        mci = np.where(meta["group"].values == "MCI")[0]
        if len(mci) >= 5:
            df2 = contrast(X, taxa, np.concatenate([cases, mci]), ctrls,
                           "ADMCI_vs_CTRL", relab=A)
            df = pd.concat([df, df2])

        df = df.sort_values("cliffs_delta", ascending=False)
        out_f = os.path.join(TAB, f"ad_{acc}_genus_stats.tsv")
        df.to_csv(out_f, sep="\t", float_format="%.6g")
        n_sig = int((df[df.contrast == "AD_vs_CTRL"]["fdr"] < ALPHA).sum())
        print(f"    AD vs CTRL: {n_sig} 个属 FDR<0.05 | 上调 "
              f"{int(((df.contrast=='AD_vs_CTRL') & (df.cliffs_delta>0)).sum())}, 下调 "
              f"{int(((df.contrast=='AD_vs_CTRL') & (df.cliffs_delta<0)).sum())}")
        print(f"    -> {out_f}")

        summaries.append({
            "cohort": acc, "n_samples": len(meta), "n_case": len(cases),
            "n_ctrl": len(ctrls), "n_mci": len(mci),
            "n_genera_tested": len(taxa), "n_fdr_sig": n_sig,
        })

    if summaries:
        s = pd.DataFrame(summaries)
        s.to_csv(os.path.join(TAB, "ad_summary.tsv"), sep="\t", index=False)
        print("\n=== 队列汇总 ===")
        print(s.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())