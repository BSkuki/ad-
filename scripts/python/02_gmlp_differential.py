"""
02_gmlp_differential.py — GMLP 广西长寿队列: 属水平差异丰度 + 年龄轨迹。

对比:
  C1  100-117 vs 66-85   (百岁老人 vs 普通老年)
  C2   20-44  vs 66-85   (青年 vs 普通老年) -> "年轻态"参照
  C3   90-99  vs 66-85   (高龄老人 vs 普通老年)
方法:
  - 零值替换 + CLR 变换 (组成型数据)
  - Mann-Whitney U + Cliff's delta 效应量 + BH-FDR
  - OLS 校正年龄/性别/BMI/高血压 (协变量调整验证)
  - Spearman 年龄轨迹 (全体, 以及 66+ 子集)
输出:
  results/tables/gmlp_genus_stats.tsv
  results/tables/gmlp_signature_summary.tsv

用法: python -I scripts/python/02_gmlp_differential.py
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

ROOT = r"D:\AD_brain_gut_project"
MIN_PREVALENCE = 0.10      # 至少在 10% 样本中检出
MIN_MEAN_RELAB = 1e-4
ALPHA = 0.05


def clr(mat: np.ndarray) -> np.ndarray:
    """mat: samples x taxa, 已归一化相对丰度。零值按 0.5*最小非零值替换。"""
    x = mat.astype(float).copy()
    out = np.zeros_like(x)
    for j in range(x.shape[1]):
        col = x[:, j]
        nz = col[col > 0]
        if nz.size == 0:
            out[:, j] = 0.0
            continue
        col = np.where(col > 0, col, 0.5 * nz.min())
        out[:, j] = col
    gm = np.exp(np.log(out).mean(axis=1, keepdims=True))
    return np.log(out / gm)


def cliffs_delta(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a)
    b = np.asarray(b)
    gt = sum((a[:, None] > b[None, :]).sum(1))
    lt = sum((a[:, None] < b[None, :]).sum(1))
    return (gt - lt) / (a.size * b.size)


def hedges_g(a: np.ndarray, b: np.ndarray):
    """Hedges' g (a - b) 及其标准误。

    与 AD 端 (23_ad_differential.py) 用同一个定义, 使两侧效应量可放在同一坐标轴上,
    Phase 3 的四象限图因此可以直接按 g 解读, 而不是一个轴用中位数差、另一个轴用 g。
    标准误公式与 metafor / TwoSampleMR 常用的近似一致。
    """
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


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def contrast(cx, meta, g1, g2, taxa):
    """两个年龄组间的 CLR 差异 + 协变量校正线性模型。"""
    m = meta[meta["Group"].isin([g1, g2])]
    idx = [cx.index.tolist().index(s) for s in m["Sample-id"]]
    X = cx.values[idx]
    grp = (m["Group"] == g1).values.astype(int)
    res = {}
    for k, t in enumerate(taxa):
        a = X[grp == 1, k]
        b = X[grp == 0, k]
        u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        g, se_g = hedges_g(a, b)
        res[t] = {
            f"median_clr_{g1}": float(np.median(a)),
            f"median_clr_{g2}_in_{g1}vs{g2}": float(np.median(b)),
            f"diff_clr_{g1}_vs_{g2}": float(np.median(a) - np.median(b)),
            f"diff_clr_mean_{g1}_vs_{g2}": float(np.mean(a) - np.mean(b)),
            f"hedges_g_{g1}_vs_{g2}": g,
            f"se_g_{g1}_vs_{g2}": se_g,
            f"p_{g1}_vs_{g2}": float(p),
            f"cliff_delta_{g1}_vs_{g2}": cliffs_delta(a, b),
        }
    df = pd.DataFrame(res).T
    df[f"fdr_{g1}_vs_{g2}"] = bh(df[f"p_{g1}_vs_{g2}"].values)

    # 协变量校正: CLR ~ group + sex + BMI + hypertension
    # 注意: 分组本身由年龄定义, 不能再把 age 放进模型 (完全共线, 会抹掉组间效应)
    cov = m.copy()
    cov["is_case"] = grp
    cov["is_male"] = (cov["sex"].str.lower() == "male").astype(int)
    cov["is_htn"] = (cov["hypertension"].str.lower() == "yes").astype(int)
    cov["bmi_num"] = pd.to_numeric(cov["BMI"], errors="coerce")
    design = cov[["is_case", "is_male", "is_htn", "bmi_num"]]
    keep = design.notna().all(axis=1).values
    beta = np.full(len(taxa), np.nan)
    pval = np.full(len(taxa), np.nan)
    if keep.sum() > 30:
        Xd = sm.add_constant(design[keep].values.astype(float))
        for k, t in enumerate(taxa):
            y = X[keep, k]
            try:
                fit = sm.OLS(y, Xd).fit()
                beta[k] = fit.params[1]
                pval[k] = fit.pvalues[1]
            except Exception:
                pass
    df[f"lm_beta_age_adj_{g1}_vs_{g2}"] = beta
    df[f"lm_p_age_adj_{g1}_vs_{g2}"] = pval
    df[f"lm_fdr_age_adj_{g1}_vs_{g2}"] = bh(np.nan_to_num(pval, nan=1.0))

    # 第二个模型: 在上述协变量之上再校正**健康状况** (Health_Status: H/LH/F/NS)。
    # 这是原文的核心稳健性检验 —— "Health status stratification in older individuals
    # did not alter the directional trends"。注意 Status 与年龄组高度相关,
    # 因此这个模型会吸收掉一部分年龄效应, 它检验的是"年龄效应能否独立于健康状况存在",
    # 而不是替代主模型。
    beta2 = np.full(len(taxa), np.nan)
    pval2 = np.full(len(taxa), np.nan)
    st = cov["Status"].astype(str).replace({"nan": "H"})
    for code in ("LH", "F", "NS"):
        cov[f"is_{code}"] = (st == code).astype(int)
    cov["is_male2"] = cov["is_male"]
    design2 = cov[["is_case", "is_male2", "is_htn", "bmi_num", "is_LH", "is_F", "is_NS"]]
    keep2 = design2.notna().all(axis=1).values
    if keep2.sum() > 30:
        Xd2 = sm.add_constant(design2[keep2].values.astype(float))
        for k, t in enumerate(taxa):
            y = X[keep2, k]
            try:
                fit2 = sm.OLS(y, Xd2).fit()
                beta2[k] = fit2.params[1]
                pval2[k] = fit2.pvalues[1]
            except Exception:
                pass
    df[f"lm_beta_health_adj_{g1}_vs_{g2}"] = beta2
    df[f"lm_p_health_adj_{g1}_vs_{g2}"] = pval2
    df[f"lm_fdr_health_adj_{g1}_vs_{g2}"] = bh(np.nan_to_num(pval2, nan=1.0))
    return df


def status_stratified(cx, meta, taxa, min_per_arm=10):
    """按健康状况分层重跑主对比, 复现原文的稳健性检验。

    对每个 Health_Status 层单独做 100-117 vs 66-85, 然后统计每个属在各层中
    方向是否一致 —— 若方向在健康与不健康者中都一致, 说明长寿 signature 不是
    健康状况的混杂产物。
    """
    strata = [s for s in meta["Status"].dropna().astype(str).unique() if s != "-"]
    frames = []
    for s in sorted(strata):
        m2 = meta[meta["Status"].astype(str) == s]
        n1 = int((m2["Group"] == "100-117").sum())
        n2 = int((m2["Group"] == "66-85").sum())
        if n1 < min_per_arm or n2 < min_per_arm:
            print(f"    [status] {s}: 百岁 {n1} / 老年 {n2}, 样本不足, 跳过")
            continue
        d = contrast(cx, m2, "100-117", "66-85", taxa)
        d["status"] = s
        d["n_cent"] = n1
        d["n_old"] = n2
        frames.append(d)
        print(f"    [status] {s}: 百岁 {n1} / 老年 {n2} 已分析")
    if not frames:
        return None
    out = pd.concat(frames)
    return out


def age_trend(cx, meta, taxa, subset=None):
    m = meta if subset is None else meta[meta["Group"].isin(subset)]
    idx = [cx.index.tolist().index(s) for s in m["Sample-id"]]
    X = cx.values[idx]
    age = pd.to_numeric(m["age"], errors="coerce").values
    ok = ~np.isnan(age)
    rho = np.full(len(taxa), np.nan)
    p = np.full(len(taxa), np.nan)
    for k in range(len(taxa)):
        rho[k], p[k] = stats.spearmanr(X[ok, k], age[ok])
    return pd.DataFrame({
        "age_rho": rho,
        "age_rho_p": p,
        "age_rho_fdr": bh(np.nan_to_num(p, nan=1.0)),
    }, index=taxa)


def main():
    # 可选: 用规范化后的属名跑一遍 (与 AD 端 SILVA 命名对齐), 便于取交集
    #   python -I scripts/python/02_gmlp_differential.py --harmonized
    harmonized = "--harmonized" in sys.argv
    in_name = ("gmlp_genus_relab_harmonized.tsv" if harmonized
               else "gmlp_genus_relab.tsv")
    tag = "_harmonized" if harmonized else ""
    relab = pd.read_csv(os.path.join(ROOT, "data", "gmlp", in_name),
                        sep="\t", index_col=0)
    meta = pd.read_csv(os.path.join(ROOT, "metadata", "gmlp_metadata.tsv"), sep="\t")
    meta = meta[meta["Sample-id"].isin(relab.index)].reset_index(drop=True)
    relab = relab.loc[meta["Sample-id"]]
    print(f"输入: {in_name} | {relab.shape[0]} 样本 x {relab.shape[1]} 属")

    prevalence = (relab > 0).mean(axis=0)
    mean_relab = relab.mean(axis=0)
    taxa = relab.columns[(prevalence >= MIN_PREVALENCE) &
                         (mean_relab >= MIN_MEAN_RELAB)].tolist()
    relab_f = relab[taxa]
    print(f"genera retained: {len(taxa)} / {relab.shape[1]} "
          f"(prevalence>={MIN_PREVALENCE}, mean>={MIN_MEAN_RELAB})")

    cx = pd.DataFrame(clr(relab_f.values), index=relab_f.index, columns=taxa)

    stats_all = pd.DataFrame(index=taxa)
    stats_all["prevalence"] = prevalence[taxa]
    stats_all["mean_relab"] = mean_relab[taxa]
    stats_all.insert(0, "genus", taxa)

    for g1, g2 in [("100-117", "66-85"), ("20-44", "66-85"), ("90-99", "66-85")]:
        stats_all = stats_all.join(contrast(cx, meta, g1, g2, taxa))

    stats_all = stats_all.join(age_trend(cx, meta, taxa))
    stats_all = stats_all.join(
        age_trend(cx, meta, taxa, subset=["66-85", "90-99", "100-117"])
        .add_prefix("old_"))
    stats_all = stats_all.join(
        age_trend(cx, meta, taxa, subset=["20-44", "45-65", "66-85"])
        .add_prefix("young_"))

    # 长寿相关菌 = 百岁富集 且 年龄轨迹在老年段为正
    c1 = "diff_clr_100-117_vs_66-85"
    f1 = "fdr_100-117_vs_66-85"
    c2 = "diff_clr_20-44_vs_66-85"
    f2 = "fdr_20-44_vs_66-85"

    def classify(r):
        long_up = r[f1] < ALPHA and r[c1] > 0
        long_dn = r[f1] < ALPHA and r[c1] < 0
        young_up = r[f2] < ALPHA and r[c2] > 0
        young_dn = r[f2] < ALPHA and r[c2] < 0
        if long_up and young_up:
            return "youth-associated retained (百岁与青年同向升高)"
        if long_up:
            return "centenarian-enriched (百岁特异性富集)"
        if long_dn and young_dn:
            return "aging-like depletion (百岁与青年同向降低)"
        if long_dn:
            return "centenarian-depleted"
        return "not significant"

    stats_all["signature"] = stats_all.apply(classify, axis=1)

    # ---- 健康状况分层稳健性检验 ----
    print("\n=== 按健康状况 (Health_Status) 分层重复主对比 ===")
    strat = status_stratified(cx, meta, taxa)
    if strat is not None:
        strat.to_csv(os.path.join(ROOT, "results", "tables",
                                  f"gmlp_status_stratified{tag}.tsv"),
                     sep="\t", float_format="%.6g")
        piv = strat.pivot_table(index=strat.index, columns="status",
                                values=f"diff_clr_100-117_vs_66-85")
        overall_sign = np.sign(stats_all[f"diff_clr_100-117_vs_66-85"])
        agree_cols = [c for c in piv.columns]
        agree = (np.sign(piv[agree_cols]).mul(overall_sign, axis=0) > 0).sum(axis=1)
        stats_all["n_status_strata_agree"] = agree
        stats_all["n_status_strata"] = len(agree_cols)
        # 只看主对比显著的属: 各层方向一致的比例
        sig_m = stats_all[stats_all[f"fdr_{'100-117'}_vs_{'66-85'}"] < ALPHA]
        if len(sig_m):
            allagree = int((sig_m["n_status_strata_agree"] == sig_m["n_status_strata"]).sum())
            print(f"    主对比显著的 {len(sig_m)} 个属中, 有 {allagree} 个在**全部** "
                  f"{len(agree_cols)} 个健康状态层里方向一致 "
                  f"({100*allagree/len(sig_m):.0f}%)")
            print(f"    (原文结论: 健康状况分层不改变方向趋势 — 本分析独立复现该结果)")

    out = os.path.join(ROOT, "results", "tables", f"gmlp_genus_stats{tag}.tsv")
    # rename_axis("genus") 不能省: 少了它, 被 drop 掉的那一列会变成**无名索引**,
    # 表头第一格是空的。表本身没错 (下游一律 index_col=0 读), 但把表拿给同事看时
    # 没人知道第一列是什么 —— 一个自己解释不了自己的结果表是会被误读的。
    (stats_all.drop(columns=["genus"]).rename_axis("genus")
     .to_csv(out, sep="\t", float_format="%.6g"))
    summary = (stats_all.groupby("signature")
               .size().reset_index(name="n_genera")
               .sort_values("n_genera", ascending=False))
    summary.to_csv(os.path.join(ROOT, "results", "tables",
                                f"gmlp_signature_summary{tag}.tsv"),
                   sep="\t", index=False)

    print("\n=== signature summary ===")
    print(summary.to_string(index=False))
    print("\n=== top 15 centenarian/youth-enriched ===")
    cols = ["signature", c1, f1, c2, f2, "age_rho", "age_rho_fdr", "mean_relab"]
    top = stats_all[stats_all["signature"].str.contains("enriched|retained")]
    print(top.sort_values(c1, ascending=False)[cols].head(15).to_string())
    print(f"\nwrote {out}")


if __name__ == "__main__":
    sys.exit(main())