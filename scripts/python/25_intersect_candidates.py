"""
25_intersect_candidates.py — Phase 3: 长寿端 ∩ AD 端, 产出候选菌排名。

逻辑:
  候选保护菌 = (长寿富集: youth-retained / centenarian-enriched)
                ∩ (AD 耗竭: pooled_g < 0)
  候选风险菌 = (长寿耗竭: centenarian-depleted / aging-like depletion)
                ∩ (AD 富集: pooled_g > 0)

两侧命名已对齐:
  * GMLP 侧用 gmlp_genus_stats_harmonized.tsv (数字后缀已合并)
  * AD 侧用 ad_meta_genus.tsv (同一条 DADA2+SILVA 138.1 流程, 裸 UCG 已补科前缀)

评分 (用于排序, 越大越优先):
  score = |z_AD| * 0.6 + |z_GMLP| * 0.4        (z = 效应量 / 标准误)
  再加成: 跨队列一致 (consistent) + 长寿侧 FDR 显著 + 流行度足够

输出: results/tables/candidates_protective.tsv
      results/tables/candidates_risk.tsv
      results/tables/intersect_quadrant.tsv   (全部属的两侧效应量, 供画四象限图)
      results/tables/intersect_summary.tsv

用法: python -I scripts/python/25_intersect_candidates.py
"""
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")


def canon(name):
    """跨库比对 key: 去方括号、去尾部 ' group'、小写、空白归一。"""
    n = str(name).strip().replace("[", "").replace("]", "")
    n = re.sub(r"\s+", " ", n)
    n = re.sub(r"\s*group$", "", n, flags=re.I)
    n = n.replace("_", " ")
    return re.sub(r"\s+", " ", n).strip().lower()


PROTECTIVE_SIGS = ("youth-associated retained", "centenarian-enriched")
RISK_SIGS = ("centenarian-depleted", "aging-like depletion")


def main():
    g_path = os.path.join(TAB, "gmlp_genus_stats_harmonized.tsv")
    if not os.path.exists(g_path):
        g_path = os.path.join(TAB, "gmlp_genus_stats.tsv")
        print("[warn] 未找到 harmonized 版, 用原始 GMLP 结果 (命名可能不完全对齐)")
    a_path = os.path.join(TAB, "ad_meta_genus.tsv")
    if not os.path.exists(a_path):
        print("[error] 缺少 ad_meta_genus.tsv — 请先跑 23_ad_differential.py 与 24_ad_meta.py")
        return 1

    g = pd.read_csv(g_path, sep="\t", index_col=0)
    a = pd.read_csv(a_path, sep="\t")
    print(f"GMLP: {len(g)} 属 | AD meta: {len(a)} 属")

    # GMLP 表的属名是**索引**, AD 表的是**列** genus。pandas 的 suffixes 只加在
    # "两侧同名"的列上 —— 两侧本来没有任何同名列, 所以合并后 genus 列来自 AD 侧、
    # **不带后缀**, 下面取 "genus_ad" 必然 KeyError (2026-10-25 实际踩到)。
    # 把索引显式落成一列, 让两侧共有一个 genus, 后缀机制才按预期生效:
    #   genus_gmlp / genus_ad
    g["genus"] = list(g.index)
    g["canon"] = [canon(i) for i in g.index]
    a["canon"] = [canon(x) for x in a["genus"]]

    m = g.merge(a, on="canon", how="inner", suffixes=("_gmlp", "_ad"))
    print(f"两侧命名匹配成功的属: {len(m)}")
    if m.empty:
        print("[error] 没有匹配上的属 — 检查命名规范化")
        return 1

    # ---- 两侧效应量: 统一用 Hedges' g, 使四象限图两个坐标轴同尺度可解读 ----
    # GMLP 侧 (长寿 vs 普通老年)
    if "hedges_g_100-117_vs_66-85" in m.columns:
        m["gmlp_effect"] = m["hedges_g_100-117_vs_66-85"]
        m["gmlp_se"] = m["se_g_100-117_vs_66-85"]
    else:
        # 旧版 GMLP 输出没有 g: 退化为中位数差, 并在输出里标注
        print("[warn] GMLP 结果缺 hedges_g 列, 退回 diff_clr (两侧尺度不同, 请重跑 02)")
        m["gmlp_effect"] = m["diff_clr_100-117_vs_66-85"]
        m["gmlp_se"] = np.nan
    m["gmlp_z"] = m["gmlp_effect"] / m["gmlp_se"].replace(0, np.nan)
    m["gmlp_sig"] = m["fdr_100-117_vs_66-85"] < 0.05

    # AD 侧 (meta 合并)
    m["ad_effect"] = m["pooled_g"]
    m["ad_z"] = m["pooled_g"] / m["se_pooled"].replace(0, np.nan)
    m["ad_sig"] = m["fdr"] < 0.05

    m["is_protective_sig"] = m["signature"].str.contains("|".join(PROTECTIVE_SIGS))
    m["is_risk_sig"] = m["signature"].str.contains("|".join(RISK_SIGS))

    # 方向一致性: 长寿富集(正) vs AD 耗竭(负)
    m["protective_concordant"] = m["is_protective_sig"] & (m["ad_effect"] < 0)
    m["risk_concordant"] = m["is_risk_sig"] & (m["ad_effect"] > 0)

    # 评分: 两侧 z 值绝对值加权, 显著者加成, 跨队列同向再加成,
    # 长寿端在全部健康状态层中方向一致再加成 (最稳健的信号)
    z_g = m["gmlp_z"].abs().fillna(0)
    z_a = m["ad_z"].abs().fillna(0)
    if "n_status_strata_agree" in m.columns and "n_status_strata" in m.columns:
        m["status_strata_all_agree"] = (
            (m["n_status_strata_agree"] == m["n_status_strata"])
            & m["n_status_strata"].fillna(0).gt(0))
    else:
        m["status_strata_all_agree"] = False
    m["score"] = (z_a * np.where(m["ad_sig"], 1.5, 1.0) * 0.6
                  + z_g * np.where(m["gmlp_sig"], 1.5, 1.0) * 0.4
                  + np.where(m["consistent"], 0.25, 0.0)
                  + np.where(m["status_strata_all_agree"], 0.25, 0.0))

    quad = m[["genus_ad", "signature", "gmlp_effect", "gmlp_se", "gmlp_z",
              "fdr_100-117_vs_66-85", "status_strata_all_agree",
              "ad_effect", "ad_z", "fdr", "k_cohorts", "consistent", "I2_pct",
              "n_cohorts_positive", "per_cohort_g", "score",
              "is_protective_sig", "is_risk_sig",
              "protective_concordant", "risk_concordant"]].copy()
    quad = quad.rename(columns={"genus_ad": "genus"}).sort_values("score", ascending=False)
    quad.to_csv(os.path.join(TAB, "intersect_quadrant.tsv"), sep="\t",
                index=False, float_format="%.6g")

    prot = quad[quad["protective_concordant"]].copy()
    risk = quad[quad["risk_concordant"]].copy()
    prot.sort_values("score", ascending=False).to_csv(
        os.path.join(TAB, "candidates_protective.tsv"), sep="\t",
        index=False, float_format="%.6g")
    risk.sort_values("score", ascending=False).to_csv(
        os.path.join(TAB, "candidates_risk.tsv"), sep="\t",
        index=False, float_format="%.6g")

    print(f"\n两侧匹配属: {len(quad)}")
    print(f"候选保护菌 (长寿富集 且 AD 耗竭): {len(prot)}")
    print(f"候选风险菌 (长寿耗竭 且 AD 富集): {len(risk)}")
    n_conc = int((quad.protective_concordant | quad.risk_concordant).sum())
    print(f"方向一致合计: {n_conc}")

    # 富集检验: 长寿"保护签名"是否显著倾向在 AD 中耗竭
    from scipy import stats
    tab = pd.crosstab(quad["is_protective_sig"], quad["ad_effect"] < 0)
    if tab.shape == (2, 2):
        orr, p = stats.fisher_exact(tab.values)
        print(f"\nFisher: 长寿保护签名 x AD 耗竭  OR={orr:.2f}, p={p:.4g}")
        print(tab.to_string())
    else:
        orr, p = np.nan, np.nan

    print("\n=== 候选保护菌 top 20 ===")
    cols = ["genus", "gmlp_effect", "ad_effect", "fdr", "k_cohorts", "consistent"]
    if len(prot):
        print(prot.head(20)[cols].to_string(index=False))
    print("\n=== 候选风险菌 top 15 ===")
    if len(risk):
        print(risk.head(15)[cols].to_string(index=False))

    pd.DataFrame([
        {"metric": "n_gmlp_genera", "value": len(g)},
        {"metric": "n_ad_genera", "value": len(a)},
        {"metric": "n_matched", "value": len(quad)},
        {"metric": "n_protective_candidates", "value": len(prot)},
        {"metric": "n_risk_candidates", "value": len(risk)},
        {"metric": "fisher_OR_protective_vs_ADdepleted", "value": orr},
        {"metric": "fisher_p", "value": p},
    ]).to_csv(os.path.join(TAB, "intersect_summary.tsv"), sep="\t", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())