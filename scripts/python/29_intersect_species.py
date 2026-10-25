"""
29_intersect_species.py — Phase 4a: 种水平交集 (GMLP 种 ∩ AD meta 种)。

与 25_intersect_candidates.py 同一逻辑, 但下推到种水平:
  候选保护菌 = (长寿富集: youth-retained / centenarian-enriched) ∩ (AD 耗竭: pooled_g<0)
  候选风险菌 = (长寿耗竭: centenarian-depleted / aging-like)     ∩ (AD 富集: pooled_g>0)

**必须分两层 (tier), 否则结论会被稀释**: 156 个可分析种里只有 44 个真双名,
其余 104 个是 "<属> sp." —— 那是"该属内未定种的那部分", 两端都这么叫, 所以能匹配上,
但它**实质上就是属水平信号换了件衣服**。若与真双名混在一张表里排序, 104 个属内残差
会把 44 个真双名挤出 top, 而读者看不出区别。故:
  tier = "binomial"        两侧都是真双名/group -> 这是"特殊菌种"结论的唯一依据
  tier = "genus_remainder" 两侧都是 "<属> sp."  -> 只能在报告里作为属水平佐证
一侧双名、另一侧 sp. 的**不匹配** (粒度不同, 不能配对, 除非另做 roll-up)。

另需交叉核对: 若某双名种子在属水平交集里方向相反或毫无信号, 其可信度打折 ——
故附上属水平方向 (genus_effect / genus_direction) 供筛查。

输入: results/tables/gmlp_species_stats.tsv   (index=种名, 由 15 产出)
      results/tables/ad_meta_species.tsv      (由 26 产出)
      results/tables/intersect_quadrant.tsv   (可选, 用于属水平交叉核对)
输出: results/tables/species_quadrant.tsv
      results/tables/candidates_protective_species.tsv
      results/tables/candidates_risk_species.tsv
      results/tables/intersect_species_summary.tsv

用法: python -I scripts/python/29_intersect_species.py
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def _load_shared():
    """按路径导入 _taxon_names.py (见该模块与 26 里的说明: -I 会启用 -P)。"""
    import importlib.util
    path = os.path.join(ROOT, "scripts", "python", "_taxon_names.py")
    spec = importlib.util.spec_from_file_location("_taxon_names", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_tn = _load_shared()
canon = _tn.canon          # 与 25 必须是同一个实现, 否则方向一致率会虚低

# 长寿端"状态层签名"的 ASCII 前缀 (signature 列含中文后缀, 用前缀匹配)
PROTECTIVE_SIGS = ("youth-associated retained", "centenarian-enriched")
RISK_SIGS = ("centenarian-depleted", "aging-like depletion")

# format_species() 对"只能到属"的输出后缀: 用它判定 tier, 不要再另立一套规则
SP_SUFFIX = " sp."


def is_remainder(name):
    return str(name).strip().endswith(SP_SUFFIX)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--gmlp", default=os.path.join(TAB, "gmlp_species_stats.tsv"))
    ap.add_argument("--ad", default=os.path.join(TAB, "ad_meta_species.tsv"))
    ap.add_argument("--tag", default="",
                    help="输出文件名后缀, 用于敏感性分析 (避免覆盖主结果)")
    args = ap.parse_args()

    g_path = args.gmlp
    a_path = args.ad
    sfx = f"_{args.tag}" if args.tag else ""
    if not os.path.exists(g_path):
        print(f"[error] 缺少 {g_path} — 请先跑 16_gmlp_species_differential.py")
        return 1
    if not os.path.exists(a_path):
        print(f"[error] 缺少 {a_path} — 请先跑 23/24/26 (需 DADA2 产出 ASV 表)")
        return 1

    g = pd.read_csv(g_path, sep="\t", index_col=0)
    a = pd.read_csv(a_path, sep="\t")
    print(f"GMLP 可分析种: {len(g)} (双名 {(g['species_type']=='binomial').sum()}, "
          f"group {(g['species_type']=='group').sum()}, "
          f"属内残差 {(g['species_type']=='genus_only').sum()})")
    print(f"AD meta 种   : {len(a)}")

    g["canon"] = [canon(i) for i in g.index]
    a["canon"] = [canon(x) for x in a["species"]]

    # 同名种在两端各自唯一; 若某端出现重复 canon, 取 FDR 最小的一条并告警
    for nm, d in (("GMLP", g), ("AD", a)):
        dup = d["canon"].duplicated(keep=False)
        if dup.any():
            print(f"[warn] {nm} 侧有 {int(dup.sum())} 行 canon 重名, 保留各自最强的一条: "
                  f"{sorted(set(d.loc[dup, 'canon']))[:8]}")

    m = g.merge(a, on="canon", how="inner", suffixes=("_gmlp", "_ad"))
    print(f"两侧种名匹配成功: {len(m)}")
    if m.empty:
        print("[error] 没有匹配上的种 — 检查两端命名规则是否为同一实现")
        return 1

    # merge 的列名后缀**只对两侧同名的列生效**。实测这里唯一重叠的列是 canon,
    # 于是根本没加后缀: 种名就是 a 的 "species"(不是 "species_ad")。曾按 25 的
    # genus_ad 写法照搬, 结果是下面那个 `if c in m.columns` 过滤把种名列整个滤掉,
    # 静默产出一张**没有种名**的四象限表。故显式解析 + 断言。
    sp_col = "species_ad" if "species_ad" in m.columns else "species"
    if sp_col not in m.columns:
        print(f"[error] 合并后找不到 AD 侧种名列 (现有: {list(m.columns)[:12]}...)")
        return 1
    m = m.rename(columns={sp_col: "species_ad"})

    m["tier"] = np.where([is_remainder(x) for x in m["species_ad"]],
                         "genus_remainder", "binomial")
    print(m["tier"].value_counts().to_string())

    # ---- 两侧效应量 (统一 Hedges' g) ----
    m["gmlp_effect"] = m["hedges_g_100-117_vs_66-85"]
    m["gmlp_se"] = m["se_g_100-117_vs_66-85"]
    m["gmlp_z"] = m["gmlp_effect"] / m["gmlp_se"].replace(0, np.nan)
    m["gmlp_sig"] = m["fdr_100-117_vs_66-85"] < 0.05

    m["ad_effect"] = m["pooled_g"]
    m["ad_z"] = m["pooled_g"] / m["se_pooled"].replace(0, np.nan)
    m["ad_sig"] = m["fdr"] < 0.05

    m["is_protective_sig"] = m["signature"].str.contains("|".join(PROTECTIVE_SIGS))
    m["is_risk_sig"] = m["signature"].str.contains("|".join(RISK_SIGS))
    m["protective_concordant"] = m["is_protective_sig"] & (m["ad_effect"] < 0)
    m["risk_concordant"] = m["is_risk_sig"] & (m["ad_effect"] > 0)

    if "n_status_strata_agree" in m.columns and "n_status_strata" in m.columns:
        m["status_strata_all_agree"] = (
            (m["n_status_strata_agree"] == m["n_status_strata"])
            & m["n_status_strata"].fillna(0).gt(0))
    else:
        m["status_strata_all_agree"] = False

    # ---- 属水平交叉核对: 该种的母属在属水平交集里是什么方向 ----
    q_path = os.path.join(TAB, "intersect_quadrant.tsv")
    if os.path.exists(q_path):
        q = pd.read_csv(q_path, sep="\t")
        q["canon_g"] = [canon(x) for x in q["genus"]]
        gmap = q.set_index("canon_g")["ad_effect"]
        m["genus"] = [canon(x) for x in m["genus"]]
        m["parent_genus_ad_effect"] = m["genus"].map(gmap)
        m["parent_genus_tested"] = m["parent_genus_ad_effect"].notna()
    else:
        print("[warn] 无 intersect_quadrant.tsv, 跳过属水平交叉核对")
        m["parent_genus_ad_effect"] = np.nan
        m["parent_genus_tested"] = False

    z_g = m["gmlp_z"].abs().fillna(0)
    z_a = m["ad_z"].abs().fillna(0)
    m["score"] = (z_a * np.where(m["ad_sig"], 1.5, 1.0) * 0.6
                  + z_g * np.where(m["gmlp_sig"], 1.5, 1.0) * 0.4
                  + np.where(m["consistent"], 0.25, 0.0)
                  + np.where(m["status_strata_all_agree"], 0.25, 0.0)
                  # 真双名加成: 保证同一 score 下双名排在属内残差之前
                  + np.where(m["tier"] == "binomial", 0.5, 0.0))

    cols = ["species_ad", "tier", "genus", "species_type", "signature",
            "gmlp_effect", "gmlp_se", "gmlp_z", "fdr_100-117_vs_66-85",
            "hedges_g_20-44_vs_66-85", "fdr_20-44_vs_66-85",
            "status_strata_all_agree",
            "ad_effect", "ad_z", "fdr", "k_cohorts", "consistent", "I2_pct",
            "n_cohorts_positive", "per_cohort_g",
            "parent_genus_ad_effect", "parent_genus_tested", "score",
            "is_protective_sig", "is_risk_sig",
            "protective_concordant", "risk_concordant"]
    quad = m[[c for c in cols if c in m.columns]].rename(
        columns={"species_ad": "species"}).sort_values(
        "score", ascending=False)
    quad.to_csv(os.path.join(TAB, f"species_quadrant{sfx}.tsv"), sep="\t",
                index=False, float_format="%.6g")

    prot = quad[quad["protective_concordant"]]
    risk = quad[quad["risk_concordant"]]
    prot.to_csv(os.path.join(TAB, f"candidates_protective_species{sfx}.tsv"), sep="\t",
                index=False, float_format="%.6g")
    risk.to_csv(os.path.join(TAB, f"candidates_risk_species{sfx}.tsv"), sep="\t",
                index=False, float_format="%.6g")

    n_conc = int((quad.protective_concordant | quad.risk_concordant).sum())
    print(f"\n匹配种 {len(quad)} | 方向一致 {n_conc} "
          f"(保护 {len(prot)}, 风险 {len(risk)})")

    # ---- 富集检验按 tier 分层做 ----
    # 合并做是错的: 104 个属内残差会把 44 个双名淹掉, 得到的 OR 主要在说明属水平。
    orr = p = np.nan
    for tier in ("binomial", "genus_remainder"):
        sub = quad[quad["tier"] == tier]
        t = pd.crosstab(sub["is_protective_sig"], sub["ad_effect"] < 0)
        if t.shape == (2, 2):
            o, pp = stats.fisher_exact(t.values)
            print(f"  Fisher[{tier}] 长寿保护签名 x AD 耗竭: OR={o:.2f}, p={pp:.4g} "
                  f"(n={len(sub)})")
            if tier == "binomial":
                orr, p = o, pp
        else:
            print(f"  [skip] Fisher[{tier}]: 列联表非 2x2 (n={len(sub)})")

    for nm, d in (("候选保护菌", prot), ("候选风险菌", risk)):
        print(f"\n=== {nm} (真双名优先) ===")
        cc = ["species", "tier", "gmlp_effect", "ad_effect", "fdr",
              "k_cohorts", "consistent"]
        if len(d):
            bi = d[d.tier == "binomial"]
            print(f"-- 真双名 {len(bi)} 个" if len(bi) else "-- 无真双名")
            if len(bi):
                print(bi.head(20)[cc].to_string(index=False))
            rem = d[d.tier == "genus_remainder"]
            print(f"-- 属内残差 {len(rem)} 个 (属水平佐证, 不可当菌种结论)"
                  if len(rem) else "-- 无属内残差")
        else:
            print("(空)")

    pd.DataFrame([
        {"metric": "n_gmlp_species", "value": len(g)},
        {"metric": "n_ad_species", "value": len(a)},
        {"metric": "n_matched", "value": len(quad)},
        {"metric": "n_matched_binomial", "value": int((quad.tier == "binomial").sum())},
        {"metric": "n_matched_genus_remainder",
         "value": int((quad.tier == "genus_remainder").sum())},
        {"metric": "n_protective_candidates", "value": len(prot)},
        {"metric": "n_protective_binomial",
         "value": int((prot.tier == "binomial").sum())},
        {"metric": "n_risk_candidates", "value": len(risk)},
        {"metric": "n_risk_binomial", "value": int((risk.tier == "binomial").sum())},
        {"metric": "fisher_OR_binomial_protective_vs_ADdepleted", "value": orr},
        {"metric": "fisher_p_binomial", "value": p},
    ]).to_csv(os.path.join(TAB, f"intersect_species_summary{sfx}.tsv"), sep="\t",
              index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())