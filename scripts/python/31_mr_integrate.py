"""
31_mr_integrate.py — Phase 5b: 把 MR 的因果方向与长寿端签名对齐。

MR 单独看是**零结果**: 198 个 taxon 无一通过 FDR (见 results/mr/mr_summary.tsv)。
这本身是必须如实报告的结论 —— 属水平菌群对 AD 的遗传学因果证据普遍很弱, 与文献一致。
但把 MR 的方向与 GMLP 长寿签名并排看, 仍能挑出**两侧方向互相印证**的少数属, 这正是
本课题要的"特殊菌"。故单独写一个脚本做这件事, 而不是留在临时查询里。

必须同时报告的三个限制 (否则会过度解读):
  1. **名义显著不是发现**: 123 个属里 8 个 p<0.05, 而随机期望约 6.2 个 —— 单看数量
     几乎没有超出偶然。故只有"跨方法同向 + 无多效性 + 与长寿签名同向"三者同时满足的,
     才值得写进结论。
  2. **四种 MR 方法不构成独立验证**: IVW / MR-Egger / 加权中位数 / 加权众数用的是**同一批
     SNP**, I² 又普遍很低, 所以它们同向是低异质性的自然结果, 不是重复实验。
  3. **MR-Egger 截距是硬门槛**: 截距 p<0.05 说明存在方向性多效性, 该属的 MR 估计**不可用**,
     无论 IVW 多显著。实测 Eggerthella 即属此类 (截距 p=0.038)。

输出: results/tables/mr_longevity_integration.tsv
      results/tables/mr_longevity_integration_summary.tsv

用法: python -I scripts/python/31_mr_integrate.py
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")
MR = os.path.join(ROOT, "results", "mr")

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

PROTECTIVE_SIGS = ("youth-associated retained", "centenarian-enriched")
RISK_SIGS = ("centenarian-depleted", "aging-like depletion")

ALPHA_MR = 0.05          # 名义水平 (仅用于筛选候选, 不能当发现)
ALPHA_PLEIO = 0.05       # Egger 截距阈值


def _load(path, name):
    """按显式路径 importlib 加载同目录模块。

    必须复用 30_mr.py 的 mkey(): MiBioGen 的 taxon 名 ('genus..Clostridiuminnocuumgroup.id.14397')
    与 GMLP 的属名 ('[Clostridium] innocuum group') 只能靠这套规则对上。若在这里另写一份,
    两处规则一有差异, 对齐会**静默少掉若干个属** —— 而少掉的那些正好可能是有信号的。
    """
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_mr = _load(os.path.join(ROOT, "scripts", "python", "30_mr.py"), "_mr30")
mkey = _mr.mkey


def main():
    mr_p = os.path.join(MR, "mr_all_taxa.tsv")
    g_p = os.path.join(TAB, "gmlp_genus_stats_harmonized.tsv")
    for p in (mr_p, g_p):
        if not os.path.exists(p):
            print(f"[error] 缺输入: {p}")
            return 1

    m = pd.read_csv(mr_p, sep="\t")
    g = pd.read_csv(g_p, sep="\t", index_col=0)
    print(f"MR taxon: {len(m)} (genus {int((m.level=='genus').sum())}) | "
          f"GMLP 属: {len(g)}")

    m = m[m.level == "genus"].copy()
    m["mkey"] = [mkey(t) for t in m.taxon]
    g = g.copy()
    g["mkey"] = [mkey(i) for i in g.index]

    # GMLP 侧可能两个属名映到同一 mkey: 保留效应量绝对值最大的一条, 并告警
    dup = g["mkey"].duplicated(keep=False)
    if dup.any():
        print(f"[warn] GMLP 侧 {int(dup.sum())} 个属 mkey 冲突: "
              f"{sorted(set(g.loc[dup,'mkey']))[:6]}")
        g = (g.assign(_abs=g["hedges_g_100-117_vs_66-85"].abs())
               .sort_values("_abs", ascending=False)
               .drop_duplicates("mkey").drop(columns="_abs"))

    j = m.merge(g, on="mkey", how="left", suffixes=("", "_gmlp"))
    mapped = j["signature"].notna()
    print(f"名字对上 GMLP 的 MR 属: {int(mapped.sum())} / {len(m)}")
    if not mapped.any():
        print("[error] 一个都没对上 — mkey 规则是否被人改动过?")
        return 1
    j = j[mapped].copy()

    # ---- 方向与一致性 ----
    j["gmlp_protective"] = j["signature"].str.contains("|".join(PROTECTIVE_SIGS))
    j["gmlp_risk"] = j["signature"].str.contains("|".join(RISK_SIGS))
    j["mr_protective"] = j["ivw_beta"] < 0          # 菌多 -> AD 风险低
    # 一致 = 长寿富集(保护) 且 MR 保护, 或 长寿耗竭(风险) 且 MR 风险
    j["concordant"] = ((j["gmlp_protective"] & j["mr_protective"])
                       | (j["gmlp_risk"] & ~j["mr_protective"]))
    j["mr_nominal"] = j["ivw_p"] < ALPHA_MR
    j["pleiotropy_flag"] = j["egger_intercept_p"] < ALPHA_PLEIO

    # 四种方法同向 (注意: **不是**独立验证, 见模块 docstring 第 2 条)
    j["methods_agree"] = (
        (np.sign(j["ivw_beta"]) == np.sign(j["egger_beta"]))
        & (np.sign(j["ivw_beta"]) == np.sign(j["wmedian_beta"]))
        & (np.sign(j["ivw_beta"]) == np.sign(j["wmode_beta"])))

    # ---- 证据分级 ----
    def tier(r):
        if not r["mr_nominal"]:
            return "no_mr_signal"
        if r["pleiotropy_flag"]:
            return "pleiotropy_flagged"      # 估计不可用, 无论 IVW 多显著
        if r["concordant"] and r["methods_agree"]:
            return "concordant_clean"        # 唯一值得写进结论的一档
        if r["concordant"]:
            return "concordant_method_discordant"
        return "mr_only"

    j["evidence_tier"] = j.apply(tier, axis=1)

    cols = ["taxon", "signature", "evidence_tier", "concordant", "methods_agree",
            "pleiotropy_flag", "egger_intercept_p",
            "n_snp", "F_stat", "ivw_beta", "ivw_or", "ivw_or_lo", "ivw_or_hi",
            "ivw_p", "egger_p", "wmedian_p", "wmode_p", "I2_pct", "Q_p",
            "dir_consistent", "fdr_ivw",
            "hedges_g_100-117_vs_66-85", "fdr_100-117_vs_66-85",
            "hedges_g_20-44_vs_66-85", "fdr_20-44_vs_66-85"]
    out = (j[[c for c in cols if c in j.columns]]
           .sort_values(["evidence_tier", "ivw_p"]))
    out.to_csv(os.path.join(TAB, "mr_longevity_integration.tsv"), sep="\t",
               index=False, float_format="%.6g")

    # ---- 全局富集: 长寿"保护签名"是否倾向在 MR 中也是保护方向 ----
    # 这一条**通常不显著**, 必须如实报告 —— 否则就是拿三个个例冒充系统性规律。
    sig_mask = j["signature"] != "not significant"
    t = pd.crosstab(j.loc[sig_mask, "gmlp_protective"],
                    j.loc[sig_mask, "mr_protective"])
    orr = pp = np.nan
    if t.shape == (2, 2):
        orr, pp = stats.fisher_exact(t.values)
        print(f"\nFisher 长寿保护签名 x MR 保护方向: OR={orr:.3f}, p={pp:.4g} "
              f"(n={int(sig_mask.sum())})")
        print(t.to_string())

    print("\n=== 证据分级 ===")
    print(out["evidence_tier"].value_counts().to_string())

    print(f"\n=== 两侧互相印证且无多效性 (concordant_clean) ===")
    cl = out[out.evidence_tier == "concordant_clean"]
    cc = ["taxon", "signature", "n_snp", "ivw_or", "ivw_p", "egger_p",
          "egger_intercept_p", "I2_pct", "hedges_g_100-117_vs_66-85"]
    if len(cl):
        print(cl[cc].to_string(index=False))
    else:
        print("(无)")

    print(f"\n=== 因多效性被判定不可用 (pleiotropy_flagged) ===")
    pf = out[out.evidence_tier == "pleiotropy_flagged"]
    if len(pf):
        print(pf[["taxon", "ivw_or", "ivw_p", "egger_intercept_p"]].to_string(index=False))
    else:
        print("(无)")

    pd.DataFrame([
        {"metric": "n_mr_genera", "value": len(m)},
        {"metric": "n_mapped_to_gmlp", "value": int(mapped.sum())},
        {"metric": "n_mr_nominal", "value": int(j["mr_nominal"].sum())},
        {"metric": "n_concordant_clean",
         "value": int((out.evidence_tier == "concordant_clean").sum())},
        {"metric": "n_pleiotropy_flagged",
         "value": int((out.evidence_tier == "pleiotropy_flagged").sum())},
        {"metric": "fisher_OR_longevity_protective_vs_mr_protective", "value": orr},
        {"metric": "fisher_p", "value": pp},
        {"metric": "n_mr_fdr_sig", "value": int(j["fdr_ivw"].lt(0.05).sum())},
    ]).to_csv(os.path.join(TAB, "mr_longevity_integration_summary.tsv"),
              sep="\t", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())