"""
16_gmlp_species_differential.py — GMLP 广西长寿队列:**种水平**差异丰度 + 年龄轨迹。

背景:
  原先判定 "GMLP 只能做属水平" 是基于 `taxonomy.txt` 只到属。但作者随论文提供的
  LEfSe 输入表 `level7_20-44_100-117vs66-85-subclass.txt` 本身是种水平丰度表
  (1638 个种水平特征 x 997 个样本)。经 15_gmlp_species_prepare.py 提取归一化后,
  长寿端可以做**种水平**分析, 从而与 AD 端的 SILVA 种级注释取交集, 直接回答
  "特殊菌种" 这个问题。

统计方法与属水平 (02_gmlp_differential.py) **完全一致** —— 直接 import 该脚本的
  clr / cliffs_delta / hedges_g / bh / contrast / status_stratified / age_trend,
不复制一份, 避免两边公式漂移 (Hedges' g 必须与 AD 端同定义, 四象限图才能同轴解读)。

与属水平分析的两点差异:
  1. 本表只含 997 个样本 (LEfSe 表的样本集), 年龄组只有 20-44 / 66-85 / 100-117
     三档, **没有 45-65 与 90-99**, 故只做 C1 (100-117 vs 66-85) 与
     C2 (20-44 vs 66-85) 两个对比, 年龄轨迹的 young_/old_ 子集也相应收窄。
  2. 1576 个种里有 470 个是 `<属> sp.` 占位 (未培养/未定种)。这些不是噪声, 但
     解释时必须知道它只到属 —— 输出里加 `species_type` 列区分, 并在汇总时分开报。

输出:
  results/tables/gmlp_species_stats.tsv              每个种的完整统计量
  results/tables/gmlp_species_signature_summary.tsv  四类签名计数 (分 species_type)
  results/tables/gmlp_species_genus_consistency.tsv  种级方向 vs 属级方向的对照

用法:
  python -I scripts/python/16_gmlp_species_differential.py
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")
MIN_PREVALENCE = 0.10
MIN_MEAN_RELAB = 1e-4
ALPHA = 0.05
sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def load_sibling(name, fname):
    """按路径导入同目录脚本 (文件名以数字开头, 不能直接 import)。"""
    path = os.path.join(ROOT, "scripts", "python", fname)
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    # 复用属水平脚本的全部统计函数 —— 单一实现来源
    g = load_sibling("gmlp_genus_diff", "02_gmlp_differential.py")

    sp_path = os.path.join(ROOT, "data", "gmlp", "gmlp_species_relab.tsv")
    nm_path = os.path.join(TAB, "gmlp_species_name_map.tsv")
    if not os.path.exists(sp_path):
        print(f"[error] 缺种水平丰度表 {sp_path}\n"
              f"        请先跑 15_gmlp_species_prepare.py")
        return 1

    relab = pd.read_csv(sp_path, sep="\t", index_col=0)          # 样本 x 种
    meta = pd.read_csv(os.path.join(ROOT, "metadata", "gmlp_metadata.tsv"), sep="\t")
    meta = meta[meta["Sample-id"].isin(relab.index)].reset_index(drop=True)
    relab = relab.loc[meta["Sample-id"]]
    print(f"输入: gmlp_species_relab.tsv | {relab.shape[0]} 样本 x {relab.shape[1]} 种")
    print("年龄组分布: " + str(meta["Group"].value_counts().to_dict()))

    # 本子集有哪些年龄组决定了能做哪些对比
    groups = set(meta["Group"].astype(str).unique())
    contrasts = [(a, b) for a, b in [("100-117", "66-85"), ("20-44", "66-85"),
                                     ("90-99", "66-85")] if a in groups and b in groups]
    print(f"可做对比: {contrasts}  (缺 45-65/90-99 属正常, LEfSe 表只含三个年龄组)")

    preva = (relab > 0).mean(axis=0)
    mean_relab = relab.mean(axis=0)
    taxa = relab.columns[(preva >= MIN_PREVALENCE) &
                         (mean_relab >= MIN_MEAN_RELAB)].tolist()
    relab_f = relab[taxa]
    print(f"种保留: {len(taxa)} / {relab.shape[1]} "
          f"(检出率>={MIN_PREVALENCE}, 均丰度>={MIN_MEAN_RELAB})")

    cx = pd.DataFrame(g.clr(relab_f.values), index=relab_f.index, columns=taxa)

    stats_all = pd.DataFrame(index=taxa)
    stats_all["prevalence"] = preva[taxa]
    stats_all["mean_relab"] = mean_relab[taxa]

    # 种 → 属 与 种类型 (真双名 / 仅到属)
    # 种 → 属 / 类型 / 属名是否在清单内。全部直接取 15 的归一化结果,
    # **不在本脚本里重新猜** —— 旧版按"是否以 sp. 结尾"判 binomial, 会把
    # "Roseburia uncultured organism" 这类假种名算成真双名 (15 已修正命名)。
    if os.path.exists(nm_path):
        nm = pd.read_csv(nm_path, sep="\t")
        nm = nm.drop_duplicates("species_normalized").set_index("species_normalized")
        stats_all["genus"] = nm["genus_harmonized"].reindex(taxa).values
        stats_all["species_type"] = (nm["species_type"].reindex(taxa)
                                     .fillna("unknown").values)
        stats_all["genus_in_vocab"] = nm["genus_in_vocab"].reindex(taxa).values
        vc = stats_all["species_type"].value_counts()
        print("保留特征的种类型分布: " +
              ", ".join(f"{k}={v}" for k, v in vc.items()))

    for g1, g2 in contrasts:
        stats_all = stats_all.join(g.contrast(cx, meta, g1, g2, taxa))

    stats_all = stats_all.join(g.age_trend(cx, meta, taxa))
    stats_all = stats_all.join(
        g.age_trend(cx, meta, taxa,
                    subset=[s for s in ["66-85", "90-99", "100-117"] if s in groups])
        .add_prefix("old_"))
    stats_all = stats_all.join(
        g.age_trend(cx, meta, taxa,
                    subset=[s for s in ["20-44", "45-65", "66-85"] if s in groups])
        .add_prefix("young_"))

    c1, f1 = "diff_clr_100-117_vs_66-85", "fdr_100-117_vs_66-85"
    c2, f2 = "diff_clr_20-44_vs_66-85", "fdr_20-44_vs_66-85"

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

    # ---- 健康状况分层稳健性检验 (与属水平同一套) ----
    print("\n=== 按健康状况 (Health_Status) 分层重复主对比 ===")
    strat = g.status_stratified(cx, meta, taxa)
    if strat is not None:
        strat.to_csv(os.path.join(TAB, "gmlp_species_status_stratified.tsv"),
                     sep="\t", float_format="%.6g")
        piv = strat.pivot_table(index=strat.index, columns="status", values=c1)
        overall_sign = np.sign(stats_all[c1])
        agree = (np.sign(piv).mul(overall_sign, axis=0) > 0).sum(axis=1)
        stats_all["n_status_strata_agree"] = agree
        stats_all["n_status_strata"] = piv.shape[1]
        sig_m = stats_all[stats_all[f1] < ALPHA]
        if len(sig_m):
            allagree = int((sig_m["n_status_strata_agree"] ==
                            sig_m["n_status_strata"]).sum())
            print(f"    主对比显著的 {len(sig_m)} 个种中, {allagree} 个在全部 "
                  f"{piv.shape[1]} 个健康状态层方向一致 "
                  f"({100*allagree/len(sig_m):.0f}%)")

    out = os.path.join(TAB, "gmlp_species_stats.tsv")
    stats_all.to_csv(out, sep="\t", float_format="%.6g")
    print(f"\n-> {out}")

    # ---- 汇总: 按签名 x species_type ----
    by_type = (stats_all.groupby(["signature", "species_type"])
               .size().reset_index(name="n_species"))
    by_type.to_csv(os.path.join(TAB, "gmlp_species_signature_summary.tsv"),
                   sep="\t", index=False)
    print("\n=== signature summary (按 真双名 / 仅到属 拆开) ===")
    print(by_type.pivot(index="signature", columns="species_type",
                        values="n_species").fillna(0).astype(int).to_string())

    # ---- 种级方向 vs 属级方向 一致性 ----
    # 若某种在长寿端富集, 它所属的属在属水平分析里也应当偏正, 否则提示种水平噪声
    gp = os.path.join(TAB, "gmlp_genus_stats_harmonized.tsv")
    if not os.path.exists(gp):
        gp = os.path.join(TAB, "gmlp_genus_stats.tsv")
    if os.path.exists(gp) and "genus" in stats_all.columns:
        # 用与 Phase 3 取交集**完全相同**的 canon(), 否则这里的"方向一致率"
        # 会因为方括号/group 后缀/下划线处理不同而虚低
        ic = load_sibling("intersect_candidates", "25_intersect_candidates.py")
        gstat = pd.read_csv(gp, sep="\t", index_col=0)
        gstat["canon"] = [ic.canon(i) for i in gstat.index]
        s = stats_all.copy()
        s["canon"] = [ic.canon(x) for x in s["genus"]]
        m = s.merge(gstat[["canon", c1]].rename(columns={c1: "genus_level_diff_clr"}),
                    on="canon", how="inner")
        if len(m):
            both = m.dropna(subset=[c1, "genus_level_diff_clr"])
            same = float((np.sign(both[c1]) == np.sign(both["genus_level_diff_clr"])).mean())
            print(f"\n=== 种级 vs 属级方向一致性 ===")
            print(f"能对上属名的种: {len(m)}/{len(s)} | 方向一致率: {same:.1%}")
            m[["genus", "species_type", c1, "genus_level_diff_clr"]].to_csv(
                os.path.join(TAB, "gmlp_species_genus_consistency.tsv"),
                sep="\t", index=False, float_format="%.6g")

    print(f"\n=== top 15 长寿富集/年轻态 ===")
    cols = [c for c in ["genus", "species_type", "signature", c1, f1, c2,
                        "age_rho", "mean_relab"] if c in stats_all.columns]
    top = stats_all[stats_all["signature"].str.contains("enriched|retained")]
    if len(top):
        print(top.sort_values(c1, ascending=False)[cols].head(15).to_string())
    else:
        print("   (无显著项)")
    return 0


if __name__ == "__main__":
    sys.exit(main())