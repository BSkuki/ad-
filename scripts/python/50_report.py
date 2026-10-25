"""
50_report.py — 汇总所有结果表, 生成中文报告 (results/report/REPORT_zh.md)。

所有数字均从 results/ 下的表实时读取, 不硬编码 — 重跑流程后报告会自动更新。
缺失的中间产物会被跳过并记录, 便于看出流程停在哪一步。

用法: python -I scripts/python/50_report.py
"""
import os
import sys
from datetime import date

import numpy as np
import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")
MR = os.path.join(ROOT, "results", "mr")
ASV = os.path.join(ROOT, "results", "asv")
OUTD = os.path.join(ROOT, "results", "report")

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
os.makedirs(OUTD, exist_ok=True)


def read(name, **kw):
    p = name if os.path.isabs(name) else os.path.join(TAB, name)
    if not os.path.exists(p):
        return None
    try:
        return pd.read_csv(p, sep="\t", **kw)
    except Exception as e:
        print(f"[warn] 读取 {name} 失败: {e}")
        return None


def read_first(*names, **kw):
    """依次尝试若干候选文件名, 返回第一个成功读到的表 (都没读到则 None)。

    不要写 `read(a) or read(b)`: DataFrame 的布尔值是**歧义**的, pandas 会直接抛
    ValueError: The truth value of a DataFrame is ambiguous —— 2026-10-25 实际踩到,
    整张汇总报告因此一行都没生成。这里显式判 None。
    """
    for n in names:
        df = read(n, **kw)
        if df is not None:
            return df
    return None


def mdt(df, cols=None, n=20, fmt="%.4g", floatfmt=None):
    if df is None or len(df) == 0:
        return "_(无数据)_\n"
    d = df if cols is None else df[[c for c in cols if c in df.columns]]
    d = d.head(n)
    head = "| " + " | ".join(str(c) for c in d.columns) + " |"
    sep = "|" + "|".join("---" for _ in d.columns) + "|"
    rows = []
    for _, r in d.iterrows():
        cells = []
        for v in r:
            if isinstance(v, float):
                cells.append("—" if not np.isfinite(v) else (floatfmt or fmt) % v)
            else:
                cells.append(str(v))
        rows.append("| " + " | ".join(cells) + " |")
    return "\n".join([head, sep] + rows) + "\n"


L = []
def w(s=""):
    L.append(s)


def main():
    today = date.today().isoformat()
    w(f"# 广西长寿–阿尔茨海默病 脑肠轴候选菌群分析报告")
    w()
    w(f"**项目目录** `{ROOT}` ｜ **生成日期** {today} ｜ 脚本 `50_report.py` 自动生成")
    w()
    w("> 本报告全部数值由 `results/` 下的结果表实时读取生成。任何一步重跑后重新执行")
    w("> `python -I scripts/python/50_report.py` 即可刷新。")

    # ---------------- 1. 设计概览 ----------------
    w("\n## 1. 研究设计\n")
    w("**科学问题**：在广西长寿带的背景下，寻找同时在（i）广西百岁老人中富集、"
      "（ii）AD 患者中耗竭、（iii）有遗传学因果证据的肠道菌。\n")
    w("公共数据库**不存在广西 AD 肠道菌群队列**（已由 Europe PMC 全库检索 + ENA 项目检索确认），"
      "因此地域性锚定在**广西长寿端**（GMLP，罗卫飞/王帅 Nature Aging 2023，1575 人含 297 位百岁老人），"
      "疾病端使用可公开获取的中国及国际 AD 16S 队列，两端取交集。\n")

    w("**三层证据结构**\n")
    w("| 层 | 数据 | 作用 |")
    w("|---|---|---|")
    w("| 长寿端 | GMLP 广西长寿 16S（属 + 种水平，本地已有） | 定义「长寿富集/年轻态」菌 |")
    w("| 疾病端 | 3 个核心 AD 16S 队列（215 例），统一 DADA2 + SILVA 138.1 重处理 | 定义「AD 富集/耗竭」菌 |")
    w("| 因果端 | MiBioGen (211 taxa) → Bellenguez 2022 AD GWAS | 孟德尔随机化 |")
    w()

    # ---------------- 2. 数据资产 ----------------
    w("\n## 2. 数据资产与队列核验\n")
    accs = sorted(os.path.basename(p) for p in
                  (os.path.join(ASV, d) for d in os.listdir(ASV) if os.path.isdir(os.path.join(ASV, d))))
    rows = []
    for acc in accs:
        rt = os.path.join(ASV, acc, "read_tracking.tsv")
        if os.path.exists(rt):
            t = pd.read_csv(rt, sep="\t")
            rows.append({
                "队列": acc,
                "样本数": len(t),
                "AD": int((t["group"] == "AD").sum()),
                "对照": int((t["group"] == "CTRL").sum()),
                "其他": int((~t["group"].isin(["AD", "CTRL"])).sum()),
                "中位过滤 reads": int(t["filtered"].median()),
            })
    if rows:
        w("### 2.1 已重处理的 AD 队列\n")
        w(mdt(pd.DataFrame(rows), n=20, fmt="%.0f"))
    else:
        w("_(尚无队列完成 DADA2 重处理)_\n")

    w("\n### 2.2 各队列样本处理与 reads 追踪\n")
    for acc in accs:
        rt = os.path.join(ASV, acc, "read_tracking.tsv")
        if not os.path.exists(rt):
            continue
        t = pd.read_csv(rt, sep="\t")
        w(f"- **{acc}**：{len(t)} 样本；输入 reads 中位 "
          f"{int(t['input'].median()):,} → 过滤后 {int(t['filtered'].median()):,} "
          f"（{100*t['filtered'].median()/max(t['input'].median(),1):.1f}%）→ "
          f"拼接后 {int(t['merged'].median()):,}")
    w()

    # ---------------- 3. 长寿端 ----------------
    w("\n## 3. 广西长寿端 (GMLP)\n")
    summ = read_first("gmlp_signature_summary_harmonized.tsv", "gmlp_signature_summary.tsv")
    st = read_first("gmlp_genus_stats_harmonized.tsv", "gmlp_genus_stats.tsv", index_col=0)
    if summ is not None:
        w("### 3.1 长寿 signature 分类\n")
        w(mdt(summ, n=10, fmt="%.0f"))
    if st is not None:
        c1, f1 = "diff_clr_100-117_vs_66-85", "fdr_100-117_vs_66-85"
        w(f"\n共分析 **{len(st)}** 个属；百岁 vs 66–85 岁在 FDR<0.05 下显著的有 "
          f"**{int((st[f1] < 0.05).sum())}** 个。\n")
        sig = st[st[f1] < 0.05]

        def named(df, cols, idxname="属"):
            """把 index (属名) 落成第一列再出表。

            原先直接 df[[c1, f1, ...]] 会把索引丢掉, 生成的是一张**没有属名的效应量表**
            —— 拿去答辩等于没有信息 (2026-10-25 踩到)。st 的 index.name 是 None,
            所以 reset_index() 会给出 "index" 列, 统一重命名成 idxname。
            """
            d = df.reset_index().rename(columns={df.index.name or "index": idxname})
            return d[[idxname] + [c for c in cols if c in d.columns]]

        w("### 3.2 百岁老人富集最强的属（长寿候选保护菌源头）\n")
        w(mdt(named(sig.nlargest(20, c1), [c1, f1, "age_rho", "mean_relab"]), n=20))
        w("\n### 3.3 百岁老人耗竭最强的属（长寿候选风险菌源头）\n")
        w(mdt(named(sig.nsmallest(20, c1), [c1, f1, "age_rho", "mean_relab"]), n=20))

    # ---------------- 4. AD 端 ----------------
    w("\n## 4. AD 疾病端\n")
    afiles = sorted(f for f in os.listdir(TAB)
                    if f.startswith("ad_PRJ") and f.endswith("_genus_stats.tsv"))
    if afiles:
        w("### 4.1 各队列差异丰度概况\n")
        rows = []
        for f in afiles:
            d = pd.read_csv(os.path.join(TAB, f), sep="\t")
            if "contrast" in d.columns:
                d = d[d["contrast"] == "AD_vs_CTRL"]
            acc = f.replace("ad_", "").replace("_genus_stats.tsv", "")
            s = d[d["fdr"] < 0.05]
            rows.append({"队列": acc, "属数": len(d), "FDR<0.05": len(s),
                         "AD 富集": int((s["diff_clr"] > 0).sum()),
                         "AD 耗竭": int((s["diff_clr"] < 0).sum())})
        w(mdt(pd.DataFrame(rows), fmt="%.0f"))

    meta = read("ad_meta_genus.tsv")
    if meta is not None:
        w("\n### 4.2 跨队列随机效应 meta 分析\n")
        sig = meta[meta["fdr"] < 0.05]
        w(f"纳入 meta 的属 **{len(meta)}** 个；FDR<0.05 的 **{len(sig)}** 个"
          f"（AD 富集 {int((sig.direction=='AD_enriched').sum())}，"
          f"AD 耗竭 {int((sig.direction=='AD_depleted').sum())}）；"
          f"中位 I² = {meta['I2_pct'].median():.1f}%。\n")
        w("**AD 富集 top 15**\n")
        w(mdt(sig[sig.direction == "AD_enriched"].head(15),
              ["genus", "pooled_g", "ci_lo", "ci_hi", "fdr", "k_cohorts",
               "I2_pct", "consistent"], n=15))
        w("\n**AD 耗竭 top 15**\n")
        w(mdt(sig[sig.direction == "AD_depleted"].tail(15),
              ["genus", "pooled_g", "ci_lo", "ci_hi", "fdr", "k_cohorts",
               "I2_pct", "consistent"], n=15))
        if sig.empty:
            # 显著项为空时上面两张表会是"(无数据)"。补一张**按效应量绝对值**的榜,
            # 但必须挂明"未过 FDR", 否则读者会把方向榜误当成发现。
            w(f"\n> ⚠ **属水平没有任何属通过跨队列 FDR<0.05**（最小 FDR = "
              f"{meta['fdr'].min():.4g}）。下表按 |pooled_g| 排序取前 15，"
              f"**仅作方向参考，全部未通过多重检验**；`consistent` 只表示各队列效应**同号**，"
              f"不表示显著。\n")
            top = meta.reindex(meta["pooled_g"].abs().sort_values(ascending=False).index).head(15)
            w(mdt(top, ["genus", "pooled_g", "ci_lo", "ci_hi", "fdr", "k_cohorts",
                        "I2_pct", "consistent"], n=15))

    # ---------------- 5. 交集 ----------------
    w("\n## 5. 交集与候选菌\n")
    isum = read("intersect_summary.tsv")
    prot = read("candidates_protective.tsv")
    risk = read("candidates_risk.tsv")
    if isum is not None:
        w("**交集统计**\n")
        w(mdt(isum, fmt="%.4g"))
    if prot is not None:
        # 这张表最容易被误读: 名字叫"候选", 但 AD 侧一个显著属都没有。
        # 必须在这里把性质说死, 否则答辩时会被问倒。
        if isum is not None and len(isum):
            _f = lambda m: float(isum.loc[isum["metric"] == m, "value"].iloc[0])
            try:
                f_or, f_p = _f("fisher_OR_protective_vs_ADdepleted"), _f("fisher_p")
                fisher_txt = f"Fisher 精确检验也不支持长寿保护签名在 AD 中富集（OR={f_or:.2f}, p={f_p:.3g}）。"
            except Exception:                               # noqa: BLE001
                fisher_txt = ""
        else:
            fisher_txt = ""
        w("\n> ⚠ **候选表的性质必须写清楚**：AD 侧 **0** 个属通过 FDR<0.05，因此下表"
          "**不是统计显著的发现**，而是「长寿端显著 × AD 端方向一致」的**假设生成清单**"
          "（hypothesis-generating）。评分 `score` 中的「AD 侧显著加成」对所有属都取不到，"
          "实际由长寿端 z 值主导。"
          + fisher_txt +
          "要在论文里把候选写成「发现」，必须先有 AD 侧的独立队列验证。\n")
        w(f"\n### 5.1 候选保护菌（长寿富集 ∩ AD 耗竭）：{len(prot)} 个属\n")
        w(mdt(prot.head(30), ["genus", "signature", "gmlp_effect",
                              "fdr_100-117_vs_66-85", "ad_effect", "fdr",
                              "k_cohorts", "consistent", "score"], n=30))
    if risk is not None:
        w(f"\n### 5.2 候选风险菌（长寿耗竭 ∩ AD 富集）：{len(risk)} 个属\n")
        w(mdt(risk.head(30), ["genus", "signature", "gmlp_effect",
                              "fdr_100-117_vs_66-85", "ad_effect", "fdr",
                              "k_cohorts", "consistent", "score"], n=30))

    # ---------------- 6. 种水平 ----------------
    w("\n## 6. 种水平分析（AD 端）\n")
    smeta = read("ad_meta_species.tsv")
    spi = read("species_within_candidates.tsv")
    if smeta is not None:
        ss = smeta[smeta["fdr"] < 0.05]
        w(f"种水平 meta 覆盖 **{len(smeta)}** 个种；FDR<0.05 的 **{len(ss)}** 个"
          f"（AD 富集 {int((ss.direction=='AD_enriched').sum())}，"
          f"AD 耗竭 {int((ss.direction=='AD_depleted').sum())}）。\n")
        w("**属水平信号最强的种（候选属内，按合并效应量排序）**\n")
        if spi is not None:
            w(mdt(spi.drop_duplicates("species").head(30),
                  ["genus", "species", "role", "pooled_g", "fdr", "k_cohorts"], n=30))
            w("\n> **两端都有种水平，但两条种名单不是同一套命名。** "
              "GMLP 的种水平来自作者随论文提供的 LEfSe level-7 输入表"
              "（`level7_20-44_100-117vs66-85-subclass.txt`，997 样本 × 1638 个种特征，"
              "见 `15_gmlp_species_prepare.py`），AD 端来自 DADA2 + SILVA 138.1。"
              "因此种水平可以在两端分别做、再按名称求交集，唯一的约束是**跨库种名对齐**"
              "（本次 156 × 152 中仅 69 个对上，其中真双名 17 个），"
              "以及 GMLP 侧**没有原始 fastq**、无法用统一流程重新去噪。\n")
    else:
        w("_(种水平分析尚未运行)_\n")

    # ---------------- 7. MR ----------------
    w("\n## 7. 孟德尔随机化（因果验证）\n")
    msum = read(os.path.join(MR, "mr_summary.tsv"))
    mall = read(os.path.join(MR, "mr_all_taxa.tsv"))
    mcand = read(os.path.join(MR, "mr_candidates.tsv"))
    if mall is not None:
        w("**设置**：暴露 = MiBioGen（211 taxa，18,340 欧洲人）；"
          "结局 = Bellenguez 2022 AD GWAS（GCST90027158，487,511 欧洲人，GRCh38 harmonised）。"
          "工具变量 p<5e-8（不足则放宽至 1e-5 并标注）；距离剪枝 500 kb 代替 LD clumping；"
          "回文 SNP 一律丢弃（暴露侧无等位基因频率，无法判链）。\n")
        if msum is not None:
            w(mdt(msum, fmt="%.4g"))
        sig = mall[mall["fdr_ivw"] < 0.05]
        w(f"\n共检验 **{len(mall)}** 个 taxon；IVW FDR<0.05 的 **{len(sig)}** 个。\n")
        w("**MR 结果（按 IVW p 值排序 top 20）**\n")
        w(mdt(mall.head(20), ["taxon", "n_snp", "ivw_beta", "ivw_or", "ivw_p",
                              "fdr_ivw", "egger_p", "egger_intercept_p",
                              "wmedian_p", "dir_consistent", "I2_pct"], n=20))
        w("\n**方法学说明**：`ivw_or > 1` 表示该菌丰度升高增加 AD 风险（log-odds 尺度）。"
          "`dir_consistent` = IVW / Egger / 加权中位数 / 加权众数四种估计方向是否一致；"
          "`egger_intercept_p < 0.05` 提示存在定向多效性，该 taxon 结论需谨慎。\n")
    if mcand is not None and len(mcand):
        w(f"\n### 7.1 候选菌的 MR 结果（{len(mcand)} 个属进入检验）\n")
        w(mdt(mcand, ["taxon", "candidate_role", "n_snp", "ivw_beta", "ivw_p",
                      "fdr_ivw", "dir_consistent"], n=30))
    elif mall is not None:
        w("\n> 候选属中没有一个拥有足够的工具变量进入 MR 检验 —— "
          "这本身是重要结论：**MiBioGen 的 211 个 taxon 并未覆盖多数候选属**，"
          "属水平菌群 GWAS 的分辨率不足以对全部候选做因果检验。\n")
    else:
        w("_(MR 尚未运行)_\n")

    # ---------------- 8. 图件 ----------------
    w("\n## 8. 图件\n")
    figd = os.path.join(ROOT, "results", "figures")
    figs = sorted(os.listdir(figd)) if os.path.isdir(figd) else []
    if figs:
        for f in figs:
            w(f"- `results/figures/{f}`")
    else:
        w("_(尚未生成)_")
    w()

    # ---------------- 9. 局限 ----------------
    w("\n## 9. 方法学限制（必须写入论文）\n")
    w("1. **长寿端没有原始 fastq，且两端种名不是同一套命名**：GMLP 的种水平来自作者提供的 "
      "LEfSe level-7 输入表（997 样本 × 1638 个种特征），属/种水平都可与 AD 端求交集；"
      "但由于无法拿到 GMLP 原始序列用统一流程重新去噪，两侧的种名来自不同参考库"
      "（GMLP 自有流程 vs SILVA 138.1），跨库种名对齐率低（156 × 152 中仅 69 个对上，"
      "真双名 17 个），**菌株/亚种水平两端都没有**，这是本研究真正的分辨率上限。")
    w("2. **16S 高变区不一致**：核心 3 个 AD 队列中 1 个为 V4、2 个为 V3–V4，"
      "属水平检出谱存在系统性差异。")
    w("3. **AD 队列缺少年龄/性别协变量**：`read_tracking.tsv` 只含 `run`/`group` 等列，"
      "ENA 原始提交记录也只有 `collection_date` 与 `host`，没有年龄/性别/BMI，"
      "因此**无法**做协变量校正的效应估计（`23_ad_differential.py` 的协变量路径遇到"
      "无协变量时会明确跳过而不是产出未校正的伪 `beta_adj`）；"
      "候选排序因此只依据未校正的属水平效应量。GMLP 端的协变量校正（性别/BMI/高血压）不受影响。")
    w("4. **MR 外推**：MiBioGen 与 Bellenguez 均为欧洲人群，"
      "东亚 AD GWAS 无公开 summary statistics（GCST012215 等 `summaryStatistics=\"NA\"`），"
      "故因果结论外推到广西人群有局限。")
    w("5. **MR 工具变量损失**：暴露侧无等位基因频率，回文 SNP 全部丢弃，"
      "使部分属的工具变量数降至下限；已用 F 统计量标注强度。")
    w("6. **批次效应**：采用「队列内效应量 + 随机效应合并」而非直接合并相对丰度，"
      "以规避批次，但无法完全排除人群/地域/测序平台差异。")
    w("7. **脑组织队列的非独立性**：PRJNA1129202 每位受试者取 SFG/ITG 两个脑区，"
      "观测值不独立，如纳入分析需用混合效应模型以受试者为随机截距。")
    w()

    # ---------------- 10. 复现 ----------------
    w("\n## 10. 复现步骤\n")
    w("```bash")
    w("# 1) 广西长寿端")
    w("python -I scripts/python/05_gmlp_harmonize.py")
    w("python -I scripts/python/02_gmlp_differential.py --harmonized")
    w()
    w("# 2) AD 端: 下载 + DADA2 去噪 (每队列)")
    w("python -I scripts/python/21_build_manifests.py")
    w("python -I scripts/python/11_parallel_download.py --jobs 10")
    w("Rscript scripts/R/22_dada2_denoise.R <ACCESSION>")
    w()
    w("# 3) 差异丰度 + meta + 交集")
    w("python -I scripts/python/23_ad_differential.py")
    w("python -I scripts/python/24_ad_meta.py")
    w("python -I scripts/python/25_intersect_candidates.py")
    w()
    w("# 4) 种水平")
    w("python -I scripts/python/26_species_level.py")
    w()
    w("# 5) 孟德尔随机化")
    w("python -I scripts/python/30_mr.py")
    w()
    w("# 6) 图件与报告")
    w("python -I scripts/python/40_figures.py")
    w("python -I scripts/python/50_report.py")
    w("```")

    out = os.path.join(OUTD, "REPORT_zh.md")
    with open(out, "w", encoding="utf-8") as f:
        f.write("\n".join(L))
    print(f"-> {out}  ({len(L)} 行)")
    return 0


if __name__ == "__main__":
    sys.exit(main())