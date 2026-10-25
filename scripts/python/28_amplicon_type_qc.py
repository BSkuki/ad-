"""
28_amplicon_type_qc.py — 判定每个 run 的扩增子类型 (16S / ITS / 宿主 / 其他)。

为什么必须做:
  PRJNA1090543 名义上是"浙大 AD 队列", ENA 的 library_strategy 只写
  `AMPLICON / METAGENOMIC / PCR`, **不写 target gene**。但实测其 156 个 run 里,
  一部分 R1 以 `CTTGGTCATTTAGAGGAAGTAA` (ITS1F, 真菌 ITS1) 开头,
  另一部分以 `CCTACGGG...GCAGCAG` (341F, 细菌 16S V3–V4) 开头 ——
  同一个项目同时测了 16S 和 ITS。若不拆开混在一起跑 SILVA 注释,
  结果会同时污染两侧。

  同理 PRJNA1129202 是脑组织, 首批 reads 更像宿主/接头序列, 需先量化宿主占比,
  再决定是否纳入。

判据: 取每个 run R1 的前 N 条 reads, 做**引物/保守区子串匹配**, 按命中比例归类。
  不依赖 ENA 元数据, 只依赖序列本身 —— 这是唯一可靠的证据。

输出:
  results/tables/amplicon_type_per_run.tsv
  results/tables/amplicon_type_summary.tsv
  data/public/manifests/<ACC>_16S_only.tsv   (仅 16S 的 run 清单, 供 DADA2 使用)

用法:
  python -I scripts/python/28_amplicon_type_qc.py
  python -I scripts/python/28_amplicon_type_qc.py --per-run 200
"""
import argparse
import glob
import gzip
import os
import re
import sys

import pandas as pd
import numpy as np

ROOT = r"D:\AD_brain_gut_project"
RAW = os.path.join(ROOT, "data", "public", "raw")
MAN = os.path.join(ROOT, "data", "public", "manifests")
TAB = os.path.join(ROOT, "results", "tables")
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

# 每条 reads 在开头 window bp 内找签名。
# 注意: 曾把 window 设成 45 bp, 结果 V3–V4 拼接读 (515F 出现在读中段) 全被误判为
# unknown; 也曾把 IUPAC 简并码 (如 GTGCCAGCMGCCGCGGTAA 的 M) 直接写进字面子串表,
# 字面匹配永远命中不了简并码。两处都已改正 —— 表中**只能放 A/C/G/T 字面序列**。
LEAD = 180

SIGS = {
    # ---- 细菌 16S: 引物仍在读开头 ----
    "16S_341F": ["CCTACGGGAGGCAGCAG", "CCTACGGGGGGCAGCAG", "CCTACGGGTGGCAGCAG",
                 "CCTACGGGCGGCTGCAG", "CCTACGGGTGGCTGCAG"],
    "16S_515F": ["GTGCCAGCAGCCGCGGTAA", "GTGCCAGCCGCCGCGGTAA",
                 "GTGCCAGCAGCCGCGGTGA"],
    "16S_27F": ["AGAGTTTGATCCTGGCTCAG", "AGAGTTTGATCATGGCTCAG"],
    "16S_V3V4_conserved": ["GGGGAATATTGCACAATGG", "GGGGAATATTGGACAATGG",
                           "GGGGAATCTTCCGCAATGG"],
    # ---- 细菌 16S: 引物**已被切掉**, 读直接从 V4 保守框起始 ----
    # 实测 PRJEB86129 的 4 个 run 全部如此: 读数 100% 是 16S, 但开头就是
    # `TACGTAGGGGGCAAGCGTTATCCGG`, 515F/341F 一个都不命中 -> 只靠引物签名会被
    # 误判成 unknown。故补上 V4 框/核心区签名 (已在已知 ITS 与宿主脑组织 RNA 上
    # 验证为阴性: ITS run 命中率 0, 宿主 ~1%)。
    "16S_V4_box": ["GTTATCCGGA", "GTTGTCCGGA", "GTTAATCGGA",
                   "TACGTAGGGGGCAAGCGTTATCCGG", "GCAAGCGTTATCCGGA",
                   "TACGTAGGGGGCAAGCGTTGTCCGG"],
    "16S_V4_core": ["GGGCGTAAAG", "GGGTTTAAAG"],
    "16S_universal": ["GGATTAGATACCC"],
    # ---- 真菌 ITS ----
    "ITS1F": ["CTTGGTCATTTAGAGGAAGTAA"],
    "ITS_18S_junc": ["GGAAGGATCATT", "GGAAAGTAAAAGTCGTAACAAGG"],
    "ITS4_rc": ["GCATCGATGAAGAACGCAGC"],
    # ---- 宿主 / 接头 ----
    "adapter_Nextera": ["CTGTCTCTTATA"],
    "adapter_Illumina": ["AGATCGGAAGAGC"],
    "human_mito": ["CACGATTAACCCAAGTCAATAGAAGCCGGCGTAAAGAGTGTTTTAGATCACCCCC"],
}


def classify(files, n_reads):
    """返回 (类别, 各类别占比, 各签名命中率, 检查的 read 数)。

    两条计数规则 (原先混在一起, 是个 bug):
      * `hits[k]`  —— **互不排斥**: 一条 read 可同时命中多个签名, 用于反推高变区;
      * `cats[c]`  —— 一条 read 只归一类, 按 SIGS 的书写顺序取第一个命中者。
    旧版把 `hits` 当类别占比返回, 导致写进 TSV 的 frac_16S/frac_ITS/frac_host
    恒为 0 (标签是对的, 只有占比列错了)。
    """
    cats = {"16S": 0, "ITS": 0, "host": 0}
    hits = {k: 0 for k in SIGS}
    seen = 0
    for f in files:
        if seen >= n_reads:
            break
        try:
            with gzip.open(f, "rt", errors="replace") as fh:
                for i, line in enumerate(fh):
                    if i % 4 != 1:
                        continue
                    s = line.strip().upper()
                    if not s:
                        continue
                    head = s[:LEAD]
                    seen += 1
                    cat = None
                    for k, pats in SIGS.items():
                        if any(p in head for p in pats):
                            hits[k] += 1
                            if cat is None:
                                cat = ("16S" if k.startswith("16S")
                                       else "ITS" if k.startswith("ITS") else "host")
                    if cat:
                        cats[cat] += 1
                    if seen >= n_reads:
                        break
        except Exception as e:
            print(f"    [warn] 读取失败 {os.path.basename(f)}: {e}")
    if seen == 0:
        return "unknown", {}, {}, 0
    fr = {k: v / seen for k, v in cats.items()}
    lab = max(fr, key=fr.get)
    if fr[lab] < 0.25:
        lab = "unknown"
    return lab, fr, {k: v / seen for k, v in hits.items()}, seen


def infer_region_16s(h):
    """[已废弃] 按签名命中率反推高变区。

    这个方法有个根本缺陷: `GTGCCAGCAGCCGCGGTAA` (515F) 是**保守区序列**而不是
    V4 扩增子的标记 —— V3–V4 扩增子 (341F/805R, ~460 bp) 的第 30 bp 处同样含有它。
    用"命中了 515F 就判 V3–V4"只在 V4 队列恰好引物未切时凑巧成立。
    改用 probe_region() 按**位置**判定, 见其 docstring。保留此函数仅供对照。
    """
    r341 = h.get("16S_341F", 0)
    v3c = h.get("16S_V3V4_conserved", 0)
    v4box = h.get("16S_V4_box", 0)
    v4core = h.get("16S_V4_core", 0)
    if r341 > 0.3 or v3c > 0.3:
        return "V3-V4"
    if v4box > 0.25 or v4core > 0.3:
        return "V4"
    return "16S(区域未定)"


# 高变区判定: 只看读**开头** head bp 落在哪一侧的保守区。
# 依据是位置而非存在性 —— 这是唯一能区分 V3–V4 与 V4 的可靠特征:
#   V3–V4 (341F/805R): 读开头是 341F / V3 保守区 GGGGAATATT...；V4 框在 ~200 bp 处, 进不了窗口
#   V4    (515F/806R): 读开头是 515F 或 (引物被切) 直接就是 V4 框 / V4 核心 GGGCGTAAAG
V3_MARK = ["GGGGAATATTGCACAATGG", "GGGGAATATTGGACAATGG", "GGGGAATCTTCCGCAATGG",
           "CCTACGGGAGGCAGCAG", "CCTACGGGGGGCAGCAG", "CCTACGGGTGGCAGCAG"]
V4_MARK = ["GTGCCAGCAGCCGCGGTAA", "GTGCCAGCCGCCGCGGTAA", "GTGCCAGCAGCCGCGGTGA",
           "TACGTAGGGGGCAAGCGTTATCCGG", "GCAAGCGTTATCCGGA", "GTTATCCGGA",
           "GTTGTCCGGA", "GTTAATCGGA", "GGGCGTAAAG", "GGGTTTAAAG"]


def probe_region(files, n_reads, head=60):
    """读开头 head bp 内 V3/V4 侧保守区的命中率 -> 高变区。

    实测判别力 (首 60 bp):
      PRJEB86129  (V4)      V3=0.00 V4=0.98
      PRJNA1471705(V3–V4)   V3=0.98 V4=0.00
      PRJNA1090543(V3–V4)   V3=0.65 V4=0.00
      PRJNA1028813(V3–V4)   V3=0.25~0.58 V4=0.00 (全部 83 个 run 均如此)
    "均无" 占比高是因为引物已被切掉且读数从其他位置起始 —— 属正常, 故阈值取得低,
    只在两侧都无信号 (各 <0.15) 时才判为未定; 否则取较高的一侧。
    """
    v3 = v4 = 0
    seen = 0
    for f in files:
        if seen >= n_reads:
            break
        try:
            with gzip.open(f, "rt", errors="replace") as fh:
                for i, line in enumerate(fh):
                    if i % 4 != 1:
                        continue
                    s = line.strip().upper()
                    if not s:
                        continue
                    h = s[:head]
                    seen += 1
                    if any(p in h for p in V3_MARK):
                        v3 += 1
                    elif any(p in h for p in V4_MARK):
                        v4 += 1
                    if seen >= n_reads:
                        break
        except Exception as e:
            print(f"    [warn] 区域探测读取失败 {os.path.basename(f)}: {e}")
    if seen == 0:
        return "16S(区域未定)", 0.0, 0.0
    f3, f4 = v3 / seen, v4 / seen
    if f3 < 0.15 and f4 < 0.15:
        return "16S(区域未定)", f3, f4
    return ("V3-V4" if f3 >= f4 else "V4"), f3, f4


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-run", type=int, default=150)
    a = ap.parse_args()

    rows = []
    for acc in sorted(os.path.basename(d) for d in glob.glob(os.path.join(RAW, "PRJ*"))):
        fs = sorted(glob.glob(os.path.join(RAW, acc, "*_1.fastq.gz")))
        if not fs:
            fs = sorted(glob.glob(os.path.join(RAW, acc, "*.fastq.gz")))
        if not fs:
            print(f"[skip] {acc}: 无本地 fastq")
            continue
        print(f"\n=== {acc}: {len(fs)} 个 R1 文件 ===")
        for f in fs:
            # run 名必须与 manifest 的 run 列一致, 才能 join。
            # 但单端队列 (PRJEB86129/PRJNA1028813) 的文件名是 `<run>.fastq.gz`,
            # 没有 `_1` 后缀 —— 原先只用 `_[12]\.fastq\.gz$` 去尾, 单端 run 名会残留
            # `.fastq.gz`, 导致与此处 join 全部落空。故分两步去后缀。
            run = re.sub(r"\.(fastq|fq)\.gz$", "", os.path.basename(f), flags=re.I)
            run = re.sub(r"_[12]$", "", run)
            lab, fr, hints, n = classify([f], a.per_run)
            if lab == "16S":
                region, f3, f4 = probe_region([f], a.per_run)
            else:
                region, f3, f4 = "", np.nan, np.nan
            rows.append({"cohort": acc, "run": run, "amplicon_type": lab,
                         "region": region,
                         "n_reads_examined": n,
                         "region_frac_V3": f3,
                         "region_frac_V4": f4,
                         "frac_16S": fr.get("16S", 0.0),
                         "frac_ITS": fr.get("ITS", 0.0),
                         "frac_host": fr.get("host", 0.0),
                         "frac_unknown": 1 - sum(fr.values())})
        d = pd.DataFrame([r for r in rows if r["cohort"] == acc])
        print(d["amplicon_type"].value_counts().to_string())

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(TAB, "amplicon_type_per_run.tsv"), sep="\t",
              index=False, float_format="%.4g")

    summ = (df.groupby(["cohort", "amplicon_type"]).size()
            .reset_index(name="n_runs"))
    tot = df.groupby("cohort").size().rename("n_total")
    summ = summ.merge(tot, on="cohort")
    summ["frac"] = summ["n_runs"] / summ["n_total"]
    summ.to_csv(os.path.join(TAB, "amplicon_type_summary.tsv"), sep="\t",
                index=False, float_format="%.4g")
    print("\n=== 汇总结论 ===")
    print(summ.to_string(index=False))

    reg = (df[df["amplicon_type"] == "16S"]
           .groupby(["cohort", "region"]).size().reset_index(name="n_runs"))
    if len(reg):
        print("\n=== 16S run 的高变区 (按签名反推, 非按长度猜测) ===")
        print(reg.to_string(index=False))

    # ---- 为混合项目导出"仅 16S"的 run 清单 ----
    for acc, sub in df.groupby("cohort"):
        types = set(sub["amplicon_type"])
        if types == {"16S"}:
            continue
        keep = sub[sub["amplicon_type"] == "16S"]["run"].tolist()
        out = os.path.join(MAN, f"{acc}_16S_only.tsv")
        pd.DataFrame({"run": keep}).to_csv(out, sep="\t", index=False)
        print(f"\n[混合项目] {acc}: {len(keep)}/{len(sub)} 个 run 是 16S "
              f"-> 写出 {os.path.basename(out)}")
        drop = sub[sub["amplicon_type"] != "16S"]
        print("  剔除的 run 类型分布: " +
              ", ".join(f"{k}={v}" for k, v in
                        drop["amplicon_type"].value_counts().items()))
    print(f"\n-> {TAB}/amplicon_type_per_run.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())