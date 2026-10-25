"""
27_asv_qc.py — DADA2 产出的跨队列质控与**命名协调核验**。

两件事:
 1. QC: 每队列的 ASV 数、reads 追踪、注释率、ASV 长度分布 (用于反推 16S 高变区)。
 2. 命名核验 (关键): AD 端 (SILVA 138.1 经本流水线) 的属名与 GMLP 属名的重叠率。
    重叠率低说明两侧无法直接取交集, Phase 3 会失真 —— 必须在这里先看到。

输出:
  results/tables/asv_qc_summary.tsv
  results/tables/genus_name_overlap.tsv        (两侧属名对照, 含未匹配者)
  results/tables/genus_name_overlap_summary.tsv

用法: python -I scripts/python/27_asv_qc.py
"""
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
ASV = os.path.join(ROOT, "results", "asv")
TAB = os.path.join(ROOT, "results", "tables")

sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def canon(name):
    """与 05_gmlp_harmonize.py / 25_intersect_candidates.py 完全一致的规范化。"""
    n = str(name).strip().replace("[", "").replace("]", "")
    n = re.sub(r"\s+", " ", n)
    n = re.sub(r"\s*group$", "", n, flags=re.I)
    n = n.replace("_", " ")
    return re.sub(r"\s+", " ", n).strip().lower()


def infer_region(lengths):
    """按拼接后 ASV 的长度分布反推 16S 高变区。

    V4 (515F/806R) 拼接后约 253 bp; V3–V4 (341F/805R) 约 460 bp;
    V3 (338F/518R) 约 180 bp; V4–V5 约 400 bp。用中位长度判断。
    """
    if not len(lengths):
        return "unknown", np.nan
    med = float(np.median(lengths))
    if med < 220:
        return "V3", med
    if med < 300:
        return "V4", med
    if med < 420:
        return "V4-V5", med
    if med < 520:
        return "V3-V4", med
    return "其他/长片段", med


def main():
    rows, detail = [], []
    for d in sorted(glob.glob(os.path.join(ASV, "PRJ*"))):
        acc = os.path.basename(d)
        f_asv = os.path.join(d, "asv_table.tsv")
        f_tax = os.path.join(d, "taxonomy.tsv")
        f_trk = os.path.join(d, "read_tracking.tsv")
        if not (os.path.exists(f_asv) and os.path.exists(f_tax)):
            print(f"[skip] {acc}: 尚未完成")
            continue

        trk = pd.read_csv(f_trk, sep="\t") if os.path.exists(f_trk) else None
        tax = pd.read_csv(f_tax, sep="\t", low_memory=False)
        asv = pd.read_csv(f_asv, sep="\t", low_memory=False)

        seqs = asv["sequence"].astype(str)
        lengths = seqs.str.len().values
        region, med = infer_region(lengths)

        lvl = list(tax.columns[2:])
        gen_c = lvl[5] if len(lvl) >= 6 else None
        sp_c = lvl[6] if len(lvl) >= 7 else None

        sample_cols = [c for c in asv.columns if c not in ("ASV", "sequence")]
        mat = asv[sample_cols].values.astype(float)
        total_reads = mat.sum()

        # 按属/种聚合 reads, 算注释率
        def covered(col):
            if col is None:
                return np.nan
            v = tax[col].astype(str)
            ok = v.notna() & (v != "") & (v.str.lower() != "na")
            return float(mat[ok.values, :].sum() / max(total_reads, 1))

        # 属标签 (与 22_dada2_denoise.R 的补前缀规则一致)
        if gen_c:
            fam_c = lvl[4] if len(lvl) >= 5 else None
            fam = tax[fam_c].astype(str) if fam_c else pd.Series([""] * len(tax))
            gen = tax[gen_c].astype(str)
            need = gen.str.match(r"^(UCG-[0-9]+|NK4[AB][0-9]* group)$", na=False)
            gf = np.where(need.values & fam.notna().values, fam + " " + gen, gen)
            gf = pd.Series(gf)
            gf = gf.replace({"nan": np.nan, "": np.nan, "NA": np.nan})
        else:
            gf = pd.Series([np.nan] * len(tax))

        n_genera = gf.dropna().nunique()
        rows.append({
            "cohort": acc,
            "n_samples": len(sample_cols),
            "n_asv": len(asv),
            "median_asv_len": med,
            "inferred_region": region,
            "total_reads": int(total_reads),
            "median_reads_per_sample": int(np.median(mat.sum(0))),
            "n_genera": int(n_genera),
            "genus_annotation_rate": covered(gen_c),
            "species_annotation_rate": covered(sp_c),
        })
        if gen_c:
            for g in gf.dropna().unique():
                detail.append({"cohort": acc, "genus": g, "canon": canon(g)})
        print(f"{acc}: {len(sample_cols)} 样本 | {len(asv):,} ASV | 中位长度 {med:.0f} bp "
              f"-> {region} | {int(n_genera)} 属 | 属注释率 {covered(gen_c):.1%}")

    if not rows:
        print("[error] 没有任何队列完成 DADA2")
        return 1
    qc = pd.DataFrame(rows)
    qc.to_csv(os.path.join(TAB, "asv_qc_summary.tsv"), sep="\t",
              index=False, float_format="%.4g")
    print("\n=== QC 汇总 ===")
    print(qc.to_string(index=False))

    # ---------------- 命名核验 ----------------
    g_path = os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab_harmonized.tsv")
    if not os.path.exists(g_path):
        g_path = os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab.tsv")
    if not os.path.exists(g_path) or not detail:
        print("\n[warn] 缺 GMLP 属表或 AD 端无结果, 跳过命名核验")
        return 0

    gmlp = pd.read_csv(g_path, sep="\t", index_col=0)
    gset = {canon(c): c for c in gmlp.columns}
    ad = pd.DataFrame(detail).drop_duplicates()
    ad["in_gmlp"] = ad["canon"].isin(gset)
    ad["gmlp_name"] = ad["canon"].map(gset)

    n_ad = ad["canon"].nunique()
    n_hit = int(ad.drop_duplicates("canon")["in_gmlp"].sum())
    print(f"\n=== 命名核验 ===")
    print(f"AD 端属名 (规范化后): {n_ad}")
    print(f"其中与 GMLP 属名匹配上: {n_hit} ({100*n_hit/max(n_ad,1):.1f}%)")
    print(f"GMLP 属名: {len(gset)}")
    unmatched = ad[~ad["in_gmlp"]]["genus"].drop_duplicates().tolist()
    print(f"未能匹配的 AD 端属名: {len(unmatched)}")
    if unmatched:
        print("  例: " + ", ".join(sorted(unmatched)[:25]))

    ad.to_csv(os.path.join(TAB, "genus_name_overlap.tsv"), sep="\t", index=False)
    pd.DataFrame([
        {"metric": "n_ad_genera", "value": n_ad},
        {"metric": "n_ad_genera_matched_gmlp", "value": n_hit},
        {"metric": "match_rate", "value": n_hit / max(n_ad, 1)},
        {"metric": "n_gmlp_genera", "value": len(gset)},
        {"metric": "n_ad_genera_unmatched", "value": len(unmatched)},
    ]).to_csv(os.path.join(TAB, "genus_name_overlap_summary.tsv"), sep="\t", index=False)
    print(f"\n-> {TAB}/asv_qc_summary.tsv")
    print(f"-> {TAB}/genus_name_overlap.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())