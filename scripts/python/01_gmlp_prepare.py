"""
01_gmlp_prepare.py — 清理 GMLP 广西长寿人群属水平丰度表 + 元数据。

输入  : data/gmlp/level-6.txt   (735 个属 + 12 个元数据列, 1575 样本, 已合并)
输出  : data/gmlp/gmlp_genus_relab.tsv   (样本 x 属, 相对丰度, 行和=1)
        metadata/gmlp_metadata.tsv       (样本 x 协变量)
        results/tables/gmlp_sample_qc.tsv

用法  : python -I scripts/python/01_gmlp_prepare.py
"""
import csv
import os
import sys

ROOT = r"D:\AD_brain_gut_project"
IN = os.path.join(ROOT, "data", "gmlp", "level-6.txt")

META_COLS = ["sample_type", "sex", "age", "Group", "Status", "BMI",
             "drinking_alcohol", "drinking_tea", "hypertension"]
DROP_TAXA = {"others"}          # 非分类学单元


def main():
    with open(IN, newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))

    header = rows[0]
    # 元数据列固定在尾部
    assert header[-len(META_COLS):] == META_COLS, header[-12:]
    taxon_cols = [c for c in header[1:-len(META_COLS)] if c not in DROP_TAXA]
    meta_cols = META_COLS

    samples, abund, meta, qc = [], [], [], []
    for row in rows[1:]:
        sid = row[0]
        if not sid:
            continue
        taxa = row[1:-len(meta_cols)]
        md = row[-len(meta_cols):]
        vals = {c: float(v) if v not in ("", "NA") else 0.0
                for c, v in zip(header[1:-len(meta_cols)], taxa) if c in taxon_cols}
        total = sum(vals.values())
        samples.append(sid)
        if total > 0:
            abund.append({k: v / total for k, v in vals.items()})
        else:
            abund.append({k: 0.0 for k in vals})
        rec = dict(zip(meta_cols, md))
        rec["Sample-id"] = sid
        meta.append(rec)
        qc.append({
            "Sample-id": sid,
            "raw_sum": round(total, 4),
            "n_taxa_detected": sum(1 for v in vals.values() if v > 0),
            "age": md[2],
            "Group": md[3],
            "Status": md[4],
            "sex": md[1],
        })

    os.makedirs(os.path.join(ROOT, "metadata"), exist_ok=True)
    os.makedirs(os.path.join(ROOT, "results", "tables"), exist_ok=True)

    with open(os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab.tsv"),
              "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Sample-id"] + taxon_cols)
        for sid, d in zip(samples, abund):
            w.writerow([sid] + [f"{d.get(c, 0.0):.8g}" for c in taxon_cols])

    with open(os.path.join(ROOT, "metadata", "gmlp_metadata.tsv"),
              "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["Sample-id"] + meta_cols, delimiter="\t")
        w.writeheader()
        w.writerows(meta)

    with open(os.path.join(ROOT, "results", "tables", "gmlp_sample_qc.tsv"),
              "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(qc)

    print(f"samples       : {len(samples)}")
    print(f"genera        : {len(taxon_cols)}")
    print(f"groups        : {dict(sorted(_count(meta, 'Group').items()))}")
    print(f"status        : {dict(sorted(_count(meta, 'Status').items()))}")
    print(f"raw row-sum   : min={min(float(q['raw_sum']) for q in qc):.2f} "
          f"max={max(float(q['raw_sum']) for q in qc):.2f} "
          f"median={sorted(float(q['raw_sum']) for q in qc)[len(qc)//2]:.2f}")
    ages = [int(m["age"]) for m in meta if m["age"].isdigit()]
    print(f"age           : min={min(ages)} max={max(ages)} n_with_age={len(ages)}")


def _count(meta, key):
    out = {}
    for m in meta:
        out[m[key]] = out.get(m[key], 0) + 1
    return out


if __name__ == "__main__":
    sys.exit(main())