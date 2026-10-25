"""
21_build_manifests.py — 为每个 AD 16S 队列构建 (样本 -> 分组) 映射与 fastq 清单。

分组标签来源优先级:
  1) ENA library_name  (如 PRJNA1090543: "AD13.fq" / "fAD01.fq" / "C43.fq" / "fC12.fq")
  2) ENA sample_title  (如 PRJNA1471705: "participant AD22" / "MCI64" / "NC60")
  3) 人工策展表 data/public/<ACC>_curated.tsv  (列: run_accession, group)

输出:
  data/public/manifests/<ACC>.tsv        每行一个 run: run, sample, group, group_detail, R1, R2
  data/public/manifests/<ACC>.summary.tsv 分组计数 + 下载体积

用法: python -I scripts/python/21_build_manifests.py
"""
import os
import re
import sys
import urllib.parse
import urllib.request
import csv

ROOT = r"D:\AD_brain_gut_project"
PUB = os.path.join(ROOT, "data", "public")
OUT = os.path.join(PUB, "manifests")
PORTAL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = ["library_name", "sample_title", "scientific_name", "fastq_ftp",
          "fastq_md5", "fastq_bytes", "library_layout", "read_count"]

# ---------------------------------------------------------------- 队列配置
# pattern -> (group, detail);  顺序敏感, 先匹配先赢
# keep_sci: 若给出, 仅保留 scientific_name 含该子串的行 (用于剔除非肠道子集)
COHORTS = {
    "PRJNA1090543": {
        "note": "浙江大学 AD vs 对照 (含家族性), 156 样本",
        "rules": [(r"^fAD", "AD", "familial_AD"),
                  (r"^AD", "AD", "sporadic_AD"),
                  (r"^fC", "CTRL", "familial_control"),
                  (r"^C", "CTRL", "control")],
        "field": "library_name",
    },
    "PRJNA1471705": {
        "note": "丽水学院 AD 谱系 (AD/MCI/NC), 35 样本",
        "rules": [(r"^AD", "AD", "AD"),
                  (r"^MCI", "MCI", "MCI"),
                  (r"^NC", "CTRL", "normal_control")],
        "field": "sample_title",
    },
    # 哈萨克斯坦 Astana, 16S V3-V4, 论文 Table 1: Control 42 / AD 41 (PMID 39346576)
    # 注意: sample_title 全是 "Alzheimer" (误导), 分组只在 library_name 前缀 C/D
    "PRJNA1028813": {
        "note": "哈萨克斯坦 AD vs 对照, 16S V3-V4, 83 样本",
        "rules": [(r"^C", "CTRL", "control"),
                  (r"^D", "AD", "Alzheimer")],
        "field": "library_name",
    },
    # 波多黎各 UPR, 16S V4 (515F/805R) (PMID 40764790)
    # 命名: 14626.AD.<E=feces|S=saliva>.<编号>[C];  尾部 C = Control
    "PRJEB86129": {
        "note": "波多黎各 AD vs 对照, 16S V4, 肠道子集",
        "keep_sci": "gut",
        "special": "trailing_C_is_control",
        "rules": [],
        "field": "library_name",
    },
    # 美国 Arizona, 死后脑组织 16S V4 (PMID 39061418)
    # sample_title: "<编号>_<组> group_<脑区> region";  组: AD/HPC/MCI/NDN
    "PRJNA1129202": {
        "note": "脑组织 16S V4 (SFG/ITG), AD/HPC/MCI/NDN 各 12 人 — 脑侧对照",
        "tissue": "brain",
        "special": "brain_tissue",
        "rules": [],
        "field": "sample_title",
    },
}


def fetch(acc):
    url = (f"{PORTAL}?accession={acc}&result=read_run"
           f"&fields={','.join(FIELDS)}&format=tsv")
    req = urllib.request.Request(url, headers={"User-Agent": "ad-gut/1.0"})
    with urllib.request.urlopen(req, timeout=180) as fh:
        text = fh.read().decode("utf-8", "replace")
    rows = list(csv.DictReader(text.rstrip("\n").split("\n"), delimiter="\t"))
    return rows


def label_for(value, rules):
    v = str(value or "").strip()
    # 去掉扩展名与尾随数字, 便于用前缀匹配 (AD13.fq -> AD)
    stem = re.sub(r"\.(fq|fastq)(\.gz)?$", "", v, flags=re.I)
    for pat, grp, det in rules:
        if re.match(pat, stem, flags=re.I):
            return grp, det
    return None, None


def main():
    os.makedirs(OUT, exist_ok=True)
    grand = []
    for acc, cfg in COHORTS.items():
        rows = fetch(acc)
        # 肠道子集过滤
        if cfg.get("keep_sci"):
            rows = [r for r in rows
                    if cfg["keep_sci"].lower() in (r.get("scientific_name") or "").lower()]
        man, nolabel = [], 0
        for r in rows:
            raw = r.get(cfg["field"], "")
            if cfg.get("special") == "trailing_C_is_control":
                stem = re.sub(r"\.(fq|fastq)(\.gz)?$", "", str(raw), flags=re.I).strip()
                if stem.upper().endswith("NC"):
                    nolabel += 1
                    continue
                grp = "CTRL" if stem.upper().endswith("C") else "AD"
                det = "control" if grp == "CTRL" else "Alzheimer"
            elif cfg.get("special") == "brain_tissue":
                m = re.match(r"^(\d+)_(AD|HPC|MCI|NDN)\s+group_(\w+)\s+region",
                             str(raw), flags=re.I)
                if not m:
                    nolabel += 1
                    continue
                grp = m.group(2).upper()
                det = m.group(3).upper()          # 脑区 SFG / ITG
            else:
                grp, det = label_for(raw, cfg["rules"])
                if grp is None:
                    # 回退: 另一字段也试一次
                    alt = "sample_title" if cfg["field"] == "library_name" else "library_name"
                    grp, det = label_for(r.get(alt, ""), cfg["rules"])
            if grp is None:
                nolabel += 1
                continue
            ftp = [u for u in (r.get("fastq_ftp") or "").split(";") if u]
            md5 = [m for m in (r.get("fastq_md5") or "").split(";") if m]
            lay = (r.get("library_layout") or "").upper()
            rec = {
                "run": r.get("run_accession", ""),
                "sample": r.get("sample_accession", "") or r.get("run_accession", ""),
                "group": grp,
                "group_detail": det,
                "source_label": str(raw).strip(),
                "layout": lay,
                "R1": "https://" + ftp[0] if ftp else "",
                "R2": ("https://" + ftp[1]) if (lay == "PAIRED" and len(ftp) > 1) else "",
                "md5_R1": md5[0] if md5 else "",
                "md5_R2": md5[1] if len(md5) > 1 else "",
                "read_count": r.get("read_count", ""),
            }
            man.append(rec)

        if not man:
            print(f"[warn] {acc}: 0 个样本带标签 (共 {len(rows)} runs)")
            continue
        man.sort(key=lambda x: (x["group"], x["run"]))
        path = os.path.join(OUT, f"{acc}.tsv")
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(man[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(man)

        from collections import Counter
        cnt = Counter(x["group"] for x in man)
        det = Counter(x["group_detail"] for x in man)
        bytes_r1 = sum(int(x["read_count"] or 0) for x in man)
        print(f"=== {acc}  ({cfg['note']})")
        print(f"    runs={len(rows)} 带标签={len(man)} 无标签={nolabel}")
        print(f"    分组: {dict(cnt)}")
        print(f"    细分: {dict(det)}")
        print(f"    总 reads (R1): {bytes_r1:,}")
        print(f"    -> {path}")

        for k, v in cnt.items():
            grand.append({"cohort": acc, "group": k, "n": v})
    print("\n=== 汇总 ===")
    for g in grand:
        print(f"  {g['cohort']:14s} {g['group']:6s} n={g['n']}")


if __name__ == "__main__":
    sys.exit(main())