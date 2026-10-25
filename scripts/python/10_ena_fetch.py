"""
10_ena_fetch.py — 从 ENA 抓取研究元数据并下载 fastq (本机 NCBI 不可达, 走 ENA)。

用法:
  # 1) 列出某研究的所有 run + 关键元数据
  python -I scripts/python/10_ena_fetch.py meta PRJEB59009 PRJEB76849 ...
  #     -> results/tables/ena_run_meta.tsv, results/tables/ena_sample_meta.tsv

  # 2) 下载 fastq (并行, 断点续传)
  python -I scripts/python/10_ena_fetch.py download PRJEB59009 --jobs 4

  # 3) 只打印将要下载的链接 (不下载)
  python -I scripts/python/10_ena_fetch.py download PRJEB59009 --dry-run

设计: 只用标准库 + curl.exe (系统自带), 不依赖第三方包。
"""
import argparse
import csv
import json
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request

ROOT = r"D:\AD_brain_gut_project"
OUT_TAB = os.path.join(ROOT, "results", "tables")
RAW = os.path.join(ROOT, "data", "public", "raw")
PORTAL = "https://www.ebi.ac.uk/ena/portal/api"

RUN_FIELDS = ["run_accession", "study_accession", "secondary_study_accession",
              "sample_accession", "experiment_accession", "scientific_name",
              "library_strategy", "library_source", "library_layout",
              "instrument_platform", "instrument_model", "read_count",
              "base_count", "fastq_ftp", "fastq_bytes",
              "fastq_md5", "submitted_ftp", "first_public", "study_title",
              "sample_title", "experiment_title"]
SAMPLE_FIELDS = ["sample_accession", "secondary_sample_accession", "study_accession",
                 "sample_title", "scientific_name", "tax_id", "age", "sex",
                 "host_sex", "host_status", "host_phenotype", "disease",
                 "dev_stage", "country", "collection_date", "description",
                 "host_body_site", "environment_material"]


def portal(result, query, fields, limit=0):
    url = (f"{PORTAL}/search?result={result}&query={urllib.parse.quote(query)}"
           f"&fields={','.join(fields)}&format=tsv")
    if limit and limit > 0:
        url += f"&limit={limit}"
    req = urllib.request.Request(url, headers={"User-Agent": "ad-gut-project/1.0"})
    with urllib.request.urlopen(req, timeout=120) as fh:
        text = fh.read().decode("utf-8", "replace")
    if not text.strip():
        return []
    lines = text.rstrip("\n").split("\n")
    return list(csv.DictReader(lines, delimiter="\t"))


def cmd_meta(args):
    os.makedirs(OUT_TAB, exist_ok=True)
    runs, samples = [], []
    for acc in args.accessions:
        acc = acc.strip()
        q = f'study_accession="{acc}"' if acc.startswith("PRJ") and not acc.startswith("PRJNA") \
            else f'study_accession="{acc}"'
        try:
            r = portal("read_run", q, RUN_FIELDS)
            s = portal("sample", q, SAMPLE_FIELDS)
        except Exception as exc:              # noqa: BLE001
            print(f"[warn] {acc}: {exc}")
            continue
        for x in r:
            x["query_accession"] = acc
        for x in s:
            x["query_accession"] = acc
        runs += r
        samples += s
        n_amp = sum(1 for x in r if x.get("library_strategy") == "AMPLICON")
        n_wgs = sum(1 for x in r if x.get("library_strategy") == "WGS")
        n_fq = sum(1 for x in r if x.get("fastq_ftp"))
        print(f"{acc}: runs={len(r)} amplicon={n_amp} wgs={n_wgs} "
              f"with_fastq={n_fq} samples={len(s)}")
        if r:
            print(f"    title: {r[0].get('study_title', '')[:110]}")

    if runs:
        with open(os.path.join(OUT_TAB, "ena_run_meta.tsv"), "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(runs[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(runs)
        print(f"wrote {OUT_TAB}/ena_run_meta.tsv  ({len(runs)} runs)")
    if samples:
        # 合并同名字段, 补齐缺失列
        keys = []
        for s in samples:
            for k in s:
                if k not in keys:
                    keys.append(k)
        with open(os.path.join(OUT_TAB, "ena_sample_meta.tsv"), "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(samples)
        print(f"wrote {OUT_TAB}/ena_sample_meta.tsv  ({len(samples)} samples)")


def cmd_download(args):
    acc = args.accession
    dest = os.path.join(RAW, acc)
    os.makedirs(dest, exist_ok=True)
    q = f'study_accession="{acc}"'
    if args.strategy:
        q += f' AND library_strategy="{args.strategy}"'
    runs = portal("read_run", q, ["run_accession", "fastq_ftp", "fastq_md5",
                                  "library_strategy", "sample_accession"])
    urls = []
    for r in runs:
        if r.get("fastq_ftp"):
            for u, md5 in zip(r["fastq_ftp"].split(";"), (r.get("fastq_md5") or "").split(";")):
                urls.append(("https://" + u, md5, r["run_accession"]))
    print(f"{acc}: {len(runs)} runs, {len(urls)} fastq files")
    listfile = os.path.join(dest, "download_urls.txt")
    with open(listfile, "w", encoding="utf-8") as fh:
        for u, md5, run in urls:
            fh.write(f"{u}\t{md5}\t{run}\n")
    print(f"url list -> {listfile}")
    if args.dry_run:
        for u, _, _ in urls[:5]:
            print("  ", u)
        print("  ..." if len(urls) > 5 else "")
        return

    for i, (u, md5, run) in enumerate(urls, 1):
        fn = os.path.join(dest, os.path.basename(u))
        if os.path.exists(fn) and os.path.getsize(fn) > 0:
            if not md5 or md5_of(fn) == md5:
                continue
        print(f"[{i}/{len(urls)}] {os.path.basename(u)}")
        r = subprocess.run(["curl", "-sSL", "--retry", "5", "--retry-delay", "5",
                            "-C", "-", "-o", fn, u])
        if r.returncode != 0:
            print("   ! download failed")
            continue
        if args.verify and md5:
            got = md5_of(fn)
            if got != md5:
                print(f"   ! md5 mismatch ({got} != {md5}) -> deleting")
                os.remove(fn)
    print(f"done -> {dest}")


def md5_of(path):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("meta")
    m.add_argument("accessions", nargs="+")
    m.set_defaults(func=cmd_meta)
    d = sub.add_parser("download")
    d.add_argument("accession")
    d.add_argument("--jobs", type=int, default=4)
    d.add_argument("--strategy", default=None)
    d.add_argument("--dry-run", action="store_true")
    d.add_argument("--verify", action="store_true")
    d.set_defaults(func=cmd_download)
    args = ap.parse_args()
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())