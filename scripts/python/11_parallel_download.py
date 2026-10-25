"""
11_parallel_download.py — 从清单文件并行下载 fastq (断点续传 + md5 校验)。

为什么不用 xargs+shell: Windows Git Bash 下 IFS/引号转义容易把 URL 切坏,
Python 里显式解析制表符更可靠。

用法:
  python -I scripts/python/11_parallel_download.py            # 下载全部清单
  python -I scripts/python/11_parallel_download.py PRJNA1090543  # 只下一个队列
  python -I scripts/python/11_parallel_download.py --jobs 12

输出: data/public/raw/<ACC>/*.fastq.gz
"""
import argparse
import concurrent.futures as cf
import glob
import os
import subprocess
import sys
import threading
import time

import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
MAN = os.path.join(ROOT, "data", "public", "manifests")
RAW = os.path.join(ROOT, "data", "public", "raw")

_lock = threading.Lock()
_done = [0]
_total = [0]
_bytes = [0]


def md5_of(path, chunk=1 << 22):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def fetch(url, dest, md5=None):
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        if not md5 or md5_of(dest) == md5:
            with _lock:
                _done[0] += 1
            return "skip"
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + ".part"
    cmd = ["curl", "-sSL", "--retry", "6", "--retry-delay", "3",
           "--max-time", "1800", "-C", "-", "-o", tmp, url]
    r = subprocess.run(cmd)
    if r.returncode != 0 or not os.path.exists(tmp) or os.path.getsize(tmp) == 0:
        with _lock:
            print(f"  [fail] {os.path.basename(dest)} (curl rc={r.returncode})")
        return "fail"
    if md5 and md5_of(tmp) != md5:
        with _lock:
            print(f"  [md5 mismatch] {os.path.basename(dest)}")
        os.remove(tmp)
        return "badmd5"
    os.replace(tmp, dest)
    with _lock:
        _done[0] += 1
        _bytes[0] += os.path.getsize(dest)
        if _done[0] % 25 == 0 or _done[0] == _total[0]:
            print(f"  [{_done[0]}/{_total[0]}] {_bytes[0]/1e9:.2f} GB", flush=True)
    return "ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cohorts", nargs="*", default=None)
    ap.add_argument("--jobs", type=int, default=10)
    args = ap.parse_args()

    files = sorted(glob.glob(os.path.join(MAN, "*.tsv")))
    if args.cohorts:
        files = [f for f in files if os.path.basename(f)[:-4] in args.cohorts]
    if not files:
        print("[error] 无清单文件")
        return 1

    jobs = []
    for f in files:
        acc = os.path.basename(f)[:-4]
        d = pd.read_csv(f, sep="\t", dtype=str)
        for _, r in d.iterrows():
            for u, m in [(r.get("R1"), r.get("md5_R1")), (r.get("R2"), r.get("md5_R2"))]:
                if isinstance(u, str) and u.strip():
                    jobs.append((u.strip(), os.path.join(RAW, acc, os.path.basename(u)),
                                 m if isinstance(m, str) and m.strip() else None))
    _total[0] = len(jobs)
    print(f"队列 {[os.path.basename(f)[:-4] for f in files]}")
    print(f"待下载 fastq: {len(jobs)} 个, 并发 {args.jobs}")

    t0 = time.time()
    with cf.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = [ex.submit(fetch, u, d, m) for u, d, m in jobs]
        res = [f.result() for f in cf.as_completed(futs)]
    import collections
    print(f"\n结果: {dict(collections.Counter(res))}")
    print(f"耗时 {time.time()-t0:.0f}s, 累计 {_bytes[0]/1e9:.2f} GB")
    return 0


if __name__ == "__main__":
    sys.exit(main())