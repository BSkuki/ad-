"""
_dbg_qual.py — 对比各队列过滤后 reads 的 Phred 质量分取值分布。

动机: PRJNA1090543 的 dada() 里 loessErrfun 抛错 (被 tryCatch 吞掉),
而同样 V3-V4 双端、同样过滤参数的 PRJNA1471705 却能正常跑完 6 轮 selfConsist。
loessErrfun 是对 `Q -> 错误率` 做 loess 拟合, 若 Q 只有极少数取值 (NovaSeq 4 级分箱)
或方差退化, 拟合会直接失败。故先看 Q 的取值集合与频次, 这是最快的判别证据。

同时核对过滤目录里到底有几个 run 的 R1 (曾出现"只跑 78 个 run 却有 156 个
_1.fastq.gz"—— 是上一次全清单尝试留下的陈旧 ITS 文件)。

用法: python -I scripts/python/_dbg_qual.py
"""
import glob
import gzip
import os
import re
import sys
from collections import Counter

ROOT = r"D:\AD_brain_gut_project"
ASV = os.path.join(ROOT, "results", "asv")
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

COHORTS = ["PRJEB86129", "PRJNA1028813", "PRJNA1090543", "PRJNA1471705"]

# 从过滤后的文件名还原 run 名。
# 坑: 早期版本写成 .rstrip("_12") —— 那剥的是**字符集合** {_,1,2} 而不是后缀,
# 于是 ERR14656_1 -> "ERR14656" 看着对, 但 SRR2843591_1 -> "SRR284359" (砍掉了数字 1),
# 得到的 run 名对不上清单, 使"陈旧 run"审计凭空报出一堆幽灵 run。必须用正则只剥后缀。
FQ_RE = re.compile(r"\.(fastq|fq)(\.gz)?$", re.I)


def run_name(path):
    b = os.path.basename(path)
    b = FQ_RE.sub("", b)                       # 去掉 .fastq.gz / .fq.gz
    return re.sub(r"_[12]$", "", b)            # 只剥结尾的 _1 / _2


def qual_profile(path, n_reads=400):
    """返回 (长度分布, Q 值 Counter, 检查的 read 数)。"""
    lens = Counter()
    q = Counter()
    seen = 0
    with gzip.open(path, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i % 4 != 3:
                continue
            s = line.strip()
            seen += 1
            lens[len(s)] += 1
            for ch in s:
                q[ord(ch) - 33] += 1
            if seen >= n_reads:
                break
    return lens, q, seen


def main():
    for acc in COHORTS:
        base = os.path.join(ASV, acc)
        # 过滤目录现在按 run 子集分目录 (filtered / filtered_<tag>), 故要全扫。
        # 若只认 "filtered", PRJNA1090543 的 16S 子集会显示"无目录"而漏检。
        dirs = sorted(glob.glob(os.path.join(base, "filtered*")))
        dirs = [d for d in dirs if os.path.isdir(d)]
        if not dirs:
            print(f"\n=== {acc}: 无 filtered 目录 ===")
            continue

        for d in dirs:
            f1 = sorted(glob.glob(os.path.join(d, "*_1.fastq.gz")))
            allf = sorted(glob.glob(os.path.join(d, "*.fastq.gz")))
            print(f"\n=== {acc}/{os.path.basename(d)} ===")
            if not allf:
                print("  (空目录)")
                continue
            print(f"  文件数: {len(allf)} | 其中 *_1.fastq.gz: {len(f1)}")
            # 去重后的 run 名, 看是否混了两次运行的产物
            runs = sorted({run_name(x) for x in allf})
            print(f"  去重后不同 run: {len(runs)}  例: {runs[:3]}")

            pick = (f1 or allf)[0]
            lens, q, n = qual_profile(pick)
            print(f"  样本文件: {os.path.basename(pick)} ({n} 条 read)")
            print(f"  读长分布: {sorted(lens.items())[:6]}")
            tot = sum(q.values())
            top = q.most_common()
            print(f"  **不同 Q 取值个数 = {len(q)}**")
            print("  Q 频次(前 12): " +
                  " ".join(f"Q{k}={100*v/tot:.1f}%" for k, v in top[:12]))
            if len(q) <= 8:
                print("  -> 极少数取值: loess 拟合易失败, 需 USE_QUALS=FALSE")
            else:
                print("  -> 取值较多: 典型连续质量, USE_QUALS=TRUE")

    # ---- 过滤目录是否混了两次运行 ----
    print("\n=== 陈旧文件核对 ===")
    man = os.path.join(ROOT, "data", "public", "manifests",
                       "PRJNA1090543_16S_only.tsv")
    if not os.path.exists(man):
        return 0
    with open(man, encoding="utf-8") as f:
        rows = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    # 清单第一列是 run (表头为 "run"); 旧版直接拿整行当 run 名, 会带上其余列
    want = {r[0].strip() for r in rows[1:] if r[0].strip()}
    for d in sorted(glob.glob(os.path.join(ASV, "PRJNA1090543", "filtered*"))):
        if not os.path.isdir(d):
            continue
        have = {run_name(x) for x in glob.glob(os.path.join(d, "*.fastq.gz"))}
        extra = have - want
        print(f"  {os.path.basename(d)}: 16S 清单 {len(want)} 个 run | "
              f"目录里 {len(have)} 个 run | 清单外 {len(extra)} 个")
        if extra:
            print(f"    -> 陈旧/异源 run: {sorted(extra)[:5]}")
            print("    -> 后果: 按 glob 读此目录的代码会把 ITS 与 16S 混在一起")
    return 0


if __name__ == "__main__":
    sys.exit(main())