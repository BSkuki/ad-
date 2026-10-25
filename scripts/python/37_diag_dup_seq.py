#!/usr/bin/env python3
"""37_diag_dup_seq.py — 诊断参考库里的**重复序列**是怎么来的。

规则 B 首跑自检未过: 输出 95,448 条里有 21,128 条重复序列 (源库可解释上限只有 337)。
在调参数之前必须弄清机制 —— 重复序列会让 assignTaxonomy 的投票偏向重复的那个分类,
也可能说明我的槽位逻辑有洞。

用法: python -I -X utf8 37_diag_dup_seq.py <ref.fa.gz> [n_show=8]
"""
import sys, gzip, hashlib
from collections import defaultdict


def iter_recs(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        hdr, buf = None, []
        for line in fh:
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(buf)
                hdr, buf = line.rstrip("\n"), []
            else:
                buf.append(line.strip())
        if hdr is not None:
            yield hdr, "".join(buf)


def main():
    path = sys.argv[1]
    n_show = int(sys.argv[2]) if len(sys.argv) > 2 else 8

    by_seq = defaultdict(list)     # md5(seq) -> [(hdr, len(seq), raw_seq_head)]
    n = 0
    for hdr, seq in iter_recs(path):
        n += 1
        hs = hashlib.md5(seq.upper().replace("U", "T").encode()).hexdigest()
        by_seq[hs].append((hdr, len(seq), seq[:40], seq))
    dups = {k: v for k, v in by_seq.items() if len(v) > 1}
    extra = sum(len(v) - 1 for v in dups.values())
    print("文件: %s" % path)
    print("总条数: %d; 不同序列: %d; **重复序列** (多出的条数): %d" % (n, len(by_seq), extra))
    print()

    # 分类重复的成因
    same_hdr = 0        # 表头也完全一样
    diff_case = 0       # 大写化后相同, 但原始串不同 (大小写/U-T 差异)
    diff_hdr = 0        # 表头不同 -> 同序列挂在不同分类路径下
    for k, v in list(dups.items())[:5000]:
        raws = {x[3] for x in v}
        if len(raws) == 1:
            same_hdr += 1 if len({x[0] for x in v}) == 1 else 0
            if len({x[0] for x in v}) > 1:
                diff_hdr += 1
        else:
            diff_case += 1
    print("抽查前 5000 组重复的成因:")
    print("  原始序列完全相同、**表头也相同**: %d  (纯重复条目)" % same_hdr)
    print("  原始序列完全相同、**表头不同**: %d  (同序列挂在不同分类路径下)" % diff_hdr)
    print("  原始序列**不同** (大小写 / U-T 等写法差异): %d" % diff_case)
    print()

    print("=== 前 %d 组重复的明细 ===" % n_show)
    for i, (k, v) in enumerate(list(dups.items())[:n_show]):
        print("[组 %d] 序列长度 %s" % (i + 1, sorted({x[1] for x in v})))
        for hdr, ln, head, raw in v:
            print("    %-110s" % hdr[:110])
            print("        raw前40: %s%s" % (head, "  <- 含小写" if raw[:40] != raw[:40].upper() else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())