#!/usr/bin/env python3
"""32_trim_ref_region.py — 把 SILVA 参考库裁剪到本项目的扩增子窗口。

为什么需要 (2026-10-24 定案):
  `assignTaxonomy` 的内存由**参考库**决定, 与查询表无关。实测: 查询表只有
  102 x 3866 也照样在 37 秒内 `Error: Memory allocation failed.`, 而且是在
  **独占 8.5 GB 空闲内存**的机器上 —— 所以"独占机器"不是解法 (6/6 全败)。
  该步要为参考库建一张 8-mer 计数稀疏矩阵 (维度 4^8 = 65536 x 参考序列数),
  非零元素数约等于参考库**总碱基数**; 全长 SILVA NR99 是 6.26 亿碱基, 放不下。
  而我们的读数只覆盖一个窗口: **窗口外的 k-mer 在读数里永远不可能出现**, 却照样
  进矩阵。裁掉它们是纯赚 —— 这正是 DADA2 官方"区域特异 SILVA 训练集"的做法。
  用户 2026-10-24 决定走这条路 (而不是分块分类, 后者是对分类器的近似)。

各队列扩增子区 (由 filtered 读数的起始序列判定, 不是照抄元数据):
  PRJEB86129    起始 TACGTAGGGGGCAAGCGTTAT...  -> V4     (515F-806R)
  PRJNA1028813  起始 TGGGGAATATTGGACAATGGG...  -> V3-V4  (上游引物已被提交者切除)
  PRJNA1471705  起始 GACTCCTACGGGAGGCAGCAG...  -> V3-V4  (341F 仍在)
  PRJNA1090543  (待核)                          -> V3-V4
  **V4 ⊂ V3-V4**, 所以一份 V3-V4 库对四个队列都够用。

窗口定义 (均在正链上):
  起点 = F 引物匹配的起点      (V4 用 515F-Y 简并; V3-V4 用 341F 简并)
  终点 = 806R 反向互补位点的末尾 (取保守核心 GTAGTCC 的末尾, 精确落位)
定位不到的序列 (引物位点错配 / 非全长 / 非 16S) **保留全长, 不丢任何参考序列** ——
它们多出来的 k-mer 匹配不上读数, 只是多占一点内存, 不会导致错误注释。

流式处理 (生成器 + gzip), 不把 626 Mbp 全读进内存 —— 队列在跑时不能抢内存。

用法:
  python -I 32_trim_ref_region.py <ref.fa.gz> V4|V3V4 <out.fa.gz>
"""
import gzip
import re
import sys
from collections import Counter

# --- 起点锚: F 引物 -------------------------------------------------------
# 515F-Y (简并): GTGYCAGCMGCCGCGGTAA。用严格版会把"引物位点有错配"误判成
# "不是 16S", 从而高估丢弃量 —— 故用简并式, 并留一个高度保守的核心做兜底。
F515 = re.compile("GTG[CT]CAGC[AC]GCCGCGGTAA")
F515_CORE = re.compile("CCAGCAGCCGCGGTAA")
# 341F: 经典 CCTACGGGAGGCAGCAG 与简并 CCTACGGGNGGCWGCAG 合并成一条式样。
F341 = re.compile("CCTACGGG[ACGT]GGC[AT]GCAG")

# --- 终点锚: 806R 的反向互补 ---------------------------------------------
# 806R = GGACTACNVGGGTWTCTAAT (20 bp); 其反向互补落在正链上:
#   A T T A G A W A C C C B N G T A G T C C   (20 bp, 与 806R 逐位对应)
# 三级, **按特异性从高到低**依次尝试 —— 顺序不能反:
#   若先用 7 bp 的 GTAGTCC, 它在 600 bp 内约有 1/4^7*600 = 3.6% 的偶然命中率,
#   一旦在真正的 806R 位点**上游**偶然命中, 窗口就被截短, 参考序列的 V4 尾段被丢掉
#   (这是"静默丢信息", 不会报错)。先用 20 bp 全一致序列定位, 基本不可能撞车。
R806_FULL = re.compile("ATTAGA[AT]ACCC[ACGT][ACGT]GTAGTCC")   # 806R 反向互补全体
R806_WIDE = re.compile("ATTAGA[AT]ACCC")                      # 保守中段 12 bp
R806_CORE = re.compile("GTAGTCC")                             # 末 7 bp, 最后兜底

REGIONS = {
    "V4":   [(F515, "515F"), (F515_CORE, "515core")],
    "V3V4": [(F341, "341F")],
}
LEN_MIN, LEN_MAX = 150, 700     # 窗口长度的合理范围 (V4 约 292 bp, V3-V4 约 465 bp)


def seq_iter(path):
    """流式产出 (header, seq)。不整库入内存。"""
    with gzip.open(path, "rt") as fh:
        head, chunks = None, []
        for line in fh:
            if line.startswith(">"):
                if head is not None:
                    yield head, "".join(chunks)
                head, chunks = line[1:].strip(), []
            else:
                chunks.append(line.strip())
        if head is not None:
            yield head, "".join(chunks)


def window(seq, fwd_pats):
    """返回 ((start, end), 起点锚名, 终点锚名) 或 None。"""
    m = which = None
    for pat, nm in fwd_pats:
        m = pat.search(seq)
        if m:
            which = nm
            break
    if not m:
        return None
    f = m.start()
    # 三级终点锚, 特异性优先 (理由见 R806_* 上方注释)
    for pat, nm, pad in ((R806_FULL, "full20", 0),
                         (R806_WIDE, "wide12", 8),    # 中段之后还有 8 bp 才到位点末尾
                         (R806_CORE, "core7", 0)):
        r = pat.search(seq, f + 1)
        if r:
            end = r.end() + pad
            break
    else:
        return None
    t = end - f
    if LEN_MIN <= t <= LEN_MAX:
        return (f, end), which, nm
    return None


def main(ref_path, region, out_path):
    fwd_pats = REGIONS[region]
    n = trimmed = kept_full = 0
    bases_full = bases_out = 0
    fail_phyla = Counter()
    fail_lens = Counter()
    lens = Counter()
    anchor_f = Counter()
    anchor_r = Counter()

    with gzip.open(out_path, "wt") as out:
        for head, seq in seq_iter(ref_path):
            n += 1
            L = len(seq)
            bases_full += L
            w = window(seq, fwd_pats)
            if w:
                (f, e), aw, ar = w
                s = seq[f:e]
                trimmed += 1
                lens[e - f] += 1
                anchor_f[aw] += 1
                anchor_r[ar] += 1
            else:
                s = seq              # 定位不到 -> 保留全长, 不丢参考序列
                kept_full += 1
                fail_lens[min(L // 100 * 100, 3000)] += 1
                phylum = head.split(";")[1] if ";" in head else "?"
                fail_phyla[phylum] += 1
            bases_out += len(s)
            out.write(">%s\n%s\n" % (head, s))

    print("区域: %s   参考库: %s" % (region, ref_path))
    print("输出: %s" % out_path)
    print("参考序列总数:      %d" % n)
    print("  裁剪到窗口:      %d  (%.1f%%)" % (trimmed, trimmed / n * 100))
    print("  定位不到(留全长): %d  (%.1f%%)  <- 未丢弃任何参考序列" % (kept_full, kept_full / n * 100))
    print("  起点锚命中: %s" % dict(anchor_f))
    print("  终点锚命中: %s" % dict(anchor_r))
    print()
    if lens:
        ls = sorted(lens)
        tot = sum(k * v for k, v in lens.items())
        print("窗口长度: 最小 %d  中位 %d  均值 %.0f  最大 %d" % (ls[0], ls[len(ls) // 2], tot / trimmed, ls[-1]))
    print("碱基数: %d -> %d" % (bases_full, bases_out))
    print("保留比例: %.3f   内存约降为 1/%.2f" % (bases_out / bases_full, bases_full / bases_out))
    print()
    print("留全长的序列长度分布(每100bp一档): %s" % sorted(fail_lens.items())[:12])
    print("留全长的序列 top8 门:")
    for p, c in fail_phyla.most_common(8):
        print("   %s: %d" % (p, c))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    r, reg, o = sys.argv[1], sys.argv[2], sys.argv[3]
    if reg not in REGIONS:
        sys.exit("区域只能是 %s" % list(REGIONS))
    main(r, reg, o)