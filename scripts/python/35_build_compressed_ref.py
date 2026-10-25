#!/usr/bin/env python3
"""35_build_compressed_ref.py — 按"分类学感知"规则把 SILVA NR99 压到本机能装下的规模。

背景 (2026-10-24 实测):
  dada2::assignTaxonomy 的内存**只随参考序列条数增长**(约 130~200 kB/条), 与总碱基数无关。
  全库 438,185 条 -> 约 70 GB, 本机 (15.2 GB) 装不下; 裁掉碱基完全无用。
  而 33_ref_compress_feasibility.py 实测: 这个库的冗余极大 ——
    不同属 5,806; 不同 (属, 种) 名对 16,776; 每属条数中位 5 / 均值 67.7 / **最大 32,240**;
    且 **56% 的种名只有 1 条参考支持**。
  所以"每属 1 条 + 每个(属,种)对 1 条"= 22,582 条即可**同时保住全部属与全部种名**。

规则 A (必须显式写清, 否则结论无意义):
  组 1: 每个 **属**(第 6 级)保留 1 条代表;
  组 2: 每个 **(属, 种)** 名对(L2 口径, 见下)保留 1 条代表;
  取两组并集; 一条序列可同时充当两个组的代表, 但**只输出一次**。

L2 种名口径 (与 docs/PROGRESS_REPORT §4.5 一致):
  第 7 级字段恰好两个词, 第二词形如种加词且不是占位词(uncultured/sp./bacterium/...)。

"代表"如何挑 (关键, 不是随便拿第一条):
  查询是**扩增子片段**, 而 8-mer 比较只发生在参考与查询**重叠的那段**上 ——
  所以一条参考有没有用, 取决于它**在扩增子窗口里**的内容。
  故: 组内取**窗口序列最常见**的那条作代表(众数), 即"最像本组典型成员"者;
      平局按窗口序列字典序最小者(**保证可复现**, 不依赖文件顺序之外的不确定因素);
      若全组都提不出窗口, 退回"最长者";
      最后兜底: 若众数那条始终没出现, 补最长者。
  ⚠️ 输出的是**全长序列**。内存只与条数有关, 缩短碱基没有收益, 反而可能丢信息 ——
     窗口**只作挑选判据**, 不出现在输出里。

用法:
  python -I 35_build_compressed_ref.py <silva_train.fa.gz> <out.fa.gz> [报告.txt]

输出:
  out.fa.gz  —— 压缩后的参考库 (规则 A)
  报告       —— 规则、条数、属/种名覆盖**自检**; 覆盖不满 100% 则脚本报错退出
"""
import gzip
import hashlib
import re
import sys
from collections import Counter, defaultdict

# ---- 与 32_trim_ref_region.py 同一套锚点: 仅用于"提取窗口"作挑选判据 ----
F515 = re.compile("GTG[CT]CAGC[AC]GCCGCGGTAA")
F515_CORE = re.compile("CCAGCAGCCGCGGTAA")
F341 = re.compile("CCTACGGG[ACGT]GGC[AT]GCAG")
R806_FULL = re.compile("ATTAGA[AT]ACCC[ACGT][ACGT]GTAGTCC")
R806_WIDE = re.compile("ATTAGA[AT]ACCC")
R806_CORE = re.compile("GTAGTCC")
LEN_MIN, LEN_MAX = 150, 700

PLACE = {"uncultured", "unidentified", "bacterium", "sp", "spp", "metagenome",
         "environmental", "unknown", "cf", "aff", "symbiont"}


def levels(header):
    parts = header[1:].strip().split(";")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def species_of(parts):
    """L2 口径: 返回种加词, 或 None。"""
    if len(parts) < 7:
        return None
    toks = parts[6].split()
    if len(toks) != 2:
        return None
    w2 = toks[1].lower().strip(".")
    if w2 in PLACE or not re.fullmatch(r"[a-z][a-z\-]{2,}", w2):
        return None
    return toks[1]


def window(seq):
    """返回扩增子窗口子串, 或 None。终点锚三级, 特异性优先。"""
    m = None
    for pat in (F515, F515_CORE, F341):
        m = pat.search(seq)
        if m:
            break
    if not m:
        return None
    f = m.start()
    end = None
    for pat, pad in ((R806_FULL, 0), (R806_WIDE, 8), (R806_CORE, 0)):
        r = pat.search(seq, f + 1)
        if r:
            end = r.end() + pad
            break
    if end is None or not (LEN_MIN <= end - f <= LEN_MAX):
        return None
    return seq[f:end]


def iter_recs(path):
    """流式产出 (header, sequence)。不整库入内存。"""
    hdr = None
    buf = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(buf)
                hdr, buf = line.rstrip("\n"), []
            else:
                buf.append(line.strip())
    if hdr is not None:
        yield hdr, "".join(buf)


def parse(hdr, seq):
    p = levels(hdr)
    genus = p[5].strip() if len(p) >= 6 else ""
    sp = species_of(p) if genus else None
    return genus, sp, window(seq)


def modal(cnt):
    """众数; 平局取字典序最小 -> 可复现。"""
    if not cnt:
        return None
    return min(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0]


def emit(out, hdr, seq):
    out.write(hdr + "\n")
    for i in range(0, len(seq), 70):
        out.write(seq[i:i + 70] + "\n")
    return 1


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    src, dst = sys.argv[1], sys.argv[2]
    rep = sys.argv[3] if len(sys.argv) > 3 else (dst + ".report.txt")

    # ---------- 第一遍: 各组内窗口序列的众数 ----------
    g_cnt, g_none = defaultdict(Counter), Counter()
    gs_cnt, gs_none = defaultdict(Counter), Counter()
    g_seen, gs_seen = set(), set()
    # 序列 -> 它出现过的不同 (属,种) 名对。用于后面给"重复序列"**归因**:
    # 源库里同一条序列可能带多个不同种名 (SILVA 的历史遗留), 这时两个名字都得留,
    # 于是同一条序列会被输出两次 —— 这是**继承自源库**的性质, 不是本脚本的错。
    seq_first_key = {}
    seq_keys = {}
    n_in = 0
    for hdr, seq in iter_recs(src):
        n_in += 1
        genus, sp, win = parse(hdr, seq)
        if not genus:
            continue
        g_seen.add(genus)
        if win:
            g_cnt[genus][win] += 1
        else:
            g_none[genus] += 1
        if sp:
            k = (genus, sp)
            gs_seen.add(k)
            if win:
                gs_cnt[k][win] += 1
            else:
                gs_none[k] += 1
            hs = hashlib.md5(seq.upper().replace("U", "T").encode()).hexdigest()
            if hs not in seq_first_key:
                seq_first_key[hs] = k
            elif seq_first_key[hs] != k:
                seq_keys.setdefault(hs, {seq_first_key[hs]}).add(k)
    # 源库中"一名多序列"能解释的重复上限 = 每条冲突序列的 (不同名对数 - 1) 之和
    dup_expected_max = sum(len(v) - 1 for v in seq_keys.values())
    g_modal = {g: modal(g_cnt[g]) for g in g_seen}
    gs_modal = {k: modal(gs_cnt[k]) for k in gs_seen}
    print("第一遍: %d 条; 属 %d 个; (属,种) 对 %d 个" % (n_in, len(g_seen), len(gs_seen)))
    print("  提不出窗口的属: %d; 提不出窗口的(属,种)对: %d" % (len(g_none), len(gs_none)))
    print("  源库中同一序列带多个不同种名的: %d 条 -> 可解释重复上限 %d"
          % (len(seq_keys), dup_expected_max))

    # ---------- 第二遍: 选代表并写出 ----------
    g_have, gs_have = set(), set()
    g_fb, gs_fb = {}, {}          # 兜底候选: 组 -> (长度, hdr, seq)
    n_out = 0
    with gzip.open(dst, "wt") as out:
        for hdr, seq in iter_recs(src):
            genus, sp, win = parse(hdr, seq)
            if not genus:
                continue
            # 先判定本记录能填哪些槽, 再决定是否输出 —— 避免同一条被写两次
            hit_g = (genus not in g_have and win is not None and g_modal.get(genus) == win)
            hit_s = (sp is not None and (genus, sp) not in gs_have
                     and win is not None and gs_modal.get((genus, sp)) == win)
            if hit_g or hit_s:
                n_out += emit(out, hdr, seq)
                if hit_g:
                    g_have.add(genus)
                if hit_s:
                    gs_have.add((genus, sp))
                continue
            if genus not in g_have:
                prev = g_fb.get(genus)
                if prev is None or len(seq) > prev[0]:
                    g_fb[genus] = (len(seq), hdr, seq)
            if sp is not None:
                k = (genus, sp)
                if k not in gs_have:
                    prev = gs_fb.get(k)
                    if prev is None or len(seq) > prev[0]:
                        gs_fb[k] = (len(seq), hdr, seq)
        # 兜底
        n_fb = 0
        for g in sorted(g_seen):
            if g not in g_have and g in g_fb:
                _l, hdr, seq = g_fb[g]
                n_out += emit(out, hdr, seq); g_have.add(g); n_fb += 1
        for k in sorted(gs_seen):
            if k not in gs_have and k in gs_fb:
                _l, hdr, seq = gs_fb[k]
                n_out += emit(out, hdr, seq); gs_have.add(k); n_fb += 1

    # ---------- 自检: 覆盖必须满分, 否则这个库不能用 ----------
    # ⚠️ 判重必须按**序列**, 不能按表头。dada2 版 SILVA 训练库的表头**只含分类学、
    #    不含 accession**, 所以两条不同序列只要分类路径相同, 表头就逐字相同 ——
    #    按表头判重会把这种正常情况误报成重复 (初版就踩了这个坑, 报出 84 个"重复")。
    missing_g = g_seen - g_have
    missing_s = gs_seen - gs_have
    dup_seq = 0
    dup_hdr = 0
    seen_seq, seen_hdr = set(), set()
    n_check = 0
    for hdr, seq in iter_recs(dst):
        n_check += 1
        hs = hashlib.md5(seq.upper().replace("U", "T").encode()).hexdigest()
        if hs in seen_seq:
            dup_seq += 1
        seen_seq.add(hs)
        if hdr in seen_hdr:
            dup_hdr += 1
        seen_hdr.add(hdr)

    lines = []
    lines.append("规则 A: 每属 1 条代表 + 每个(属,种)名对 1 条代表 (并集, 去重)")
    lines.append("源库: %s" % src)
    lines.append("源条数: %d" % n_in)
    lines.append("输出条数: %d" % n_out)
    lines.append("兜底补入条数: %d" % n_fb)
    lines.append("属覆盖: %d / %d" % (len(g_seen) - len(missing_g), len(g_seen)))
    lines.append("(属,种) 对覆盖: %d / %d" % (len(gs_seen) - len(missing_s), len(gs_seen)))
    lines.append("重复**序列**: %d  (源库中一名多序列者能解释的上限: %d)" % (dup_seq, dup_expected_max))
    lines.append("  -> 同一条序列带多个种名时, 两个名字都必须保住, 故它会输出两次 (继承自源库)")
    lines.append("重复**表头**(正常, 表头不含 accession, 同分类路径即同表头): %d" % dup_hdr)
    lines.append("复查读出条数: %d (应与输出条数一致)" % n_check)
    txt = "\n".join(lines) + "\n"
    print(txt)
    with open(rep, "w", encoding="utf-8", newline="\n") as f:
        f.write(txt)

    if missing_g or missing_s or dup_seq > dup_expected_max or n_check != n_out:
        sys.stderr.write("!! 自检未通过: 缺口属 %d, 缺口种对 %d, 重复序列 %d (上限 %d), 条数不符 %s\n"
                         % (len(missing_g), len(missing_s), dup_seq, dup_expected_max,
                            n_check != n_out))
        return 1
    print("自检通过: 属与种名覆盖均为 100%; 重复序列数未超出源库本身可解释的上限。")
    return 0


if __name__ == "__main__":
    sys.exit(main())