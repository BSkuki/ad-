#!/usr/bin/env python3
"""36_build_compressed_ref_B.py — 规则 A 的**扩容版**: 把"每组 1 条代表"推广成"每组前 k 个窗口变体"。

为什么要做规则 B (2026-10-24 留出验证的实测结论):
  规则 A 把库压到 21,087 条 (属 5,796 / 种 16,733 全覆盖), 但**每种只留 1 条**。
  96 号留出验证实测 (973 条真实序列当查询, 同规模随机库对照):
      属级命中      规则A 66.5%  vs 随机 75.6%
      **属+种精确命中 规则A 18.9%  vs 随机 37.9%**
      报了有效种名  规则A 32.2%  vs 随机 58.6%
  -> 规则 A 的种级检索只有随机库的一半。机制很清楚: 单条参考的 k-mer 谱太薄,
     assignTaxonomy 到种一级就退回 NA ("属对、种不给" 占了 67.8%)。
  -> **覆盖一个种需要 1 条; 检索一个种需要冗余。规则 A 把覆盖做到极致, 同时把可检索性做没了。**

规则 B (必须显式写清, 否则结论无意义):
  1. 同规则 A 的属层: 每个属取其窗口出现次数的前 k_g 个变体;
  2. 种层: 每个 (属,种) 名对取其窗口出现次数的前 k_s 个变体;
     **同一 (属,窗口) 只留一条** -> 库内无重复序列;
  3. k 由内存预算反推: 脚本先算出 size(k) 曲线, 取满足 N_TARGET 的最大 k;
  4. **保留规则 A 的全部保证**: 属名与 (属,种) 名对覆盖仍必须 100%, 兜底同规则 A。
  -> k=1 时本脚本退化为规则 A (除"同一(属,窗口)只留一条"这一条更严的去重)。

用法:
  # 只数不写: 打印 k=1..kmax 各自的输出条数 (用于选预算)
  python -X utf8 36_build_compressed_ref_B.py <src.fa.gz> --count [kmax=12]

  # 构建: 取 size(k) <= N_TARGET 的最大 k
  python -X utf8 36_build_compressed_ref_B.py <src.fa.gz> <out.fa.gz> <report.txt> <N_TARGET>

  # 构建: 直接指定 k
  python -X utf8 36_build_compressed_ref_B.py <src.fa.gz> <out.fa.gz> <report.txt> k=3
"""
import sys, gzip, hashlib, re
from collections import defaultdict, Counter

# ---- 锚点/占位串/口径**逐字照抄 35_build_compressed_ref.py** ----
# 不照抄就不是规则 A 的超集: 窗口定义一变, "前 k 个变体" 选的就不是同一批序列,
# 与已建好的 compressA 也没法逐条对照。 PLACE 尤其不能加词 —— 加一个词会改变
# 被视为有效种名的集合, 覆盖数 (16,733) 就对不上了。
F515     = re.compile("GTG[CT]CAGC[AC]GCCGCGGTAA")
F515_CORE = re.compile("CCAGCAGCCGCGGTAA")
F341     = re.compile("CCTACGGG[ACGT]GGC[AT]GCAG")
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
    """L2 口径, 与 35 号逐字一致: 只认"两词双名"字段, 返回种加词; 否则 None。"""
    if len(parts) < 7:
        return None
    toks = parts[6].split()
    if len(toks) != 2:
        return None
    w2 = toks[1].lower().strip(".")
    if w2 in PLACE or not re.fullmatch(r"[a-z][a-z\-]{2,}", w2):
        return None
    return w2


def window(seq):
    """与 35 号同一套锚点: 终点锚三级特异性优先, 长度须在 [150, 700]。"""
    m = F515.search(seq) or F515_CORE.search(seq) or F341.search(seq)
    if not m:
        return None
    f = m.start()
    tail = seq[f:]
    for pat, ext in ((R806_FULL, 0), (R806_WIDE, 8), (R806_CORE, 0)):
        r = pat.search(tail)
        if r:
            end = f + r.end() + ext          # 切片右端点; 长度 = r.end()+ext, 与 35 号 R 版一致
            if LEN_MIN <= end - f <= LEN_MAX:
                return seq[f:end]
    return None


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


def parse(hdr, seq):
    p = levels(hdr)
    genus = p[5].strip() if len(p) >= 6 else ""
    sp = species_of(p) if genus else None
    return genus, sp, window(seq)


def modal(cnt):
    return min(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0] if cnt else None


def topk(cnt, k):
    return [w for w, _ in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[:k]]


def emit(out, hdr, seq):
    out.write(hdr + "\n")
    for i in range(0, len(seq), 70):
        out.write(seq[i:i + 70] + "\n")
    return 1


def pass1(src):
    """第一遍: 统计每个属、每个 (属,种) 名对的窗口分布。"""
    g_cnt, gs_cnt = defaultdict(Counter), defaultdict(Counter)
    g_seen, gs_seen = set(), set()
    g_none, gs_none = Counter(), Counter()
    seq_first_key, seq_keys = {}, {}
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
    dup_expected_max = sum(len(v) - 1 for v in seq_keys.values())
    print("第一遍: %d 条; 属 %d 个; (属,种) 对 %d 个" % (n_in, len(g_seen), len(gs_seen)))
    print("  提不出窗口的属: %d; 提不出窗口的(属,种)对: %d" % (len(g_none), len(gs_none)))
    print("  源库中同一序列带多个不同种名的: %d 条 -> 可解释重复上限 %d"
          % (len(seq_keys), dup_expected_max))
    return n_in, g_cnt, gs_cnt, g_seen, gs_seen, dup_expected_max


def size_curve(g_cnt, gs_cnt, g_seen, gs_seen, kmax):
    """size(k) = 属层条数 + 种层条数 (去重前的上界)。k 是**种层**配额。

    ★ 属层配额按属分两种, 这是实测逼出来的设计:
      - 有 (属,种) 名对的属: 属层只留 1 个窗口。它的唯一职责是"保证这个属在库里" ——
        深度由种层提供, 让属层也跟着扩到 k 个只会把预算花在种层已有的重复窗口上。
        实测种层饱和曲线: k=1 16,626 -> k=14 32,256 (全部不同变体就这么多),
        而属层 k=1->14 要从 5,547 涨到 36,074, 多出来的绝大部分是种层覆盖不到的浪费。
      - **没有**种名的属: 属层是唯一证据, 故扩到 k 个。
    上界偏大: 同一 (属,窗口) 若同时被属层与种层选中只输出一次, 故实际条数略小于此值。
    """
    gs_genera = {g for (g, _s) in gs_seen}
    g_avail = {g: len(g_cnt[g]) for g in g_seen}
    gs_avail = {x: len(gs_cnt[x]) for x in gs_seen}
    out = []
    for k in range(1, kmax + 1):
        tot_g = sum(min(1 if g in gs_genera else k, g_avail[g]) for g in g_seen)
        tot_s = sum(min(k, gs_avail[x]) for x in gs_seen)
        out.append((k, tot_g, tot_s, tot_g + tot_s))
    return out


def main():
    argv = sys.argv[1:]
    if len(argv) < 2:
        print(__doc__)
        return 2
    src = argv[0]
    count_mode = "--count" in argv
    if count_mode:
        kmax = int(argv[argv.index("--count") + 1]) if len(argv) > argv.index("--count") + 1 else 12
        n_in, g_cnt, gs_cnt, g_seen, gs_seen, dup_max = pass1(src)
        print("\n===== size(k) 曲线 (上界, 实际略小) =====")
        print("%5s %10s %12s %12s" % ("k", "属层", "种层", "合计(上界)"))
        for k, tg, ts_, tot in size_curve(g_cnt, gs_cnt, g_seen, gs_seen, kmax):
            print("%5d %10d %12d %12d" % (k, tg, ts_, tot))
        print("\n提示: 内存约 65 kB/参考条 (实测 21,031 条 -> gc 峰值 1,372 MB)。")
        print("      15.2 GB 机器上建议合计不超过 ~60,000 条 (约 3.9 GB)。")
        return 0

    dst, rep = argv[1], argv[2]
    spec = argv[3] if len(argv) > 3 else "3"
    n_in, g_cnt, gs_cnt, g_seen, gs_seen, dup_expected_max = pass1(src)

    # ---- 定 k: 要么显式 k=N, 要么按预算 N_TARGET 取 size(k) <= N_TARGET 的最大 k ----
    if spec.startswith("k="):
        K = int(spec.split("=")[1])
        why = "显式指定 k=%d" % K
    else:
        N_TARGET = int(spec)
        K, best = 1, None
        for k, tg, ts_, tot in size_curve(g_cnt, gs_cnt, g_seen, gs_seen, 64):
            if tot <= N_TARGET:
                K, best = k, tot
        why = "预算 %d 条 -> 取满足 size(k)<=预算 的最大 k=%d (上界 %d 条)" % (N_TARGET, K, best)
    print("\n" + why)

    gs_genera = {g for (g, _s) in gs_seen}
    g_quota = {g: (1 if g in gs_genera else K) for g in g_seen}
    g_top = {g: topk(g_cnt[g], g_quota[g]) for g in g_seen}
    gs_top = {x: topk(gs_cnt[x], K) for x in gs_seen}
    g_want = {g: set(v) for g, v in g_top.items()}
    gs_want = {x: set(v) for x, v in gs_top.items()}

    # ---- 第二遍: 槽位填充 (与 35 号同一套逻辑, 只是每组可填 k 个窗口) ----
    g_have = defaultdict(set)      # 属 -> 已填窗口集 (属层配额)
    gs_have = defaultdict(set)     # (属,种) -> 已填窗口集
    gwin_have = set()              # (属,窗口) -> 已输出, **保证库内同一属内无重复窗口**
    g_fb, gs_fb = {}, {}
    n_out = 0
    with gzip.open(dst, "wt") as out:
        for hdr, seq in iter_recs(src):
            genus, sp, win = parse(hdr, seq)
            if not genus:
                continue
            if win is None:
                if genus not in g_have:
                    prev = g_fb.get(genus)
                    if prev is None or len(seq) > prev[0]:
                        g_fb[genus] = (len(seq), hdr, seq)
                if sp is not None and not gs_have[(genus, sp)]:
                    k = (genus, sp)
                    prev = gs_fb.get(k)
                    if prev is None or len(seq) > prev[0]:
                        gs_fb[k] = (len(seq), hdr, seq)
                continue
            hit_g = (win in g_want.get(genus, ()) and len(g_have[genus]) < g_quota[genus]
                     and (genus, win) not in gwin_have)
            gs = (genus, sp) if sp is not None else None
            # ★ gs_have[gs] 装的是**窗口字符串**, 所以判据必须是 `win not in ...`。
            #   首跑这里误写成 `(gs, win) not in gs_have[gs]` (照搬 35 号 —— 那边 gs_have 装的是
            #   (属,种) 元组, 判据才是元组), 于是判据恒真: 同一条记录被重复写满 K 次,
            #   95,448 条里有 21,128 条重复序列。自检 (重复序列 > 源库可解释上限) 逮住了它。
            hit_s = (gs is not None and win in gs_want.get(gs, ()) and len(gs_have[gs]) < K
                     and win not in gs_have[gs])
            if hit_g or hit_s:
                n_out += emit(out, hdr, seq)
                gwin_have.add((genus, win))
                if hit_g:
                    g_have[genus].add(win)
                if hit_s:
                    gs_have[gs].add(win)
                continue
            if len(g_have[genus]) < g_quota[genus]:
                prev = g_fb.get(genus)
                if prev is None or len(seq) > prev[0]:
                    g_fb[genus] = (len(seq), hdr, seq)
            if gs is not None and len(gs_have[gs]) < K:
                prev = gs_fb.get(gs)
                if prev is None or len(seq) > prev[0]:
                    gs_fb[gs] = (len(seq), hdr, seq)
        # 兜底: 同 35 号, 保证覆盖 100%
        n_fb = 0
        for g in sorted(g_seen):
            if not g_have[g] and g in g_fb:
                _l, hdr, seq = g_fb[g]
                n_out += emit(out, hdr, seq); g_have[g].add(""); n_fb += 1
        for x in sorted(gs_seen):
            if not gs_have[x] and x in gs_fb:
                _l, hdr, seq = gs_fb[x]
                n_out += emit(out, hdr, seq); gs_have[x].add(""); n_fb += 1

    # ---- 自检: 与 35 号同一套判据 (按**序列**判重, 不按表头) ----
    missing_g = {g for g in g_seen if not g_have[g]}
    missing_s = {x for x in gs_seen if not gs_have[x]}
    dup_seq = dup_hdr = n_check = 0
    seen_seq, seen_hdr = set(), set()
    for hdr, seq in iter_recs(dst):
        n_check += 1
        hs = hashlib.md5(seq.upper().replace("U", "T").encode()).hexdigest()
        if hs in seen_seq:
            dup_seq += 1
        seen_seq.add(hs)
        if hdr in seen_hdr:
            dup_hdr += 1
        seen_hdr.add(hdr)

    lines = [
        "规则 B: 每属取前 k 个窗口变体 + 每个(属,种)名对取前 k 个窗口变体 (并集去重, 同一属内窗口唯一)",
        "  k = %d   (%s)" % (K, why),
        "  规则 A 是 k=1 的特例; 扩容的目的是补**种级检索**所需的种内冗余",
        "源库: %s" % src,
        "源条数: %d" % n_in,
        "输出条数: %d" % n_out,
        "兜底补入条数: %d" % n_fb,
        "属覆盖: %d / %d" % (len(g_seen) - len(missing_g), len(g_seen)),
        "(属,种) 对覆盖: %d / %d" % (len(gs_seen) - len(missing_s), len(gs_seen)),
        "重复**序列**: %d  (源库中一名多序列者能解释的上限: %d)" % (dup_seq, dup_expected_max),
        "  -> 同一条序列带多个种名时, 两个名字都必须保住, 故它会输出两次 (继承自源库)",
        "重复**表头**(正常, 表头不含 accession, 同分类路径即同表头): %d" % dup_hdr,
        "复查读出条数: %d (应与输出条数一致)" % n_check,
    ]
    txt = "\n".join(lines) + "\n"
    print(txt)
    with open(rep, "w", encoding="utf-8", newline="\n") as f:
        f.write(txt)

    if missing_g or missing_s or dup_seq > dup_expected_max or n_check != n_out:
        sys.stderr.write("!! 自检未通过: 缺口属 %d, 缺口种对 %d, 重复序列 %d (上限 %d), 条数不符 %s\n"
                         % (len(missing_g), len(missing_s), dup_seq, dup_expected_max, n_check != n_out))
        return 1
    print("自检通过: 属与种名覆盖均为 100%; 重复序列数未超出源库本身可解释的上限。")
    return 0


if __name__ == "__main__":
    sys.exit(main())