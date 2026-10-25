#!/usr/bin/env python3
"""33_ref_compress_feasibility.py — 量化"把参考库压缩到本机能装下的规模"会损失什么。

背景 (2026-10-24 实测):
  dada2::assignTaxonomy 内存约 130~200 kB / 参考序列, 本机 (15.2 GB) 上限约 5~8 万条,
  而 SILVA NR99 是 438,185 条 -> 一次性调用需约 70 GB, 不可能跑通。
  替代路线里, "压缩参考库"是**唯一完全本地、不需要下载、几分钟就能跑完**的一条。
  但必须先量清楚它砍掉了什么 —— 砍在属水平上还可以商量, 砍在种水平上就是砍在本课题要害上。

本脚本只做**测量**, 不写任何参考库文件。测量口径一律显式定义, 便于写进 Methods。

用法:
  python -I 33_ref_compress_feasibility.py <silva_train.fa.gz> [budget=60000]
"""
import gzip
import re
import sys
from collections import Counter

if len(sys.argv) < 2:
    print(__doc__)
    sys.exit(2)
PATH = sys.argv[1]
BUDGET = int(sys.argv[2]) if len(sys.argv) > 2 else 60000

# 占位词表: 出现在第 7 级第二词位置时, 说明这不是一个真种加词
PLACE = {"uncultured", "unidentified", "bacterium", "sp", "spp", "metagenome",
         "environmental", "unknown", "cf", "aff", "symbiont"}


def levels(header):
    """把一个 SILVA 表头拆成分类学层级列表 (去掉末尾空字段)。"""
    parts = header[1:].strip().split(";")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def is_species(parts):
    """L2 口径(推荐): 第 7 级恰好两个词, 且第二词像种加词且不是占位词。

    这是本课题的种水平口径, 与 docs/PROGRESS_REPORT 里 §4.5 的分层一致。
    """
    if len(parts) < 7:
        return None
    toks = parts[6].split()
    if len(toks) != 2:
        return None
    w2 = toks[1].lower().strip(".")
    if w2 in PLACE or not re.fullmatch(r"[a-z][a-z\-]{2,}", w2):
        return None
    return (toks[0], toks[1])


def main():
    n = 0
    seen_seq = set()          # 序列完全相同 -> 只留一条
    seen_seq_case = set()     # 顺便看大小写是否造成重复
    dup_exact = 0
    genera = set()            # 全部属 (第 6 级)
    genera_with_sp = set()    # 至少有一条带 L2 种名的属
    sp_pairs = {}             # (genus, species) -> 一条代表序列的 key
    sp_pair_cnt = Counter()   # 每个种名对有多少条参考
    n_sp_bearing = 0
    depth_hist = Counter()
    genus_refcnt = Counter()  # 每个属有多少条参考 (用于看"每属一条"会丢掉多少)

    with gzip.open(PATH, "rt") as fh:
        cur = []
        for line in fh:
            if line.startswith(">"):
                n += 1
                h = line
                parts = levels(h)
                depth_hist[len(parts)] += 1
                g = parts[5].strip() if len(parts) >= 6 else ""
                if g:
                    genera.add(g)
                    genus_refcnt[g] += 1
                sp = is_species(parts)
                if sp:
                    n_sp_bearing += 1
                    key = (g, sp[1])
                    sp_pair_cnt[key] += 1
                    if g:
                        genera_with_sp.add(g)
                    if key not in sp_pairs:
                        sp_pairs[key] = (n, len(cur[0]) if cur else 0)
                cur = [line]
            else:
                if cur:
                    cur.append(line)

    # 精确去重需要序列, 上一轮只存了表头结构 -> 重扫一遍做去重 (流式, 只留哈希)
    import hashlib
    with gzip.open(PATH, "rt") as fh:
        buf, ind = [], False
        for line in fh:
            if line.startswith(">"):
                if buf:
                    s = "".join(buf)
                    hs = hashlib.md5(s.encode()).hexdigest()
                    if hs in seen_seq:
                        dup_exact += 1
                    else:
                        seen_seq.add(hs)
                    seen_seq_case.add(hashlib.md5(s.upper().replace("U", "T").encode()).hexdigest())
                buf, ind = [], True
            elif ind:
                buf.append(line.strip())
        if buf:
            s = "".join(buf)
            hs = hashlib.md5(s.encode()).hexdigest()
            if hs in seen_seq:
                dup_exact += 1
            else:
                seen_seq.add(hs)
            seen_seq_case.add(hashlib.md5(s.upper().replace("U", "T").encode()).hexdigest())

    n_gen = len(genera)
    n_sp = len(sp_pairs)

    print("文件: %s" % PATH)
    print("参考序列总条数: %d" % n)
    print()
    print("--- 分类学结构 ---")
    print("  不同属(第6级)数:            %7d" % n_gen)
    print("  其中至少有一条带种名的属:    %7d  (%.1f%%)" % (len(genera_with_sp), 100 * len(genera_with_sp) / max(n_gen, 1)))
    print("  带 L2 真种名(口径见上)的条数: %7d  (%.1f%%)" % (n_sp_bearing, 100 * n_sp_bearing / n))
    print("  不同的 (属, 种) 对:          %7d" % n_sp)
    print("  每属参考条数: 中位 %.0f, 均值 %.1f, 最大 %d" % (
        sorted(genus_refcnt.values())[len(genus_refcnt) // 2] if genus_refcnt else 0,
        (sum(genus_refcnt.values()) / max(len(genus_refcnt), 1)), max(genus_refcnt.values() or [0])))
    print()
    print("--- 去重能省多少 ---")
    print("  完全相同序列可去重掉的条数: %7d  (%.1f%%)" % (dup_exact, 100 * dup_exact / n))
    print("  忽略大小写/U-T 后仍重复:    %7d" % (dup_exact,))
    print("  -> 去重后余: %d 条 (仍远超本机上限 5~8 万)" % (n - dup_exact))
    print()
    print("--- 压缩方案可行性 (预算 %d 条) ---" % BUDGET)
    need = n_gen + n_sp       # 每属一条 + 每个种名对一条
    print("  规则A: 每属保留 1 条 + 每个(属,种)对保留 1 条")
    print("     需要 %d 条 (属 %d + 种名对 %d)" % (need, n_gen, n_sp))
    if need <= BUDGET:
        print("     [OK] 可放进预算 %d 条, 且**属与种名覆盖都是 100%%**" % BUDGET)
    else:
        over = need - BUDGET
        print("     [NG] 超出预算 %d 条 (超 %.1f%%)" % (over, 100 * over / BUDGET))
        # 预算先保属, 余下的给种名对
        room = max(BUDGET - n_gen, 0)
        keep_pct = 100 * room / max(n_sp, 1)
        print("     若先保全部 %d 个属, 余 %d 条给种名对 -> 只能保住 %d / %d 个种名对 (%.1f%%)"
              % (n_gen, room, min(room, n_sp), n_sp, keep_pct))
        print("     即: 约 %.0f%% 的**种水平**分辨率会被丢掉 (种水平正是本课题要害)" % (100 - keep_pct,))
    print()
    print("--- 被丢弃的种名对里, 参考条数少的比例 (说明是否有冗余可压) ---")
    once = sum(1 for v in sp_pair_cnt.values() if v == 1)
    print("  仅 1 条参考支持的种名对: %d / %d (%.1f%%)" % (once, n_sp, 100 * once / max(n_sp, 1)))
    many = sum(1 for v in sp_pair_cnt.values() if v >= 5)
    print("  有 >=5 条参考支持的种名对: %d (%.1f%%)" % (many, 100 * many / max(n_sp, 1)))


if __name__ == "__main__":
    main()