#!/usr/bin/env python3
"""38_diag_species_membership.py — 查清"真种在库内"这一判定为什么低得说不通。

现象: 规则 A 的种名命名空间有 15,069 个 (属,种) 对 (占全库 16,776 的 89.8%),
但 96 号报出 174 条带 L2 真种名的查询里, 只有 47 条被判"真种在库内" (27%)。
89.8% 的覆盖率不可能只命中 27% —— 数学上说不通, 所以判定链路里必有错。

本脚本把链路逐段拆开:
  全库的 (属,种) 对集合  vs  规则A 库的对集合  vs  查询表里的真值对
从而定位到底是"规则 A 真的没保留", 还是"两侧的取名口径不一致"。

用法: python -I -X utf8 38_diag_species_membership.py <full.fa.gz> <compressA.fa.gz> <truth.tsv> [n_show=15]
"""
import sys, gzip, re
from collections import Counter

PLACE = {"uncultured", "unidentified", "bacterium", "sp", "spp", "metagenome",
         "environmental", "unknown", "cf", "aff", "symbiont", "organism", "endosymbiont"}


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


def levels(hdr):
    p = hdr[1:].strip().split(";")
    while p and p[-1] == "":
        p.pop()
    return p


def genus_of(p):
    return p[5].strip() if len(p) >= 6 else ""


def epithet_of(field):
    t = str(field).split()
    if len(t) != 2:
        return None
    w = t[1].lower().rstrip(".").strip("[]")
    if w in PLACE or not re.fullmatch(r"[a-z][a-z\-]{2,}", w):
        return None
    return w


def species_of(p):
    if len(p) < 7:
        return None
    return epithet_of(p[6])


def canon(g, sp):
    return re.sub(r"[^a-z0-9]", "", ("%s %s" % (g, sp)).lower())


def pairs(path, do_win=False):
    gs = set()
    gset = set()
    n = 0
    for hdr, _seq in iter_recs(path):
        n += 1
        p = levels(hdr)
        g = genus_of(p)
        if not g:
            continue
        gset.add(canon(g, ""))
        sp = species_of(p)
        if sp:
            gs.add(canon(g, sp))
    return n, gset, gs


def main():
    full, comp, tsv = sys.argv[1], sys.argv[2], sys.argv[3]
    n_show = int(sys.argv[4]) if len(sys.argv) > 4 else 15

    nf, gf, sf = pairs(full)
    nc, gc, sc = pairs(comp)
    print("全库: %d 条; 属 %d; (属,种) 对 %d" % (nf, len(gf), len(sf)))
    print("规则A库: %d 条; 属 %d; (属,种) 对 %d" % (nc, len(gc), len(sc)))
    print("规则A 保留了全库 (属,种) 对的 %.1f%%" % (100.0 * len(sf & sc) / len(sf)))
    print()

    rows = [l.rstrip("\n").split("\t") for l in open(tsv, encoding="utf-8") if l.strip()]
    hdr = rows[0]
    i_g, i_s = hdr.index("truth_genus"), hdr.index("truth_species")
    truth = [(r[i_g], r[i_s]) for r in rows[1:] if r[i_s].strip()]
    print("查询表里带真种名的: %d 条" % len(truth))

    in_full = in_comp = 0
    miss_full, miss_comp = [], []
    for g, s in truth:
        c = canon(g, s)
        if c in sf:
            in_full += 1
        else:
            miss_full.append((g, s))
        if c in sc:
            in_comp += 1
        else:
            miss_comp.append((g, s))
    print("  真值对**在全库**里的: %d (%.1f%%)" % (in_full, 100.0 * in_full / len(truth)))
    print("  真值对**在规则A库**里的: %d (%.1f%%)" % (in_comp, 100.0 * in_comp / len(truth)))
    print()
    print("★ 判读: 若'在全库'的比例远高于'在规则A库', 说明规则 A 真的没保住 (选择/剔除所致);")
    print("        若**两者都低**, 说明是两侧取名口径不一致 (真值侧取出的对, 库里根本不这么叫)。")
    print()
    if miss_full:
        print("=== 真值对在**全库**里也找不到的 (前 %d) —— 这类就是口径问题 ===" % n_show)
        for g, s in miss_full[:n_show]:
            print("    属=%-30s 种=%-22s canon=%s" % (g, s, canon(g, s)))
    print()
    if miss_comp:
        c = Counter(g for g, s in miss_comp)
        print("=== 真值对在规则A库缺失最多的属 (前 %d) ===" % n_show)
        for g, k in c.most_common(n_show):
            print("    %-40s 缺 %d 条" % (g, k))
    return 0


if __name__ == "__main__":
    sys.exit(main())