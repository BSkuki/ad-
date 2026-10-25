"""
20_silva_reformat.py — 把 SILVA tax_silva fasta 转成 DADA2 assignTaxonomy 训练集格式。

SILVA 138.1 头部:  >AY846379.1.1791 Eukaryota;Archaeplastida;...;Genus;Species
DADA2 训练集要求:  >Domain;Phylum;Class;Order;Family;Genus;Species
                   固定 7 级, 不足补空, 多余截断。

默认只保留 Bacteria + Archaea (丢弃 Eukaryota, 可省一半体积并避免叶绿体/线粒体污染参考)。

输出: data/public/ref/silva_138.1_dada2_train.fa.gz

用法:
  python -I scripts/python/20_silva_reformat.py
  python -I scripts/python/20_silva_reformat.py --keep-euk --max-seqs 20000
"""
import argparse
import gzip
import os
import sys

ROOT = r"D:\AD_brain_gut_project"
REF = os.path.join(ROOT, "data", "public", "ref")
N_LEVELS = 7
LEVEL_NAMES = ["Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species"]


def split_header(hdr):
    """>ACC.coords  Tax;Tax;...  ->  (accession, [levels])"""
    body = hdr[1:].strip()
    parts = body.split(None, 1)          # 第一段是 accession, 其余是分类路径
    acc = parts[0]
    tax = parts[1].rstrip(";").strip() if len(parts) > 1 else ""
    levels = [t.strip() for t in tax.split(";")] if tax else []
    return acc, levels


def normalize(levels):
    """补齐/截断到固定级数; 用上一级名补全末级 (DADA2 需要 species 有值)。"""
    lv = [x for x in levels[:N_LEVELS]]
    while len(lv) < N_LEVELS:
        lv.append("")
    return lv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp",
                    default=os.path.join(REF, "SILVA_138.1_SSURef_NR99_tax_silva.fasta.gz"))
    ap.add_argument("--out", dest="out",
                    default=os.path.join(REF, "silva_138.1_dada2_train.fa.gz"))
    ap.add_argument("--keep-euk", action="store_true",
                    help="保留 Eukaryota (默认丢弃)")
    ap.add_argument("--max-seqs", type=int, default=0)
    args = ap.parse_args()

    if not os.path.exists(args.inp):
        print(f"[error] 找不到输入: {args.inp}", file=sys.stderr)
        return 1

    os.makedirs(REF, exist_ok=True)
    n_in = n_kept = n_drop = 0
    seq_buf = []
    hdr_levels = None
    written = 0

    with gzip.open(args.inp, "rt", encoding="utf-8", errors="replace") as fi, \
         gzip.open(args.out, "wt", encoding="utf-8", newline="\n") as fo:
        for line in fi:
            if line.startswith(">"):
                # 落盘上一条
                if hdr_levels is not None and seq_buf:
                    seq = "".join(seq_buf).replace(" ", "").replace("\t", "").upper()
                    if len(seq) >= 50 and set(seq) <= set("ACGTUN.-") :
                        fo.write(">" + ";".join(hdr_levels) + "\n")
                        fo.write(seq.replace("U", "T") + "\n")
                        written += 1
                seq_buf = []
                n_in += 1
                acc, levels = split_header(line)
                dom = levels[0] if levels else ""
                if not args.keep_euk and not dom.startswith(("Bacteria", "Archaea")):
                    hdr_levels = None
                    n_drop += 1
                else:
                    hdr_levels = normalize(levels)
                    n_kept += 1
                if args.max_seqs and written >= args.max_seqs:
                    print(f"[stop] 达到 --max-seqs={args.max_seqs}")
                    break
            else:
                seq_buf.append(line.strip())
        else:
            if hdr_levels is not None and seq_buf:
                seq = "".join(seq_buf).replace(" ", "").upper()
                if len(seq) >= 50 and set(seq) <= set("ACGTUN.-"):
                    fo.write(">" + ";".join(hdr_levels) + "\n")
                    fo.write(seq.replace("U", "T") + "\n")
                    written += 1

    print(f"读入 {n_in} 条 | 保留(Bac/Arc) {n_kept} | 丢弃(Euk) {n_drop} | 写出 {written}")
    print(f"-> {args.out}  ({os.path.getsize(args.out)/1e6:.1f} MB)")
    return 0


if __name__ == "__main__":
    sys.exit(main())