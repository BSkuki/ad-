# -*- coding: utf-8 -*-
"""把生成的申报书导成可读纯文本（按 body 顺序），便于核对内容与留档 diff。

为什么要单独写：Word 里看效果要开 Office，而且改一次就要重看一遍。纯文本可以
直接 diff 两个版本，也能确认"写到哪一个格子"没有串位。

用法: python -I export_docx_text.py <docx> <out.txt> [--media]
"""
import sys
import zipfile

from docx import Document
from docx.oxml.ns import qn

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


def cell_text(cell, indent="    "):
    """单元格内容：先出现的段落排前面，图片用占位标出来。"""
    lines = []
    for p in cell.paragraphs:
        if p._element.findall(".//" + qn("w:drawing")):
            lines.append(indent + "[[图片]]")
        t = p.text.strip()
        if t:
            lines.append(indent + t)
    return lines


def main():
    src = sys.argv[1]
    dst = sys.argv[2]
    out = []
    d = Document(src)

    ti = 0
    for ch in d.element.body.iterchildren():
        tag = ch.tag.split("}")[-1]
        if tag == "p":
            t = "".join(x.text or "" for x in ch.iter(qn("w:t"))).strip()
            if t:
                out.append(t)
            if ch.findall(".//" + qn("w:drawing")):
                out.append("[[图片]]")
        elif tag == "tbl":
            out.append(f"\n----- TABLE {ti} ({len(ch.findall(qn('w:tr')))} 行) -----")
            for ri, row in enumerate(d.tables[ti].rows):
                seen, cells = set(), []
                for c in row.cells:
                    if id(c._tc) not in seen:
                        seen.add(id(c._tc))
                        cells.append(c)
                out.append(f"  [r{ri}]")
                for ci, c in enumerate(cells):
                    for l in cell_text(c, indent="      "):
                        out.append(f"    c{ci} {l.strip()}")
            out.append(f"----- END TABLE {ti} -----\n")
            ti += 1
        elif tag == "sectPr":
            out.append("[[分节符/页面设置]]")

    txt = "\n".join(out)
    with open(dst, "w", encoding="utf-8") as f:
        f.write(txt)
    print(f"wrote {dst}  ({len(txt)} chars, {txt.count(chr(10))+1} lines)")


if __name__ == "__main__":
    main()