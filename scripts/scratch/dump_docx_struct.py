# -*- coding: utf-8 -*-
"""结构化转储申报书模板：只走 body 顶层子元素，标出表格的嵌套层级。

为什么要单独写这个：dump_docx2.py 用 body.iterchildren() 只遍历顶层，但
docx 里 `w:tbl` 也可能出现在文本框 (`w:txbxContent`) 里；而 python-docx 的
Document.tables 会把**所有**表格都收进来。先用一个脚本把"顶层/非顶层"分清楚，
才知道哪些 18x16 的空白表其实和前面那张是同一张还是重复页。

用法: python dump_docx_struct.py <docx> [out.txt]
"""
import sys
from docx import Document
from docx.oxml.ns import qn


def walk(el, depth, out, path):
    for ch in el.iterchildren():
        tag = ch.tag.split("}")[-1]
        if tag == "p":
            txt = "".join(t.text or "" for t in ch.iter(qn("w:t")))
            style = ch.find(qn("w:pPr") + "/" + qn("w:pStyle"))
            sname = style.get(qn("w:val")) if style is not None else ""
            if txt.strip():
                out.append(f"{'  '*depth}<p:{sname}> {txt[:90]}")
        elif tag == "tbl":
            rows = ch.findall(qn("w:tr"))
            ncol = 0
            if rows:
                ncol = len(rows[0].findall(qn("w:tc")))
            out.append(f"{'  '*depth}<tbl {len(rows)}x{ncol} depth={depth}>")
            # 递归看表格里有没有嵌套上下文/段落
            for r_i, r in enumerate(rows[:2]):
                for c_i, c in enumerate(r.findall(qn("w:tc"))[:3]):
                    inner = "".join(t.text or "" for t in c.iter(qn("w:t")))
                    n_tbl = len(c.findall(".//" + qn("w:tbl")))
                    out.append(f"{'  '*depth}  [r{r_i}c{c_i} subtbl={n_tbl}] {inner[:70]}")
            walk(ch, depth + 1, out, path)
        elif tag in ("sdt", "txbxContent"):
            out.append(f"{'  '*depth}<{tag}>")
            walk(ch, depth + 1, out, path)


def main():
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else "struct_dump.txt"
    d = Document(src)
    out = []
    walk(d.element.body, 0, out, src)

    # 再单独统计: python-docx 视角能看到的表格序号 -> 位置
    out.append("")
    out.append("=== python-docx Document.tables 顺序 ===")
    for i, t in enumerate(d.tables):
        out.append(f"table[{i}] {len(t.rows)}x{len(t.columns)}")

    with open(dst, "w", encoding="utf-8") as f:
        f.write("\n".join(out))
    print(f"wrote {dst} ({len(out)} lines)")


if __name__ == "__main__":
    main()