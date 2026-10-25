# -*- coding: utf-8 -*-
"""摸清模板的字体/字号/缩进，供生成器照抄。

为什么要摸：python-docx 新写的 run **不会**自动继承模板正文的东亚字体。
`run.font.name` 只写 w:ascii/w:hAnsi，中文要另外写 w:eastAsia，否则 Word 里
中文会退化成默认宋体/等线，和模板其它段落不一致（评审一眼能看出拼接痕迹）。

用法: python -I inspect_fmt.py <docx>
"""
import sys
from docx import Document
from docx.oxml.ns import qn

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass


def rpr_of(p):
    """取段落首个 run 的字体信息（保留原始 XML 片段，便于照抄）。"""
    info = {}
    pf = p.paragraph_format
    info["align"] = str(pf.alignment) if pf.alignment is not None else None
    info["first_line_indent"] = pf.first_line_indent
    info["line_spacing"] = pf.line_spacing
    info["space_before"] = pf.space_before
    info["space_after"] = pf.space_after
    info["style"] = p.style.name if p.style is not None else None
    runs = p.runs
    if runs:
        r = runs[0]
        info["font_name"] = r.font.name
        info["font_size"] = r.font.size
        info["bold"] = r.font.bold
        rpr = r._element.find(qn("w:rPr"))
        if rpr is not None:
            rf = rpr.find(qn("w:rFonts"))
            if rf is not None:
                info["rFonts"] = {k.split("}")[-1]: v for k, v in rf.attrib.items()}
            info["rPr_xml"] = rpr.xml[:400]
    return info


def main():
    src = sys.argv[1]
    d = Document(src)

    print("=== 默认样式 Normal ===")
    st = d.styles["Normal"]
    print("  font:", st.font.name, st.font.size)
    rpr = st.element.find(qn("w:rPr"))
    print("  style rPr:", (rpr.xml[:300] if rpr is not None else None))
    ppr = st.element.find(qn("w:pPr"))
    print("  style pPr:", (ppr.xml[:400] if ppr is not None else None))

    print("\n=== 封面段落 ===")
    for i, p in enumerate(d.paragraphs[:30]):
        if p.text.strip():
            print(f"  [{i}] {p.text[:45]!r}")
            print("      ", rpr_of(p))

    print("\n=== 各表格首个非空单元格段落 ===")
    for ti, t in enumerate(d.tables):
        for ri, row in enumerate(t.rows[:4]):
            for ci, c in enumerate(row.cells[:4]):
                if c.text.strip():
                    for p in c.paragraphs:
                        if p.text.strip():
                            print(f"  tbl{ti} r{ri}c{ci}: {p.text[:40]!r}")
                            print("      ", rpr_of(p))
                            break
                    break
            else:
                continue
            break

    print("\n=== sectPr / 页面 ===")
    s = d.sections[0]
    print("  page:", s.page_width, s.page_height, "margins L/R/T/B:",
          s.left_margin, s.right_margin, s.top_margin, s.bottom_margin)


if __name__ == "__main__":
    main()