import sys, docx
from docx.table import Table
from docx.text.paragraph import Paragraph
from docx.oxml.ns import qn

p = sys.argv[1]
d = docx.Document(p)
body = d.element.body
i = 0
print("=== 段落与表格（按文档顺序） ===")
for child in body.iterchildren():
    if child.tag == qn('w:p'):
        para = Paragraph(child, d)
        txt = para.text.strip()
        st = para.style.name if para.style is not None else "?"
        # 是否有下划线/空行等
        if txt:
            print(f"[P{i:03d}][{st}] {txt}")
        else:
            print(f"[P{i:03d}][{st}] <空>")
        i += 1
    elif child.tag == qn('w:tbl'):
        t = Table(child, d)
        print(f"[TABLE] {len(t.rows)} 行 x {len(t.columns)} 列")
        for r_idx, row in enumerate(t.rows):
            cells = []
            for c in row.cells:
                cells.append(c.text.strip().replace("\n", "⏎"))
            print(f"   R{r_idx}: " + " | ".join(cells))
        i += 1
