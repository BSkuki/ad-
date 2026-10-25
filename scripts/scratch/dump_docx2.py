import sys, docx
from docx.table import Table
from docx.text.paragraph import Paragraph
from docx.oxml.ns import qn

d = docx.Document(sys.argv[1])
print("=== 段落 ===")
for i, p in enumerate(d.paragraphs):
    t = p.text.strip()
    st = p.style.name if p.style is not None else "?"
    if t:
        print(f"[P{i:03d}][{st}] {t}")

print("\n=== 表格（合并单元格已去重） ===")
for ti, t in enumerate(d.tables):
    print(f"\n### TABLE {ti}: {len(t.rows)} 行 x {len(t.columns)} 列")
    for ri, row in enumerate(t.rows):
        seen, cells = set(), []
        for c in row.cells:
            if id(c._tc) in seen:
                continue
            seen.add(id(c._tc))
            txt = c.text.strip().replace("\n", " / ")
            cells.append(txt if txt else "·")
        print(f"  R{ri:02d}: " + " | ".join(cells))
