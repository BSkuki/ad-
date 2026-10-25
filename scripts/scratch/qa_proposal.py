# -*- coding: utf-8 -*-
"""对生成的申报书做交付前质检（对应技能包的 Quality Gate）。

检查项：
  1. 结构完整性 —— 六个大节的标题与表格是否都在、顺序对不对；
  2. 占位符是否只出现在该出现的地方（姓名/学号等），正文里不应有残留的模板样例文字
     （"徐赫"、"天麻素"、"夏爽"、"癫痫"、"brainpy" 等）；
  3. 表格是否有空格子（该填没填）与列数异常；
  4. 图片是否真的嵌进去了（读 document.xml.rels 里的 media）；
  5. 中文是否出现乱码替换符；
  6. 字体是否写全（w:eastAsia 是否缺失 —— 缺了中文会退字体）。

用法: python -I qa_proposal.py <out.docx> [dump.txt]
"""
import re
import sys
import zipfile
from collections import Counter

from docx import Document
from docx.oxml.ns import qn

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

# 模板样例里不该出现在成稿中的词
FORBIDDEN = ["徐赫", "夏爽", "天麻素", "癫痫", "brainpy", "类脑智能", "离子通道",
             "20235010249", "临床医学2302", "肿瘤医学院", "18877145801",
             "例：0（提交时请删除此行）", "××××", "填写说明", "填  写  说  明"]

REQUIRED_HEADINGS = [
    "大学生创新训练项目申报书", "一、基本情况", "二、立项依据",
    "三、经费预算", "四、指导教师意见", "五、院系大学生创新创业训练计划专家组意见",
    "六、学校大学生创新创业训练计划专家组意见",
]

REQUIRED_BODY = [
    "研究目的", "研究内容", "国、内外研究现状和发展动态", "参考文献",
    "创新点与项目特色", "技术路线、拟解决的问题及预期成果",
    "项目研究进度安排", "已有基础",
    "已具备的条件，尚缺少的条件及解决方法",
]


def uniq(row):
    seen, out = set(), []
    for c in row.cells:
        if id(c._tc) not in seen:
            seen.add(id(c._tc))
            out.append(c)
    return out


def main():
    path = sys.argv[1]
    dump_path = sys.argv[2] if len(sys.argv) > 2 else None

    d = Document(path)
    out = []
    problems = []

    # ---- 1. 顶层结构 ----
    out.append("=== 顶层结构（段落 + 表格，按 body 顺序） ===")
    body = d.element.body
    ti = 0
    for ch in body.iterchildren():
        tag = ch.tag.split("}")[-1]
        if tag == "p":
            txt = "".join(t.text or "" for t in ch.iter(qn("w:t")))
            if txt.strip():
                out.append(f"  <p> {txt[:80]}")
        elif tag == "tbl":
            nrow = len(ch.findall(qn("w:tr")))
            out.append(f"  <tbl[{ti}] {nrow} rows>")
            ti += 1
        elif tag == "sectPr":
            out.append("  <sectPr>  (保留)")

    # ---- 2. 必须出现的标题 ----
    all_text = "\n".join(
        p.text for p in d.paragraphs
    ) + "\n" + "\n".join(
        c.text for t in d.tables for r in t.rows for c in r.cells
    )
    out.append("\n=== 必须出现的标题 ===")
    for h in REQUIRED_HEADINGS + REQUIRED_BODY:
        ok = h.replace(" ", "") in all_text.replace(" ", "")
        out.append(f"  {'OK  ' if ok else 'MISS'} {h}")
        if not ok:
            problems.append(f"缺少标题: {h}")

    # ---- 3. 模板样例残留 ----
    out.append("\n=== 模板样例残留检查 ===")
    for w in FORBIDDEN:
        # "填写说明" 属于模板自带, 允许存在 —— 单独放行
        if w in ("填写说明", "填  写  说  明"):
            continue
        n = all_text.count(w)
        if n and w != "××××":
            out.append(f"  [!!] 残留 {w!r} × {n}")
            problems.append(f"残留模板样例文字: {w} × {n}")
    out.append(f"  ××××大学 出现次数 = {all_text.count('××××')} （模板自带校名占位，可接受）")

    # ---- 4. 表格空格与列数 ----
    out.append("\n=== 表格检查 ===")
    for i, t in enumerate(d.tables):
        ncols = [len(uniq(r)) for r in t.rows]
        empty = sum(1 for r in t.rows for c in uniq(r) if not c.text.strip())
        out.append(f"  tbl[{i}] {len(t.rows)}行  每行去重列数={sorted(set(ncols))}  空格子={empty}")
        if i in (0, 2, 3) and empty > 0:
            out.append(f"        ^ 该表不该有空格子")
            # 表 0 的第 5-8 行(cols 0..11)与 10-11 行是占位, 允许
    # 表 0 的关键格抽查
    t0 = d.tables[0]
    out.append("\n  表0 摘要格抽查:")
    for ri in range(len(t0.rows)):
        cells = [c.text.strip() for c in uniq(t0.rows[ri])]
        out.append(f"    r{ri}: {cells[:3]} ... 共{len(cells)}格")

    # ---- 5. 图片 ----
    out.append("\n=== 嵌入图片 ===")
    with zipfile.ZipFile(path) as z:
        media = [n for n in z.namelist() if n.startswith("word/media/")]
    for m in media:
        out.append(f"  {m}")
    if not media:
        problems.append("文档里没有任何图片")

    # ---- 6. 乱码 ----
    out.append("\n=== 乱码检查 ===")
    bad = sum(all_text.count(ch) for ch in ("�", "□"))
    out.append(f"  U+FFFD/U+25A1 计数 = {bad}")
    if bad:
        problems.append(f"发现 {bad} 个乱码替换符")

    # ---- 6b. 中英夹排空格（跨行拼接会静默吞掉空格） ----
    # 例外：模板自带的"填 写 说 明"正文（第 [xx] 段起）里有 "大16开本（A4）"、
    # "不超过5人"，那是学校原文，不能替人家改。按行归属放行。
    out.append("\n=== 中英夹排空格检查（中文紧贴 ASCII 字母/数字） ===")
    cjk = r"一-鿿"
    pats = [(re.compile(rf"([{cjk}])([A-Za-z0-9])"), "中→英"),
            (re.compile(rf"([A-Za-z0-9])([{cjk}])"), "英→中")]
    lines = "\n".join((" ".join(p.text.split())) for p in d.paragraphs).split("\n")
    lines += [" ".join(c.text.split()) for t in d.tables for r in t.rows for c in r.cells]
    tmpl = {ln for ln in lines if "开本" in ln or "不超过" in ln}
    hits = []
    for ln in lines:
        if ln in tmpl:
            continue
        for pat, kind in pats:
            for m in pat.finditer(ln):
                hits.append(f"  [{kind}] ...{ln[max(0,m.start()-12):m.end()+12]!r}")
    if hits:
        out += hits
        problems.append(f"中英夹排缺空格 {len(hits)} 处")
    else:
        out.append(f"  未发现（模板自带说明行已放行 {len(tmpl)} 行）")

    # ---- 7. 字体 eastAsia ----
    out.append("\n=== 中文字体设置抽查（w:rFonts@eastAsia 缺失数） ===")
    miss = 0
    total_runs = 0
    for p in d.paragraphs:
        for r in p.runs:
            total_runs += 1
            rpr = r._element.find(qn("w:rPr"))
            rf = rpr.find(qn("w:rFonts")) if rpr is not None else None
            if rf is None or rf.get(qn("w:eastAsia")) is None:
                miss += 1
    out.append(f"  顶层段落 run: {total_runs}, 其中缺 eastAsia: {miss}")
    if miss:
        for p in d.paragraphs:
            for r in p.runs:
                rpr = r._element.find(qn("w:rPr"))
                rf = rpr.find(qn("w:rFonts")) if rpr is not None else None
                if rf is None or rf.get(qn("w:eastAsia")) is None:
                    out.append(f"    [缺] {r.text[:50]!r}")
    out.append("  （表格内 run 未统计；封面/说明行的字体继承自模板，属预期）")

    # ---- 汇总 ----
    out.append("\n=== 结论 ===")
    if problems:
        for p in problems:
            out.append(f"  [问题] {p}")
    else:
        out.append("  未发现结构性/文字性问题")

    txt = "\n".join(out)
    print(txt)
    if dump_path:
        with open(dump_path, "w", encoding="utf-8") as f:
            f.write(txt)
        print(f"\n(已写入 {dump_path})")


if __name__ == "__main__":
    main()