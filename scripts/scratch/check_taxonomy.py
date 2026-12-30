# -*- coding: utf-8 -*-
"""逐个核对候选菌的分类学身份 —— 走 EBI 而非 NCBI 直连。

为什么要写这个脚本:
  1. 本机 **NCBI 全线被墙** (eutils 挂 60 秒超时, api.ncbi.nlm.nih.gov 直接失败)。
     EBI 的 ENA taxonomy 与 UniProt taxonomy 用的都是 **NCBI Taxonomy 的同一套
     taxid 体系**(ENA/UniProt 直接导入 NCBI Taxonomy), 所以能拿到等价的核验结果。
  2. 更要紧的是: 候选清单里有 SILVA / GTDB 风格的**占位名**
     ("CAG-56"、"[Eubacterium] nodatum group"、"Lachnospiraceae FCS020 group"、
     "GCA-900066575"), 这些**不是有效发表的分类单元**。
     一个连正式学名都没有的"候选菌"是没法拿去做湿实验验证的 ——
     这件事必须在组会之前查清楚, 否则切入点会建在沙子上。

判断标准(逐条落到 TSV, 不靠印象):
  - 名字能否在两个独立服务里解析出 taxid
  - rank 是 genus / species 还是 no rank(clade)
  - lineage 里有没有 "unclassified" / "uncultured" / "environmental samples"
  - 名字里带方括号 = 分类学上有争议(待重新归类)

用法: python -I check_taxonomy.py
输出: results/tables/candidate_taxonomy_check.tsv  + 控制台摘要
"""
import csv
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

ROOT = r"D:\AD_brain_gut_project"
TABLES = os.path.join(ROOT, "results", "tables")
OUT = os.path.join(TABLES, "candidate_taxonomy_check.tsv")

UA = {"User-Agent": "candidate-taxonomy-check/1.0 (research; contact via project README)"}


def get_json(url, timeout=15, tries=2):
    """带重试的 GET。EBI 偶尔抽风, 单次失败不该让整条记录变成'查不到'。

    timeout/tries 都调小过: 最初 25s x 3 次, 45 个名字跑 5 分钟还没完就被外层
    timeout 杀掉了, 结果一条都没落盘。宁可快失败、逐条落盘, 也别攒到最后。
    """
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception as e:
            if i == tries - 1:
                return {"__error__": f"{type(e).__name__}: {e}"}
            time.sleep(1.5 * (i + 1))
    return {}


def ena_lookup(name):
    """ENA taxonomy: 返回 taxid + lineage。NCBI 同源。

    两个端点都试, 顺序有讲究:
      - scientific-name: 只认**现行学名**。查到说明名字干净。
      - any-name:        连**异名/曾用名/带方括号的争议名**一起搜。
    只问 scientific-name 会把 "[Eubacterium] nodatum" 这类判成"不存在",
    其实它存在 (taxid 35518), 只是 NCBI 给它挂了方括号 —— 这个区别对组会很重要:
    "查不到"和"存在但分类学有争议"是两回事。
    """
    for ep in ("scientific-name", "any-name"):
        url = ("https://www.ebi.ac.uk/ena/taxonomy/rest/" + ep + "/"
               + urllib.parse.quote(name, safe=""))
        d = get_json(url)
        if isinstance(d, list) and d:
            return {"taxid": str(d[0].get("taxId", "")),
                    "rank": d[0].get("rank", ""),
                    "lineage": d[0].get("lineage", ""),
                    "name": d[0].get("scientificName", ""),
                    "via": ep}
    return {"taxid": "", "rank": "", "lineage": "", "name": "", "via": ""}


def uniprot_lookup(name):
    """UniProt taxonomy: 也基于 NCBI taxid。用来做第二源交叉验证。

    注意 **不能用 fields= 参数**: 加了它 UniProt 一律回 HTTP 400,
    于是 45 个名字全都只"单源解析", 看起来像 EBI 数据缺失, 其实是请求写错了。
    第一版就栽在这 —— 一个静默失败的第二源比没有第二源更危险,
    因为它会让"两源均查不到"这个结论带上虚假的权威。
    去掉 fields 后, 返回体自带 taxonId/rank/parent/otherNames, 足够用。
    """
    url = ("https://rest.uniprot.org/taxonomy/search?query="
           + urllib.parse.quote(f'scientific:"{name}"', safe="")
           + "&size=5")
    d = get_json(url)
    if "__error__" in d:
        return {"taxid": "", "rank": "", "lineage": "", "_err": d["__error__"]}
    res = d.get("results") or []
    for r in res:
        if (r.get("scientificName") or "").lower() == name.lower():
            return {"taxid": str(r.get("taxonId", "")),
                    "rank": r.get("rank", ""),
                    "lineage": ((r.get("parent") or {}).get("scientificName", "")),
                    "name": r.get("scientificName", "")}
    if res:  # 精确名没命中, 退而记下最接近的, 但标记出来
        r = res[0]
        return {"taxid": str(r.get("taxonId", "")),
                "rank": r.get("rank", ""),
                "lineage": ((r.get("parent") or {}).get("scientificName", "")),
                "_approx": r.get("scientificName", "")}
    return {"taxid": "", "rank": "", "lineage": ""}


SUSPECT_WORDS = ("unclassified", "uncultured", "environmental samples",
                 "metagenome", "other sequences", "artificial")


def classify(name, ena, uni):
    """给每个名字定性。这一列是给组会看的结论, 所以判据要写死, 不能靠感觉。"""
    flags = []
    # 方括号要**按查到的现行学名**判, 不能只看候选清单里写的那个名字:
    # "Eubacterium nodatum" 本身不带括号, 但 NCBI 的现行名是 "[Eubacterium] nodatum"。
    resolved = ena.get("name", "") or uni.get("name", "") or name
    if re.match(r"^\s*\[.+\]", resolved) or "] " in resolved:
        flags.append("方括号=分类学争议")
    if re.search(r"\b(CAG-|GCA-|FCS\d+|UCG-|NK4A|RF\d+|NS\d+)\b", name):
        flags.append("GTDB/SILVA 占位名")
    if re.search(r"\bgroup\b|\bsensu stricto\b|\bsp\.$|\bgenus\b", name, re.I):
        flags.append("非独立分类单元(组/狭义属)")
    lin = (ena.get("lineage", "") + " " + uni.get("lineage", "")).lower()
    if any(w in lin for w in SUSPECT_WORDS):
        flags.append("谱系含未培养/未分类节点")

    got_ena, got_uni = bool(ena.get("taxid")), bool(uni.get("taxid"))
    if got_ena and got_uni:
        status = "两源均解析"
    elif got_ena or got_uni:
        status = "仅单源解析"
    else:
        status = "**两源均查不到**"
    return status, "; ".join(flags)


def main():
    names = []
    for fn, kind in [("candidates_protective.tsv", "protective"),
                     ("candidates_risk.tsv", "risk")]:
        with open(os.path.join(TABLES, fn), encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                names.append((r["genus"], kind, "genus"))
    for fn, kind in [("candidates_protective_species.tsv", "protective"),
                     ("candidates_risk_species.tsv", "risk")]:
        path = os.path.join(TABLES, fn)
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                nm = r.get("species") or list(r.values())[0]
                names.append((nm, kind, "species"))

    rows = []
    # 逐条落盘: 中途被杀也只丢当前这一条, 不必整轮重跑
    fh = open(OUT, "w", encoding="utf-8", newline="")
    writer = None
    for name, kind, level in names:
        ena = ena_lookup(name)
        uni = uniprot_lookup(name)
        time.sleep(0.25)  # 对 EBI 温柔一点
        status, flags = classify(name, ena, uni)
        row = {
            "name": name, "level": level, "kind": kind,
            "ena_taxid": ena.get("taxid", ""), "ena_rank": ena.get("rank", ""),
            "ena_resolved_name": ena.get("name", ""), "ena_via": ena.get("via", ""),
            "uniprot_taxid": uni.get("taxid", ""), "uniprot_rank": uni.get("rank", ""),
            "uniprot_name": uni.get("name", ""),
            "resolve_status": status, "flags": flags,
            "lineage": (ena.get("lineage") or uni.get("lineage") or "")[:400],
            "uniprot_approx": uni.get("_approx", ""),
        }
        rows.append(row)
        if writer is None:
            writer = csv.DictWriter(fh, fieldnames=list(row.keys()), delimiter="\t")
            writer.writeheader()
        writer.writerow(row)
        fh.flush()
        os.fsync(fh.fileno())
        print(f"  {name:42s} {status:14s} taxid={ena.get('taxid',''):>9s} "
              f"rank={ena.get('rank',''):<9s} 现行名={ena.get('name','') or '-':<34s} "
              f"{flags}", flush=True)
    fh.close()

    print(f"\n写入: {OUT}  ({len(rows)} 条)")
    print("\n=== 汇总 ===")
    from collections import Counter
    print("  解析状态:", dict(Counter(r["resolve_status"] for r in rows)))
    print("  问题标记:", dict(Counter(f for r in rows for f in r["flags"].split("; ") if f)))


if __name__ == "__main__":
    main()