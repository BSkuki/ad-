# -*- coding: utf-8 -*-
"""第三轮：放宽检索式补查主题文献，并用 Crossref 核准 Europe PMC 未收录的统计学经典文献。

第二轮 0 命中的原因记一下：`TITLE:` 字段是**短语精确匹配**，一次塞三个 TITLE 子句
等于要求标题同时含三串短语，命中率几乎为零。第三轮统一改成自由词 + 少量约束。
Benjamini-Hochberg 1995 是 JRSS-B，Europe PMC 不收，改走 Crossref API 核。

用法: python -I verify_refs3.py
"""
import json
import sys
import time
import urllib.parse
import urllib.request

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CROSSREF = "https://api.crossref.org/works"


def epmc(query, n=5):
    params = {"query": query, "format": "json", "pageSize": str(n), "resultType": "core"}
    url = EPMC + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "refs-verify/1.0"})
    with urllib.request.urlopen(req, timeout=45) as r:
        return json.loads(r.read().decode("utf-8")).get("resultList", {}).get("result", [])


def crossref(title, author=None):
    params = {"query.bibliographic": title, "rows": "3", "select": "title,author,container-title,issued,volume,issue,page,DOI"}
    if author:
        params["query.author"] = author
    url = CROSSREF + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "refs-verify/1.0 (mailto:noreply@example.com)"})
    with urllib.request.urlopen(req, timeout=45) as r:
        return json.loads(r.read().decode("utf-8"))["message"]["items"]


def show_epmc(rid, q):
    try:
        hits = epmc(q)
    except Exception as e:  # noqa: BLE001
        print(f"--- {rid} ERROR {e}")
        return
    print(f"--- {rid}: {q}  ({len(hits)} hits)")
    for h in hits:
        ji = h.get("journalInfo", {})
        print(f"    {h.get('pmid','')} | {h.get('title','')[:90]} | {ji.get('journal',{}).get('title','')} "
              f"{h.get('pubYear')};{ji.get('volume','')}({ji.get('issue','')}):{h.get('pageInfo','')} "
              f"| doi:{h.get('doi','')} | {h.get('authorString','')[:40]}")
    time.sleep(0.4)


def show_cr(rid, title, author=None):
    try:
        items = crossref(title, author)
    except Exception as e:  # noqa: BLE001
        print(f"--- {rid} ERROR {e}")
        return
    print(f"--- {rid} (crossref): {title}  ({len(items)} hits)")
    for it in items:
        au = "; ".join(f"{a.get('family','')} {a.get('given','')}".strip() for a in it.get("author", [])[:3])
        ct = (it.get("container-title") or [""])[0]
        iss = it.get("issued", {}).get("date-parts", [[""]])[0]
        print(f"    {(it.get('title') or [''])[0][:90]} | {ct} {iss} ;{it.get('volume','')}({it.get('issue','')}):"
              f"{it.get('page','')} | doi:{it.get('DOI','')} | {au}")
    time.sleep(0.4)


def main():
    show_epmc("Y01", 'gut microbiota AND Alzheimer AND (meta-analysis OR systematic review)')
    show_epmc("Y02", 'Bama AND longevity AND gut microbiome')
    show_epmc("Y03", 'Mendelian randomization AND gut microbiota AND Alzheimer')
    show_epmc("Y04", 'centenarian AND gut microbiota AND (China OR Chinese)')
    show_epmc("Y05", '16S rRNA AND hypervariable region AND V3-V4 AND V4 AND comparability')
    show_epmc("Y06", 'Mediterranean AND ketogenic AND diet AND gut microbiota AND cognitive')
    show_epmc("Y07", 'probiotics AND Alzheimer AND randomized controlled trial')
    show_epmc("Y08", 'short-chain fatty acids AND blood-brain barrier AND neuroinflammation')
    show_cr("Y09", "Controlling the false discovery rate: a practical and powerful approach to multiple testing", "Benjamini")
    show_cr("Y10", "Quantifying heterogeneity in a meta-analysis", "Higgins")


if __name__ == "__main__":
    main()