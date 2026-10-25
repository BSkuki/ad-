# -*- coding: utf-8 -*-
"""第二轮题录核准：补查第一轮 NOTFOUND / 疑似答错的条目。

第一轮暴露的两个问题值得记下来：
  1) "The Microbiota-Gut-Brain Axis" 题名检索**答错了** —— Europe PMC 返回的是
     2026 年 Neurotoxicology 的一篇同题名文章。只按题名检索会静默拿到错文献，
     所以第二轮加上了期刊/年份约束并在人工核对里看 authorString。
  2) Wilmanski 2021 Nat Metab 返回页码是 586（疑似 author correction 而非正文），
     必须看清 title 字段再决定用不用。

用法: python -I verify_refs2.py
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

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

QUERIES = [
    ("X01", 'TITLE:"The Microbiota-Gut-Brain Axis" AND JOURNAL:"Physiological reviews"'),
    ("X02", 'TITLE:"Gut microbiome pattern reflects healthy ageing and predicts survival in humans" AND JOURNAL:"Nature metabolism"'),
    ("X03", 'TITLE:"Controlling the false discovery rate"'),
    ("X04", 'TITLE:"Microbiome and Alzheimer" AND TITLE:"meta-analysis"'),
    ("X05", 'TITLE:"longevity" AND TITLE:"gut microbiota" AND TITLE:"Bama"'),
    ("X06", 'TITLE:"gut microbiota" AND TITLE:"Alzheimer" AND TITLE:"Chinese" AND TITLE:"cohort"'),
    ("X07", 'TITLE:"Alterations in the gut microbiome" AND TITLE:"Alzheimer" AND TITLE:"meta-analysis"'),
    ("X08", 'TITLE:"Effect of Probiotic Supplementation" AND TITLE:"Alzheimer"'),
    ("X09", 'TITLE:"Hodgkin-Huxley"'),  # 占位, 不会用到 (模板样例的题目, 只检一条确认 API 正常)
    ("X10", 'TITLE:"dada2" AND TITLE:"amplicon"'),
]


def fetch(query):
    params = {"query": query, "format": "json", "pageSize": "5", "resultType": "core"}
    url = API + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "refs-verify/1.0"})
    with urllib.request.urlopen(req, timeout=45) as r:
        return json.loads(r.read().decode("utf-8"))


def main():
    out = []
    for rid, q in QUERIES:
        try:
            data = fetch(q)
        except Exception as e:  # noqa: BLE001
            print(f"{rid}\tERROR\t{e}")
            continue
        hits = data.get("resultList", {}).get("result", [])
        print(f"--- {rid}: {q}  ({len(hits)} hits)")
        for h in hits:
            ji = h.get("journalInfo", {})
            print(f"    {h.get('pmid','')} | {h.get('title','')[:95]} | {ji.get('journal',{}).get('title','')} "
                  f"{h.get('pubYear')};{ji.get('volume','')}({ji.get('issue','')}):{h.get('pageInfo','')} "
                  f"| doi:{h.get('doi','')} | {h.get('authorString','')[:45]}")
            out.append(h)
        time.sleep(0.4)

    with open("refs_verified2.json", "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(f"\nwrote refs_verified2.json ({len(out)} records)")


if __name__ == "__main__":
    main()