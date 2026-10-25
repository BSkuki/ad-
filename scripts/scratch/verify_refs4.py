# -*- coding: utf-8 -*-
"""第四轮：核准本项目**实际使用**的数据来源文献（队列原始论文）+ 补全被截断的题名。

为什么这一轮最关键：申报书里写"用了 3 个公开 AD 队列"，评审会追问数据出处。
队列原始论文必须按真实题录引，不能只写 BioProject 号。

用法: python -I verify_refs4.py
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


def epmc(query, n=4):
    params = {"query": query, "format": "json", "pageSize": str(n), "resultType": "core"}
    url = EPMC + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "refs-verify/1.0"})
    with urllib.request.urlopen(req, timeout=45) as r:
        return json.loads(r.read().decode("utf-8")).get("resultList", {}).get("result", [])


def show(rid, q, n=4):
    try:
        hits = epmc(q, n)
    except Exception as e:  # noqa: BLE001
        print(f"--- {rid} ERROR {e}")
        return
    print(f"--- {rid}: {q}  ({len(hits)} hits)")
    for h in hits:
        ji = h.get("journalInfo", {})
        print(f"    pmid:{h.get('pmid','')} | {h.get('title','')}")
        print(f"        {h.get('authorString','')}")
        print(f"        {ji.get('journal',{}).get('title','')} {h.get('pubYear')};"
              f"{ji.get('volume','')}({ji.get('issue','')}):{h.get('pageInfo','')} | doi:{h.get('doi','')}")
    time.sleep(0.4)


def main():
    # 队列原始论文：PRJEB86129 的 PMID 已在项目文档中记录
    show("Z01", "EXT_ID:40764790")
    # 按 BioProject 号在全库检索队列论文
    show("Z02", '"PRJNA1090543"')
    show("Z03", '"PRJNA1471705"')
    show("Z04", '"PRJEB86129"')
    # 补全第三轮被截断的题名
    show("Z05", "EXT_ID:42390364")
    show("Z06", "EXT_ID:42491419")
    # 中国 AD/MCI 16S 大队列
    show("Z07", 'TITLE:"gut microbiome" AND TITLE:"Alzheimer" AND TITLE:"China"')
    show("Z08", 'TITLE:"Faecalibacterium" AND TITLE:"Alzheimer"')
    # 广西/巴马长寿人群菌群
    show("Z09", 'TITLE:"longevity" AND TITLE:"gut microbiota" AND TITLE:"Guangxi"')
    show("Z10", 'TITLE:"centenarians" AND TITLE:"gut microbiome" AND TITLE:"signature"')


if __name__ == "__main__":
    main()