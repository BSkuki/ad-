# -*- coding: utf-8 -*-
"""第五轮（收尾）：核准最后几条要引的文献，然后冻结参考文献表。

用法: python -I verify_refs5.py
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
    show("W01", "EXT_ID:39346576")
    show("W02", "EXT_ID:39061418")
    show("W03", 'TITLE:"causal" AND TITLE:"gut microbiota" AND TITLE:"Alzheimer" AND TITLE:"Mendelian"')
    show("W04", 'TITLE:"AkkerMansia" OR TITLE:"Akkermansia" AND TITLE:"muciniphila" AND TITLE:"Alzheimer"')
    show("W05", 'TITLE:"Odoribacter" OR TITLE:"Odoribacter splanchnicus"')
    show("W06", 'TITLE:"Faecalibacterium prausnitzii" AND TITLE:"butyrate" AND TITLE:"anti-inflammatory"')
    show("W07", 'TITLE:"strain-level" AND TITLE:"gut microbiome" AND TITLE:"metagenomics"')
    show("W08", 'TITLE:"IdTaxa" OR TITLE:"DECIPHER" AND TITLE:"taxonomic assignment"')
    show("W09", 'TITLE:"two-sample Mendelian randomization" AND TITLE:"microbiome" AND TITLE:"disease"')
    show("W10", 'TITLE:"Alzheimer" AND TITLE:"gut microbiota" AND TITLE:"16S" AND TITLE:"V4"')


if __name__ == "__main__":
    main()