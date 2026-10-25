# -*- coding: utf-8 -*-
"""用 Europe PMC REST API 核准拟引用文献的真实题录，避免手写编造卷期页。

为什么必须这么做：skill 的硬规矩是不得编造 DOI/作者/期刊/卷期页。手写题录
在申报书里是硬伤（评审会拿去核），所以这里用 API 逐条回查，把 API 返回的
authorString / journalTitle / pubYear / volume / issue / pageInfo / doi / pmid
直接落成题录字符串，而不是靠记忆写。

用法: python -I verify_refs.py  ->  输出 refs_verified.tsv + refs_verified.txt
"""
import json
import sys
import time
import urllib.parse
import urllib.request

# Windows 控制台默认 GBK, 题录里有欧洲字符/破折号 -> print 会 UnicodeEncodeError
# (2026-10-25 实际踩到)。显式把 stdout 转 utf-8, 不依赖 PYTHONIOENCODING。
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

# (序号, 用于检索的题名片段, 期望年, 期望刊)  —— 期望值只用来做人工复核提示
QUERIES = [
    ("R01", "New insights into the genetic etiology of Alzheimer's disease and related dementias", 2022, "Nature genetics"),
    ("R02", "Large-scale association analyses identify host factors influencing human gut microbiome composition", 2021, "Nature genetics"),
    ("R03", "Longevity of centenarians is reflected by the gut microbiome with youth-associated signatures", 2023, "Nature aging"),
    ("R04", "Gut microbiome alterations in Alzheimer's disease", 2017, "Scientific reports"),
    ("R05", "Association of brain amyloidosis with pro-inflammatory gut bacterial taxa and peripheral inflammation markers in cognitively impaired elderly", 2017, "Neurobiology of aging"),
    ("R06", "Altered microbiomes distinguish Alzheimer's disease from amnestic mild cognitive impairment and health in a Chinese cohort", 2019, "Brain, behavior, and immunity"),
    ("R07", "Mild cognitive impairment has similar alterations as Alzheimer's disease in gut microbiota", 2019, "Alzheimer's & dementia"),
    ("R08", "High-resolution sample inference from Illumina amplicon data", 2016, "Nature methods"),
    ("R09", "The SILVA ribosomal RNA gene database project: improved data processing and web-based tools", 2013, "Nucleic acids research"),
    ("R10", "Optimizing taxonomic classification of marker-gene amplicon sequences with QIIME 2's q2-feature-classifier plugin", 2018, "Microbiome"),
    ("R11", "Causal relationships among the gut microbiome, short-chain fatty acids and metabolic diseases", 2019, "Nature genetics"),
    ("R12", "Mendelian randomization with invalid instruments: effect estimation and bias detection through Egger regression", 2015, "International journal of epidemiology"),
    ("R13", "Detection of widespread horizontal pleiotropy in causal relationships inferred from Mendelian randomization between complex traits and diseases", 2018, "Nature genetics"),
    ("R14", "Quantifying heterogeneity in a meta-analysis", 2002, "Statistics in medicine"),
    ("R15", "Controlling the false discovery rate: a practical and powerful approach to multiple testing", 1995, ""),
    ("R16", "The Microbiota-Gut-Brain Axis", 2019, "Physiological reviews"),
    ("R17", "Gut microbiota and extreme longevity", 2016, "Current biology"),
    ("R18", "Gut microbiota signatures of longevity", 2016, "Current biology"),
    ("R19", "Gut microbiome pattern reflects healthy ageing and predicts survival in humans", 2021, "Nature metabolism"),
    ("R20", "The gut microbiome as a modulator of healthy ageing", 2022, "Nature reviews. Gastroenterology & hepatology"),
    ("R21", "Alzheimer's Disease Microbiome Is Associated with Dysregulation of the Anti-Inflammatory P-Glycoprotein Pathway", 2021, "mBio"),
    ("R22", "Genome-wide associations of human gut microbiome variation and implications for causal inference analyses", 2020, "Nature microbiology"),
    ("R23", "Sample size and power calculations in Mendelian randomization with a single instrumental variable and a binary outcome", 2014, "International journal of epidemiology"),
    ("R24", "Gut microbiome and serum metabolome alterations in obesity and after weight-loss intervention", 2017, "Nature medicine"),
]


def fetch(title, year, journal):
    q = f'TITLE:"{title}"'
    params = {
        "query": q,
        "format": "json",
        "pageSize": "5",
        "resultType": "core",
    }
    url = API + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "refs-verify/1.0"})
    with urllib.request.urlopen(req, timeout=45) as r:
        return json.loads(r.read().decode("utf-8"))


def main():
    rows = []
    for rid, title, year, journal in QUERIES:
        try:
            data = fetch(title, year, journal)
        except Exception as e:  # noqa: BLE001
            rows.append((rid, "ERROR", str(e), "", "", "", "", "", "", ""))
            print(f"{rid}\tERROR\t{e}")
            continue
        hits = data.get("resultList", {}).get("result", [])
        # 优先挑年份匹配的
        pick = None
        for h in hits:
            if str(h.get("pubYear")) == str(year):
                pick = h
                break
        if pick is None and hits:
            pick = hits[0]
        if pick is None:
            rows.append((rid, "NOTFOUND", title, str(year), journal, "", "", "", "", ""))
            print(f"{rid}\tNOTFOUND\t{title[:60]}")
            continue
        rows.append((
            rid,
            "OK",
            pick.get("title", ""),
            pick.get("pubYear", ""),
            pick.get("journalInfo", {}).get("journal", {}).get("title", "") or pick.get("journalTitle", ""),
            pick.get("authorString", ""),
            pick.get("journalInfo", {}).get("volume", ""),
            pick.get("journalInfo", {}).get("issue", ""),
            pick.get("pageInfo", ""),
            pick.get("doi", ""),
            pick.get("pmid", ""),
        ))
        print(f"{rid}\tOK\t{pick.get('authorString','')[:50]} | {pick.get('journalInfo',{}).get('journal',{}).get('title','')} "
              f"{pick.get('pubYear')};{pick.get('journalInfo',{}).get('volume','')}({pick.get('journalInfo',{}).get('issue','')}):"
              f"{pick.get('pageInfo','')} doi:{pick.get('doi','')} pmid:{pick.get('pmid','')}")
        time.sleep(0.4)

    with open("refs_verified.tsv", "w", encoding="utf-8") as f:
        f.write("id\tstatus\ttitle\tyear\tjournal\tauthors\tvolume\tissue\tpages\tdoi\tpmid\n")
        for r in rows:
            f.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")
    print(f"\nwrote refs_verified.tsv ({len(rows)} rows)")


if __name__ == "__main__":
    main()