"""
AD脑肠轴文献计量学分析 — PubMed数据源版本
用Biopython Entrez从PubMed获取文献数据，做关键词共现、趋势分析、突现检测
输出: 可视化图表 + VOSviewer网络文件 + 分析报告
"""

import matplotlib
matplotlib.use('TkAgg')

import sys
import time
import re
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import networkx as nx
from collections import Counter, defaultdict
from itertools import combinations
from wordcloud import WordCloud
from Bio import Entrez

# 修复 Windows GBK 终端编码问题
if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except:
        pass

# PubMed API设置 (NCBI要求在请求间加间隔)
Entrez.email = "research@example.com"
SLEEP = 0.34  # NCBI限制: 每秒不超过3次请求

# ============================================================
# 1. 检索策略
# ============================================================
QUERIES = {
    "core": (
        '("Alzheimer disease"[MeSH Terms] OR "Alzheimer"[Title/Abstract]) '
        'AND (("brain-gut axis"[Title/Abstract] OR "gut-brain axis"[Title/Abstract]) '
        'OR ("gastrointestinal microbiome"[MeSH Terms] AND ("brain"[Title/Abstract] OR "neurodegenerative"[Title/Abstract])) '
        'OR ("gut microbiota"[Title/Abstract] AND ("Alzheimer"[Title/Abstract] OR "dementia"[Title/Abstract] OR "neuroinflammation"[Title/Abstract])))'
    ),
    "broad": (
        '("Alzheimer disease"[MeSH Terms] OR Alzheimer[Title/Abstract]) '
        'AND ("gut"[Title/Abstract] OR "microbiome"[Title/Abstract] OR "microbiota"[Title/Abstract] OR "intestinal"[Title/Abstract]) '
        'AND ("brain"[Title/Abstract] OR "neurodegeneration"[Title/Abstract] OR "cognitive"[Title/Abstract] OR "neuroinflammation"[Title/Abstract])'
    ),
}

# 脑肠轴关键基因/因子 — 用于定向文献挖掘
KEY_FACTORS = [
    "BDNF", "GDNF", "CHRNA7", "TRPM5", "KLF4", "AHR", "CNTNAP4",
    "NGF", "TNF", "IL6", "IL1B", "TLR4", "NFKB1", "GFAP", "TREM2",
    "FXR", "TGR5", "PPARGC1A", "SIRT1", "MTOR", "MAPK1", "MAPK3",
    "ACHE", "CHAT", "SLC6A4", "TPH1", "IDO1", "KYNU", "DRD2",
]


def search_pubmed(query, max_records=2000):
    """搜索PubMed，返回PMIDs列表"""
    print(f"  Searching PubMed (max {max_records})...")
    handle = Entrez.esearch(db="pubmed", term=query, retmax=max_records,
                            sort="relevance", usehistory="y")
    results = Entrez.read(handle)
    handle.close()
    return results["IdList"], results.get("WebEnv"), results.get("QueryKey")


def fetch_details(id_list, webenv=None, query_key=None, batch_size=200, max_total=2000):
    """分批获取PubMed文献详细信息"""
    ids_to_fetch = id_list[:max_total]
    all_articles = []

    for start in range(0, len(ids_to_fetch), batch_size):
        batch = ids_to_fetch[start:start + batch_size]
        print(f"  Fetching {start + 1}-{min(start + batch_size, len(ids_to_fetch))} / {len(ids_to_fetch)}")
        try:
            if webenv and query_key:
                handle = Entrez.efetch(db="pubmed", rettype="medline", retmode="xml",
                                       retstart=start, retmax=batch_size,
                                       webenv=webenv, query_key=query_key)
            else:
                handle = Entrez.efetch(db="pubmed", id=",".join(batch),
                                       rettype="medline", retmode="xml")
            records = Entrez.read(handle)
            handle.close()
            all_articles.extend(list(records.get("PubmedArticle", [])))
        except Exception as e:
            print(f"  Batch fetch error: {e}")
        time.sleep(SLEEP)

    return all_articles


def parse_article(article):
    """解析单篇PubMed文章"""
    try:
        medline = article["MedlineCitation"]
        article_info = medline["Article"]
        mesh_headings = medline.get("MeshHeadingList", [])

        return {
            "pmid": str(medline.get("PMID", "")),
            "title": str(article_info.get("ArticleTitle", "")),
            "journal": str(article_info.get("Journal", {}).get("Title", "")),
            "year": int(str(article_info.get("Journal", {}).get("JournalIssue", {}).get("PubDate", {}).get("Year", "")) or 0),
            "authors": [
                f"{a.get('LastName', '')} {a.get('ForeName', '')}"
                for a in article_info.get("AuthorList", [])
            ],
            "affiliations": [str(a.get("AffiliationInfo", [{}])[0].get("Affiliation", ""))
                           for a in article_info.get("AuthorList", [])],
            "abstract": " ".join(str(t) for t in article_info.get("Abstract", {}).get("AbstractText", [])),
            "keywords": [str(kw) for kw in article_info.get("KeywordList", [[]])[0]],
            "mesh_terms": [str(m.get("DescriptorName", "")) for m in mesh_headings],
            "mesh_qualifiers": [str(q.get("QualifierName", ""))
                              for m in mesh_headings for q in m.get("QualifierNameList", [])],
            "pub_types": [str(pt) for pt in article_info.get("PublicationTypeList", [])],
            "doi": "",
        }
    except Exception as e:
        return None


def extract_keywords_combined(articles_df):
    """合并MeSH词 + 作者关键词"""
    all_keywords = []
    for _, row in articles_df.iterrows():
        kw_set = set()
        for kw in row.get("mesh_terms", []) + row.get("keywords", []):
            kw_clean = kw.lower().strip()
            if kw_clean and len(kw_clean) > 3:
                kw_set.add(kw_clean)
        all_keywords.append(kw_set)
    return all_keywords


# ============================================================
# 2. 分析函数
# ============================================================

def analyze_publication_trend(articles_df):
    """年度发文趋势"""
    year_counts = articles_df[articles_df["year"] > 0]["year"].value_counts().sort_index()
    year_counts = year_counts[year_counts.index >= 2000]

    fig, ax = plt.subplots(figsize=(10, 5))
    years = year_counts.index.tolist()
    counts = year_counts.values.tolist()

    ax.fill_between(years, counts, alpha=0.3, color="#58a6ff")
    ax.plot(years, counts, "o-", color="#1f6feb", linewidth=2, markersize=6)
    ax.set_xlabel("Year", fontsize=12)
    ax.set_ylabel("Publications", fontsize=12)
    ax.set_title("AD Brain-Gut Axis: Annual Publication Trend (PubMed)", fontsize=14, fontweight="bold")

    # 标注增长率
    if len(counts) >= 3:
        recent_3yr = np.mean(counts[-3:])
        early_3yr = np.mean(counts[:3])
        cagr = ((recent_3yr / early_3yr) ** (1 / (len(counts) / 2)) - 1) * 100 if early_3yr > 0 else 0
        ax.text(0.95, 0.9, f"CAGR ≈ {cagr:.1f}%", transform=ax.transAxes,
                ha="right", fontsize=11, bbox=dict(boxstyle="round", facecolor="#30363d", alpha=0.8))

    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("ad_brain_gut_trend.png", dpi=150, bbox_inches="tight")
    plt.close()
    return year_counts


def analyze_keyword_cooccurrence(articles_df, top_n=60):
    """关键词共现分析"""
    kw_sets = extract_keywords_combined(articles_df)
    word_freq = Counter()
    cooccur = Counter()

    for kw_set in kw_sets:
        kw_list = list(kw_set)
        word_freq.update(kw_list)
        for w1, w2 in combinations(sorted(kw_list), 2):
            cooccur[(w1, w2)] += 1

    top_words = [w for w, _ in word_freq.most_common(top_n)]

    # 共现矩阵
    idx_map = {w: i for i, w in enumerate(top_words)}
    matrix = np.zeros((top_n, top_n))
    for (w1, w2), count in cooccur.items():
        if w1 in idx_map and w2 in idx_map:
            matrix[idx_map[w1], idx_map[w2]] = count
            matrix[idx_map[w2], idx_map[w1]] = count

    # 生成VOSviewer网络文件
    vos_nodes = pd.DataFrame({
        "id": top_words,
        "label": top_words,
        "weight": [word_freq[w] for w in top_words],
        "x": np.random.uniform(-1, 1, top_n),
        "y": np.random.uniform(-1, 1, top_n),
    })
    vos_nodes.to_csv("vosviewer_keywords_nodes.csv", index=False)

    edges = []
    for (w1, w2), w in cooccur.items():
        if w1 in idx_map and w2 in idx_map and w >= 3:
            edges.append({"source": w1, "target": w2, "weight": w})
    pd.DataFrame(edges).to_csv("vosviewer_keywords_edges.csv", index=False)

    # 可视化: 词云
    fig, ax = plt.subplots(figsize=(12, 8))
    wc = WordCloud(width=1200, height=800, background_color="#0d1117",
                   colormap="viridis", max_words=100, min_font_size=8,
                   collocations=False)
    wc.generate_from_frequencies({w: f for w, f in word_freq.most_common(100)})
    ax.imshow(wc, interpolation="bilinear")
    ax.axis("off")
    ax.set_title("AD Brain-Gut Axis: Keyword Cloud", fontsize=16, fontweight="bold", color="white")
    plt.tight_layout()
    plt.savefig("ad_brain_gut_wordcloud.png", dpi=150, bbox_inches="tight", facecolor="#0d1117")
    plt.close()

    # 可视化: Top 20柱状图
    fig, ax = plt.subplots(figsize=(10, 8))
    top20 = word_freq.most_common(20)
    words, freqs = zip(*top20)
    colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(words)))
    ax.barh(range(len(words)), freqs, color=colors, edgecolor="white", linewidth=0.5)
    ax.set_yticks(range(len(words)))
    ax.set_yticklabels(words)
    ax.invert_yaxis()
    ax.set_xlabel("Frequency", fontsize=12)
    ax.set_title("AD Brain-Gut Axis: Top 20 Keywords", fontsize=14, fontweight="bold")
    for i, v in enumerate(freqs):
        ax.text(v + 0.5, i, str(v), va="center", fontsize=9)
    ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig("ad_brain_gut_top_keywords.png", dpi=150, bbox_inches="tight")
    plt.close()

    return word_freq, cooccur, top_words


def analyze_network(word_freq, cooccur, top_words, min_edge=5):
    """构建关键词共现网络图"""
    G = nx.Graph()

    for w in top_words[:40]:
        freq = word_freq.get(w, 0)
        if freq > 0:
            G.add_node(w, weight=freq)

    for (w1, w2), w in cooccur.items():
        if w1 in G and w2 in G and w >= min_edge:
            G.add_edge(w1, w2, weight=w)

    # 社区检测
    try:
        communities = nx.community.louvain_communities(G, seed=42)
    except:
        communities = [list(G.nodes())]

    community_colors = {}
    colors = plt.cm.tab10(np.linspace(0, 1, len(communities)))
    for i, comm in enumerate(communities):
        for node in comm:
            community_colors[node] = colors[i]

    # 布局
    pos = nx.spring_layout(G, k=2, iterations=50, seed=42)

    fig, ax = plt.subplots(figsize=(16, 12), facecolor="#0d1117")
    ax.set_facecolor("#0d1117")

    node_sizes = [np.log(G.nodes[n]["weight"] + 1) * 200 for n in G.nodes()]
    node_colors = [community_colors.get(n, "gray") for n in G.nodes()]

    edge_widths = [np.log(G.edges[e]["weight"] + 1) * 0.5 for e in G.edges()]
    edge_alphas = [min(G.edges[e]["weight"] / 30, 0.6) for e in G.edges()]

    nx.draw_networkx_edges(G, pos, alpha=0.3, edge_color="#8b949e",
                           width=edge_widths, ax=ax)
    nx.draw_networkx_nodes(G, pos, node_size=node_sizes, node_color=node_colors,
                           alpha=0.85, edgecolors="white", linewidths=0.5, ax=ax)

    for node, (x, y) in pos.items():
        ax.text(x, y, node, fontsize=8, ha="center", va="center",
                color="white", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#161b22", alpha=0.7, edgecolor="none"))

    ax.set_title("AD Brain-Gut Axis: Keyword Co-occurrence Network\n(颜色 = 社区聚类, 大小 = 频次, 连线 = 共现强度)",
                 fontsize=14, fontweight="bold", color="white")
    ax.axis("off")
    plt.tight_layout()
    plt.savefig("ad_brain_gut_network.png", dpi=150, bbox_inches="tight", facecolor="#0d1117")
    plt.close()

    # 社区摘要
    comm_summary = {}
    for i, comm in enumerate(communities):
        top_nodes = sorted(comm, key=lambda n: G.nodes[n].get("weight", 0), reverse=True)[:8]
        comm_summary[f"Cluster_{i+1}"] = top_nodes
        print(f"  Cluster {i+1}: {', '.join(top_nodes)}")

    return G, communities, comm_summary


def detect_burst_keywords(articles_df):
    """检测突现关键词 — 模拟CiteSpace的Burst Detection"""
    kw_sets = extract_keywords_combined(articles_df)
    valid_articles = articles_df[(articles_df["year"] >= 2005) & (articles_df["year"] <= 2025)]

    # 按年份统计关键词
    year_kw_freq = defaultdict(lambda: defaultdict(int))
    for _, row in valid_articles.iterrows():
        year = row["year"]
        for kw in kw_sets[row.name] if row.name < len(kw_sets) else set():
            year_kw_freq[year][kw] += 1

    years = sorted(year_kw_freq.keys())
    total_by_year = {y: sum(year_kw_freq[y].values()) for y in years}

    # 计算每个关键词的年度出现数
    all_kws = set()
    for y in years:
        all_kws.update(year_kw_freq[y].keys())

    # 只保留至少出现在3年的关键词，且总频次>=10
    qualified_kws = []
    for kw in all_kws:
        years_present = sum(1 for y in years if year_kw_freq[y].get(kw, 0) > 0)
        total = sum(year_kw_freq[y].get(kw, 0) for y in years)
        if years_present >= 3 and total >= 10:
            qualified_kws.append(kw)

    # 用最近3年 vs 早期3年均值计算突现强度
    early_years = years[:3]
    recent_years = years[-3:]

    burst_scores = []
    for kw in qualified_kws:
        early_mean = np.mean([year_kw_freq[y].get(kw, 0) for y in early_years])
        recent_mean = np.mean([year_kw_freq[y].get(kw, 0) for y in recent_years])
        if early_mean > 0:
            burst_strength = (recent_mean - early_mean) / early_mean
        elif recent_mean > 0:
            burst_strength = recent_mean
        else:
            burst_strength = 0

        if burst_strength > 0:
            burst_scores.append({
                "keyword": kw,
                "early_avg": early_mean,
                "recent_avg": recent_mean,
                "burst_strength": burst_strength,
                "total_count": sum(year_kw_freq[y].get(kw, 0) for y in years),
            })

    burst_df = pd.DataFrame(burst_scores).sort_values("burst_strength", ascending=False).head(30)
    burst_df.to_csv("burst_keywords.csv", index=False)

    # 可视化: Top 20突现词
    fig, ax = plt.subplots(figsize=(10, 8))
    top20 = burst_df.head(20)
    colors = ["#f85149" if s > 2 else "#d29922" if s > 1 else "#58a6ff"
              for s in top20["burst_strength"]]

    ax.barh(range(len(top20)), top20["burst_strength"].values, color=colors, edgecolor="white", linewidth=0.5)
    ax.set_yticks(range(len(top20)))
    ax.set_yticklabels(top20["keyword"].values)
    ax.invert_yaxis()
    ax.set_xlabel("Burst Strength (recent vs early ratio)", fontsize=12)
    ax.set_title("AD Brain-Gut Axis: Emerging/Burst Keywords\n(红色=强突现, 橙色=中, 蓝=弱)",
                 fontsize=14, fontweight="bold")
    for i, (v, total) in enumerate(zip(top20["burst_strength"].values, top20["total_count"].values)):
        ax.text(v + 0.1, i, f"n={total}", va="center", fontsize=8, color="gray")
    ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig("ad_brain_gut_burst.png", dpi=150, bbox_inches="tight")
    plt.close()

    return burst_df


def analyze_journals(articles_df):
    """期刊分布分析"""
    journal_counts = articles_df["journal"].value_counts().head(20)

    fig, ax = plt.subplots(figsize=(10, 7))
    colors = plt.cm.plasma(np.linspace(0.2, 0.9, len(journal_counts)))
    ax.barh(range(len(journal_counts)), journal_counts.values, color=colors, edgecolor="white", linewidth=0.5)
    ax.set_yticks(range(len(journal_counts)))
    ax.set_yticklabels([j[:50] for j in journal_counts.index])
    ax.invert_yaxis()
    ax.set_xlabel("Publications", fontsize=12)
    ax.set_title("AD Brain-Gut Axis: Top 20 Journals", fontsize=14, fontweight="bold")
    ax.grid(axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig("ad_brain_gut_journals.png", dpi=150, bbox_inches="tight")
    plt.close()

    return journal_counts


def analyze_countries(articles_df):
    """从Affiliation提取国家分布"""
    countries = Counter()
    country_map = {
        "china": "China", "beijing": "China", "shanghai": "China", "zhejiang": "China",
        "usa": "USA", "united states": "USA", "boston": "USA", "new york": "USA", "california": "USA",
        "japan": "Japan", "korea": "South Korea", "germany": "Germany", "france": "France",
        "uk": "UK", "united kingdom": "UK", "england": "UK", "london": "UK",
        "italy": "Italy", "spain": "Spain", "canada": "Canada", "australia": "Australia",
        "sweden": "Sweden", "netherlands": "Netherlands", "brazil": "Brazil", "india": "India",
    }

    for _, row in articles_df.iterrows():
        aff_text = " ".join(row.get("affiliations", [])).lower()
        found = set()
        for key, country in country_map.items():
            if key in aff_text and country not in found:
                countries[country] += 1
                found.add(country)

    if not countries:
        print("  Warning: No country data extracted from affiliations")
        return pd.Series(dtype=int)

    country_series = pd.Series(dict(countries.most_common(15)))

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.bar(range(len(country_series)), country_series.values,
           color=plt.cm.tab20(np.linspace(0, 1, len(country_series))), edgecolor="white")
    ax.set_xticks(range(len(country_series)))
    ax.set_xticklabels(country_series.index, rotation=45, ha="right", fontsize=10)
    ax.set_ylabel("Publications (approximate)", fontsize=12)
    ax.set_title("AD Brain-Gut Axis: Country Distribution (from Affiliations)", fontsize=14, fontweight="bold")
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig("ad_brain_gut_countries.png", dpi=150, bbox_inches="tight")
    plt.close()

    return country_series


# ============================================================
# 3. 主流程
# ============================================================

def main():
    print("=" * 60)
    print("AD脑肠轴文献计量学分析 (PubMed数据源)")
    print("=" * 60)

    # Step 1: 检索PubMed
    print("\n[1/6] Searching PubMed...")
    id_list, webenv, query_key = search_pubmed(QUERIES["broad"], max_records=3000)
    print(f"  Found {len(id_list)} articles (displaying top 3000)")

    if not id_list:
        print("ERROR: No results returned. Check query syntax.")
        return

    # Step 2: 获取详细信息
    print("\n[2/6] Fetching article details...")
    max_fetch = min(len(id_list), 2000)
    articles = fetch_details(id_list, webenv, query_key, max_total=max_fetch)

    # Step 3: 解析
    print("\n[3/6] Parsing articles...")
    parsed = []
    for art in articles:
        p = parse_article(art)
        if p and p["year"] > 0:
            parsed.append(p)
            try:
                print(f"  [{len(parsed)}/{len(articles)}] {p['year']} | {p['title'][:80]}...", end="\r")
            except UnicodeEncodeError:
                print(f"  [{len(parsed)}/{len(articles)}] {p['year']} | (title omitted)...", end="\r")

    articles_df = pd.DataFrame(parsed)
    print(f"\n  Parsed {len(articles_df)} valid articles")
    print(f"  Year range: {articles_df['year'].min()} - {articles_df['year'].max()}")

    # Step 4: 发文趋势
    print("\n[4/6] Analyzing publication trends...")
    year_counts = analyze_publication_trend(articles_df)
    print(f"  Peak year: {year_counts.idxmax()} ({year_counts.max()} publications)")

    # Step 5: 关键词分析
    print("\n[5/6] Analyzing keywords...")
    word_freq, cooccur, top_words = analyze_keyword_cooccurrence(articles_df)
    print(f"  Unique keywords: {len(word_freq)}")
    print(f"  Top 10: {[w for w, _ in word_freq.most_common(10)]}")

    # 网络分析
    print("\n  Building co-occurrence network...")
    G, communities, comm_summary = analyze_network(word_freq, cooccur, top_words)

    # 突现检测
    print("\n  Detecting burst keywords...")
    burst_df = detect_burst_keywords(articles_df)
    if len(burst_df) > 0:
        print(f"  Top emerging keywords: {burst_df.head(10)['keyword'].tolist()}")

    # 补充分析
    print("\n[6/6] Supplementary analyses...")
    journal_counts = analyze_journals(articles_df)
    country_series = analyze_countries(articles_df)

    # ============================================================
    # 保存完整数据库
    # ============================================================
    articles_df.to_csv("ad_brain_gut_articles_db.csv", index=False)
    word_freq_df = pd.DataFrame(word_freq.most_common(200), columns=["keyword", "frequency"])
    word_freq_df.to_csv("ad_brain_gut_keyword_freq.csv", index=False)

    # ============================================================
    # 打印综合报告
    # ============================================================
    print("\n" + "=" * 60)
    print("分析完成! 输出文件:")
    print("=" * 60)
    print("  数据文件:")
    print("    ad_brain_gut_articles_db.csv    — 完整文献数据库")
    print("    ad_brain_gut_keyword_freq.csv   — 关键词词频")
    print("    burst_keywords.csv              — 突现词检测结果")
    print("    vosviewer_keywords_nodes.csv    — VOSviewer节点文件")
    print("    vosviewer_keywords_edges.csv    — VOSviewer边文件")
    print("  可视化:")
    print("    ad_brain_gut_trend.png          — 发文趋势")
    print("    ad_brain_gut_wordcloud.png      — 关键词词云")
    print("    ad_brain_gut_top_keywords.png   — Top 20关键词")
    print("    ad_brain_gut_network.png        — 共现网络图")
    print("    ad_brain_gut_burst.png           — 突现词检测")
    print("    ad_brain_gut_journals.png       — 期刊分布")
    print("    ad_brain_gut_countries.png      — 国家分布")

    print("\n" + "=" * 60)
    print("核心发现 (初步)")
    print("=" * 60)
    if len(burst_df) > 0:
        print(f"\n  最强突现词 (研究前沿):")
        for _, row in burst_df.head(8).iterrows():
            print(f"    {row['keyword']:40s} burst={row['burst_strength']:.1f}  (n={row['total_count']})")

    if len(comm_summary) > 0:
        print(f"\n  关键词聚类 ({len(comm_summary)}个主题):")
        for cluster, terms in comm_summary.items():
            print(f"    {cluster}: {' | '.join(terms[:5])}")


if __name__ == "__main__":
    main()
