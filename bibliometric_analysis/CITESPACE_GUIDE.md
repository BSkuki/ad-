# CiteSpace 文献计量学操作指南 — AD脑肠轴

## 软件准备

1. **CiteSpace 下载**：https://citespace.podia.com/ （免费，需注册）
   - 需要 Java 8/11 运行环境
   - 下载 `.jar` 文件，双击运行

2. **文献管理软件**（任选其一）：
   - EndNote / Zotero（用于导出WoS记录）

---

## WoS 检索式（直接复制到 Web of Science 高级检索框）

```
TS=("Alzheimer*" OR "Alzheimer disease") AND TS=(("brain-gut axis" OR "gut-brain axis" OR "gut-brain") OR ("gut microbiota" OR "gut microbiome" OR "intestinal microbiota") AND ("brain" OR "neuro*" OR "cognitive" OR "dementia"))
```

**检索设置**：
- 数据库: Web of Science Core Collection
- 引文索引: SCI-EXPANDED, SSCI
- 时间范围: 2000-2025
- 文献类型: Article, Review
- 语言: English

---

## CiteSpace 操作步骤

### Step 1: 导出数据

1. WoS检索结果 → 选择"Export" → "Plain text file"
2. 每次导出最多500条 → 分批次导出
3. 记录内容: **Full Record and Cited References**
4. 命名规则: `download_XXX.txt`（CiteSpace固定前缀要求）
5. 将所有导出的txt文件放入一个文件夹,如 `data/wos_ad_gut_brain/`

### Step 2: 新建项目

1. CiteSpace → New Project
2. Project Name: `AD_Brain_Gut_Axis`
3. Data Directory: 选择上面存放txt的文件夹
4. 其他默认 → Save

### Step 3: 时区分割与阈值设置

- Time Slicing: From `2000` To `2025`, Years Per Slice: `1`
- Node Types: 依次选择 **Keyword**, **Institution**, **Country**, **Reference**
- Selection Criteria: `g-index` (k=25) 或 `Top N=50`
- Pruning: 勾选 Pathfinder + Pruning sliced networks

### Step 4: 依次运行以下分析

| 节点类型 | 分析目标 | 操作要点 |
|---------|---------|---------|
| **Keyword** | 关键词共现 + 聚类 | 运行后 → Clustering → LLR算法 → 标注聚类 |
| **Keyword** | Burst Detection | 点击 Burstness → 查看 γ 值高的词 |
| **Institution** | 机构合作网络 | 合并同机构不同写法 |
| **Country** | 国家合作网络 | 观察跨国合作密度 |
| **Reference** | 共被引聚类 | Timeline View 看研究演变 |

### Step 5: 导出可视化

- 每个视图 → Export → PNG
- 聚类信息 → Save As → CSV
- Burst结果 → Save

---

## VOSviewer 替代方案（更简单，不依赖Java）

1. 下载 VOSviewer：https://www.vosviewer.com/
2. WoS导出同上述 Step 1
3. VOSviewer → Create → Create a map based on bibliographic data
4. 选择 "Read data from bibliographic database files" → WoS
5. Type of analysis: **Co-occurrence** → Unit: **All keywords**
6. Counting method: **Full counting**
7. Threshold: 关键词至少出现 **5次**
8. 可视化调节 → 导出

---

## 运行 Python 分析（本目录脚本）

```bash
cd bibliometric_analysis
python pubmed_bibliometric.py
```

该脚本自动完成：
- PubMedAPI检索 AD脑肠轴文献
- 关键词共现矩阵+网络图
- 突现词检测（模拟CiteSpace burst）
- 发文趋势、期刊分布、国家分布
- 导出VOSviewer兼容文件
