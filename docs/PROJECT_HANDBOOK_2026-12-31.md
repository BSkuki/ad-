# 项目交接册：广西长寿—阿尔茨海默病 脑肠轴候选菌群（大创项目）

> **版本**：2026-12-31 整理（最后一次项目文件改动：2026-10-26 15:06）
> **项目根目录**：`D:\AD_brain_gut_project`（git 仓库，单 commit `9719ed9`，2026-10-25）
> **原始数据**：`D:\AD_brain_gut_data`（GMLP Nature Aging 2023 附件 + raw）
> **本册用途**：交给下一个 AI / 合作者，无需翻阅全部历史即可接手。所有数字均来自 `results/` 下的结果表与三份 docs（见 §9 文件索引）。

---

## 0. 给接手者的导读（先读这里）

1. 本项目的**核心产出不是阳性结论**，而是：一条可复现的 16S→差异→meta→交集→MR 管线 + 一组**如实报告的阴性结果** + 一份**假设生成候选清单**。任何地方都**不要**把候选表写成"发现"。
2. **2026-10-26 组会备忘已把立论改写**：从"找保护菌"改为"**属水平菌群—AD 关联跨队列不可重复，并量化了可测量的技术原因**"（高变区选择、检出地板）。大创主体的推荐路线是 **方案 A（V3–V4 读长裁剪重跑）+ 方案 B（方法学综述）**；湿实验候选收敛到 **Odoribacter / Intestinibacter / Barnesiella** 三个空白属，属后续课题。
3. 申报书（大创，一年期 2026-11 至 2027-10）是 **2026-10-25 版**，尚未按 10-26 新立论改写。
4. 项目从 10-26 起**停更**；10-26 的三项改动**未提交 git**。
5. 读完本册若需细节，按此顺序读原文档：`docs/GROUP_MEETING_ANGLE_2026-10-26.md`（最新方向）→ `docs/PROGRESS_REPORT_2026-10-22.md`（最全，108 KB，含所有失败记录与实测）→ `docs/ANALYSIS_PLAN.md`（方法与纪律，64 KB）。
6. **措辞红线见 §8**，写论文/答辩/申报书前必读。


---

## 1. 项目速览

| 项 | 内容 |
|---|---|
| 项目名 | 广西长寿人群—阿尔茨海默病脑肠轴候选菌群的跨队列交集解析与因果验证 |
| 性质 | 大学生创新创业训练计划（大创），一年期：2026-11 至 2027-10 |
| 负责方 | 个人项目（用户：医学研究者，中文交流） |
| 负责人 | 申报书成稿时未填（`results/项目申报书_广西AD脑肠轴_20261025.docx`） |
| 核心设计 | 广西长寿端（GMLP，1575 人 / 297 百岁）作保护性极端表型锚点 × 3 个公开 AD 16S 队列（215 例）→ 双端交集 → 两样本 MR 补因果方向 |
| 现实约束 | ① 公共库不存在广西 AD 患者肠道菌群队列 ② 东亚 AD GWAS 无公开 summary stats ③ 本机 NCBI 全站不可达 ④ 本机 12 核 / 15.2 GB 内存偏紧 |
| 当前状态 | 全管线已跑通，报告/图/申报书已成稿；方向结论 10-26 改写；方案 A 尚未开始 |


---

## 2. 科学问题与设计

**科学问题**：在广西长寿带背景下，寻找同时在（i）广西百岁老人中富集、（ii）AD 患者中耗竭、（iii）有遗传学因果证据的肠道菌。

**三层证据结构**

| 层 | 数据 | 作用 |
|---|---|---|
| 长寿端 | GMLP 广西长寿 16S（属 + 种水平，本地已有） | 定义"长寿富集 / 年轻态保留"菌 |
| 疾病端 | 3 个核心 AD 16S 队列（215 例），统一 DADA2 + SILVA 138.1 重处理 | 定义"AD 富集 / 耗竭"菌 |
| 因果端 | MiBioGen（211 taxa）→ Bellenguez 2022 AD GWAS | 两样本孟德尔随机化 |

**三条替代路线**（因约束而定）：
1. 地域性由长寿端承载；疾病端用公开 AD 队列；措辞只能说"广西长寿相关且与 AD 方向一致"，**不能说**"广西 AD 特有益生菌"。
2. 因果性用两样本 MR 补齐（暴露与结局 GWAS 均为欧洲人群，外推限制须写明）。
3. 分辨率分两层：16S 属水平为主（同流程同参考库）；种水平用 GMLP 作者 level-7 表 + WGS 存在性核查补充。

**关键叙事**：GMLP 中存在**非单调 / U 型"年轻态保留"**模式（青年 20–44 与百岁 100–117 两端均高、中年 66–85 低），如 `Sutterella`、`Bilophila`、`Parasutterella`、`Butyricimonas`，在属与种水平均可见 → "长寿 ≠ 单纯抗衰老，而是保留青年态"。


---

## 3. 数据资产（全部已落盘，标签逐条核验）

### 3.1 长寿端：GMLP（广西，Pang S 等，Nature Aging 2023;3(4):436-449，DOI 10.1038/s43587-023-00389-y）

- 1575 人 16S，含 **297 位百岁老人**，1.5 年随访；元数据含年龄/性别/BMI/血压/饮酒/饮茶/健康状况。
- 属水平表 736 属；种水平表 1576 种（作者随论文提供的 LEfSe level-7 输入表，997 样本 = 20–44 岁 314 + 66–85 岁 386 + 100–117 岁 297）。
- 本地路径：`data/gmlp/gmlp_genus_relab.tsv`、`data/gmlp/gmlp_species_relab.tsv`；元数据 `metadata/gmlp_metadata.tsv`。
- 与官方 level-6 属表交叉验证：逐属相关中位 r = 0.967，455/573 个属 r > 0.8。
- ⚠️ GMLP 种表每样本行和中位仅 0.46（作者为 LEfSe 筛过的子集），不能与 AD 端全群落相对丰度直接比大小，只能比方向与效应量（须写进 Methods）。
- ⚠️ 作者单位含广西科学院（State Key Laboratory of Non-food Biomass and Enzyme Technology 等）——广西长寿菌群空间有主场团队。

### 3.2 AD 疾病端：核心 3 个肠道 16S 队列（+1 个可选补充）

| Accession | 队列 / 地区 | 分组 | 16S 区域 | ASV 数 | 每样本平均 ASV | 文献 | 状态 |
|---|---|---|---|---|---|---|---|
| **PRJEB86129** | 波多黎各大学 | 51 AD vs 51 对照（102） | **V4** | 3,866 | 38 | Sepúlveda-Rivera V 等，Sci Rep 2025;15(1):28505（PMID 40764790） | 核心 |
| **PRJNA1090543** | 浙江大学，中国 | **39 散发 AD vs 39 对照**（78） | V3–V4 | 11,321 | 145 | 未公开发表 | 核心 |
| **PRJNA1471705** | 丽水学院，浙江，中国 | 12 AD / 12 MCI / 11 对照（35） | V3–V4 | 8,646 | 247 | 新投稿 | 核心 |
| ~~PRJNA1028813~~ | Astana，哈萨克斯坦 | 41 AD vs 42 对照 | V3–V4 | 72,755 | **877** | Kozhakhmetov S 等，Int J Alzheimers Dis 2024;2024:9741811（PMID 39346576） | **移出核心**，缓存保留 |

**核心范围 = 215 例 = 102 AD vs 101 对照（+12 MCI）**，组间均衡。若纳入 PRJNA1028813 为 286 例（143 vs 143），已不是核心范围。

- **PRJNA1028813 移出理由（方法学）**：每样本 ASV 877，是其余 3 队列（38/145/247）的 4~23 倍，ASV 暴增而 reads 不变 = 去噪未收敛的特征；且是恒定 Phred 质量队列。去噪缓存已保留，日后要加约 3 小时、完全可逆。
- **PRJNA1090543 是混合扩增子项目**：ENA 记录"78 AD vs 78 对照 / V4"是错的；156 run 中 78 个 16S、78 个真菌 ITS，且化学与家族性/散发性完全嵌套；可用细菌子集仅 39 vs 39。
- **PRJNA1471705 数据质量异常（必须写进局限）**：原始 ASV 表 35×123,988，去嵌合体 93% 被去除（115,342/123,988）、reads 保留仅 31.5%；最终 8,646 ASV 正常，故**保留但权重不可与其它队列等同**，论文需披露并做"剔除该队列"敏感性分析（对照 PRJEB86129 嵌合体 44%、reads 保留 94.6%）。
- **扩增子区域判定必须按 reads 序列位置**（开头 60 bp 落 V3 侧还是 V4 侧），不能按"是否出现保守序列"；ENA 元数据不可信，类型/区域一律以 `results/tables/amplicon_type_per_run.tsv` 为准。
- **PRJEB86129 是唯一 V4 队列**（占 meta 36%）：须报告"仅 V4"与"仅中国队列"两组敏感性结果。

**已排除的候选**（避免重复排查）：

| Accession | 排除原因 |
|---|---|
| PRJNA984461（SILCODE，海南） | 127 run 但无逐样本诊断标签 |
| PRJNA1174882（温州） | ENA 仅受试者编号 1–64，无分组 |
| PRJNA554827 | 不是 16S，是 BER/APOE 靶向基因 panel |
| PRJNA1243403 | 口腔/唾液，非肠道 |
| PRJNA1129202（Arizona 脑组织） | 非肠道，51% run 以宿主线粒体为主 |

### 3.3 参考库与外部数据

- **SILVA 138.1 SSU NR99**：`data/public/ref/SILVA_138.1_SSURef_NR99_tax_silva.fasta.gz`（197 MB）→ `20_silva_reformat.py` → `silva_138.1_dada2_train.fa.gz`（438,185 条，7 级）。
- 压缩库（规则 B，投产用）：`silva_138.1_dada2_train_compressB.fa.gz`（44,041 条，实测峰值 6.9 GB）；区域裁剪库 `..._V3V4.fa.gz`、`..._V4.fa.gz`；规则 A 压缩库 `..._compressA.fa.gz`；DECIPHER 预训练 `data/public/ref/decipher_pretrained/SILVA_SSU_r138_2_2024.RData`（只到属）。
- **MR 输入**：`data/mr/MiBioGen_TopHits_p0.001.txt`（暴露）、`data/mr/GCST90027158_AD_h.tsv.gz`（Bellenguez 2022 AD 结局）、`data/mr/MBG.allHits.p1e4.txt`。
- **WGS（未做）**：PRJDB41743（= PRJCA050978，广西医科大学，广西+江苏粪便鸟枪法 WGS，131 run）→ 仅取若干样本做广西人群种水平存在性核查（全量 1.3 TB 不下载）；PRJNA904419（海南百岁老人 WGS，75 run）作长寿端种水平验证。
- 原始 fastq：`data/public/raw/<accession>/`（数 GB，未入 git）。

### 3.4 本地磁盘现状（2026-12-31）

- `D:\AD_brain_gut_project\data` 约 5.2 GB；`results` 约 2.0 GB；D 盘 325 GB 已用 291 GB（90%，余 35 GB）。
- 仓库入 git 约 59 MB / 272 文件（>100 MB 单文件被 .gitignore 排除）。
- `D:\ad脑肠轴` 为空目录；`D:\AD_brain_gut_data` 是 GMLP 论文附件与 raw。


---

## 4. 已完成的管线与结果（全部已跑通）

### 4.1 广西长寿端（GMLP）

**方法**：0.5×最小非零值零替换 → CLR → Mann-Whitney U + Cliff's delta + Hedges' g + BH-FDR；并做性别/BMI/高血压校正 OLS（不校正年龄，避免与分组共线）；健康状况分层（H/LH/F/NS）稳健性检验。

| 结果 | 数值 | 结果表 |
|---|---|---|
| 过丰度/流行度过滤的属 | 155 个（>10% 检出且均丰度 >1e-4） | `gmlp_genus_stats_harmonized.tsv` |
| 百岁 vs 66–85 显著 | 100 个属 FDR<0.05（148 属中）；协变量校正后 95 个（155 属中） | 同上 |
| 方向分型（harmonized，148 属） | 百岁特异性富集 15 / 年轻态保留 24 / 百岁耗竭 43 / 类衰老耗竭 18 / 不显著 48 | `gmlp_signature_summary_harmonized.tsv` |
| 随访（纵向） | 45 对配对、151 属；4 属 FDR 显著；方向 81 升 / 70 降；"保留趋势"一致性 Fisher OR=4.55, p=0.0024 | `gmlp_longitudinal_summary.tsv` |
| 种水平可分析 | 997 样本 × 936 种 → 仅 156 个通过，其中真双名 44 个（归一化：410 真双名 / 37 group / 1114 仅到属 / 77 未定） | `gmlp_species_stats.tsv` |
| 种水平稳健性 | 显著种 104/119（87%）分层方向一致；种级 vs 属级方向一致率 80.6% | `gmlp_species_genus_consistency.tsv` |

- 百岁富集（含年轻态）：Odoribacter、Butyricimonas、Alistipes、Intestinibacter、Parabacteroides、Desulfovibrio、Eisenbergiella、Cloacibacillus、[Clostridium] innocuum group、Ruminococcaceae UCG-004、Bilophila、Sutterella、Turicibacter、Marvinbryantia、Terrisporobacter 等。
- 百岁耗竭：Faecalibacterium、Agathobacter、Fusicatenibacter、Erysipelotrichaceae UCG-003、Ruminococcaceae UCG-013/014、Subdoligranulum、Coprococcus 2、Veillonella、Prevotella、Bifidobacterium 等（Faecalibacterium 在百岁降低与"益生菌常识"相反，但与原文一致，解释须谨慎）。
- 种水平 U 型：Parabacteroides sp.、Intestinibacter sp.、Butyricimonas sp.、Oscillibacter sp.、Odoribacter sp.、Turicibacter sp.、Sutterella sp.、Bilophila sp.、Alistipes sp.、**Bacteroides uniformis**。
- 百岁特异性富集种：Bacteroides fragilis（+2.63 CLR，FDR 1.3e-4）、Clostridium perfringens（+1.87）、Eisenbergiella sp.、Clostridium innocuum group、Eubacterium brachy group —— 方向反直觉，可能为菌株特异性，**不能**仅凭 16S 下结论。

### 4.2 AD 疾病端（DADA2 + 压缩库规则 B + set.seed(42)）

| 队列 | 样本 | ASV | 区域 | 属注释率 | 单队列 FDR<0.05 属数 |
|---|---|---|---|---|---|
| PRJEB86129 | 102 | 3,866 | V4 | 100% | 0 / 153 |
| PRJNA1090543 | 78 | 11,321 | V3–V4 | 100% | 18 / 94（另两队列不复现） |
| PRJNA1471705 | 35 | 8,646 | V3–V4 | 100% | 0 / 125 |

- **跨队列随机效应 meta（属水平）**：121 个属进入 meta（≥2 队列）；**0 个过 FDR<0.05**，最小 FDR 0.1975，中位 I² = 0%。→ `ad_meta_genus.tsv`、`ad_meta_summary.tsv`
- **种水平 meta**：152 个种；**0 个过 FDR**。→ `ad_meta_species.tsv`、`ad_meta_species_summary.tsv`
- AD 端属名 364 个中 262 个（72.0%）与 GMLP 匹配。
- 参考库种级上限实测：L1（第 7 级非空）82.0%；**L2（恰好两个词且非占位词）= 24.2%（论文用此口径）**；L3 18.6%（过严）。

### 4.3 两端交集（属水平 + 种水平）

| 指标 | 属水平 | 种水平 |
|---|---|---|
| 两端匹配 | 148 × 121 → **86** | 156 × 152 → **69**（真双名 17 + 属内残差 52） |
| 候选保护 | **12** | 5（真双名 2：Bacteroides uniformis、B. thetaiotaomicron） |
| 候选风险 | **12** | 16（真双名 6：Bifidobacterium dentium、B. longum、Akkermansia muciniphila、Lactobacillus gasseri、Streptococcus anginosus、Eubacterium limosum） |
| Fisher 富集 | OR = 0.80，**p = 0.653（不显著）** | OR = 1.5，p = 1.0 |

结果表：`candidates_protective.tsv`、`candidates_risk.tsv`、`candidates_protective_species.tsv`、`candidates_risk_species.tsv`、`intersect_summary.tsv`、`intersect_species_summary.tsv`、`intersect_quadrant.tsv`、`species_quadrant.tsv`。

**⚠️ 候选表是假设生成清单，不是发现**：候选按「长寿端显著 × AD 端方向一致」筛出；评分里 AD 侧显著加成都取不到（AD 侧无 FDR 显著项），排序实际由长寿端 z 值主导。

### 4.4 孟德尔随机化（MR）

- MiBioGen 211 taxa 全部有工具变量，**198 个可检验**（123 个属），2,136 个 SNP–taxon 对，中位 F = 21.55（>10）。
- 方法：IVW + MR-Egger + weighted median + weighted mode + LOO；MR-Egger 截距作多效性门禁。
- **FDR 后 0 个显著**。→ `results/mr/mr_summary.tsv`、`mr_all_taxa.tsv`、`mr_harmonised.tsv`
- MR × 长寿端整合：86 个 MR taxa 映射到 GMLP；6 个名义显著；**3 个"干净一致"**：`Intestinimonas`（百岁特异性富集，IVW OR 0.930，p=0.024，Egger p=0.41）、`[Clostridium] innocuum group`（0.941，p=0.032，Egger p=0.75）、`Bacteroides`（0.895，p=0.045，Egger p=0.97）；1 个多效性标记 `Eggerthella`（Egger p=0.038，不可用）。整体 Fisher OR = 1.65，p = 0.44（不显著）。→ `mr_longevity_integration.tsv` / `_summary.tsv`

### 4.5 图件、报告、申报书

- 图：`results/figures/` — fig0_technical_route（技术路线）、Fig1A 年轻态保留箱线图 / Fig1B 效应象限 / Fig1C 年龄轨迹、fig1–fig7（gmlp signature、age trajectory、AD volcano、AD forest、quadrant、meta heterogeneity、MR forest），含 png +（部分）pdf。
- 中文报告：`results/report/REPORT_zh.md`（2026-10-25，`50_report.py` 自动生成，重跑后可刷新）。
- 申报书：`results/项目申报书_广西AD脑肠轴_20261025.docx`（+ 同名 `.txt`、旧版 `项目申报书.docx`）；参考文献逐条经 Europe PMC/Crossref 核验（`scripts/scratch/verify_refs*.py`、`refs_verified.tsv`）。


---

## 5. 候选清单与 10-26 的筛选结论

### 5.1 属水平候选表（数字来自结果表）

**候选保护菌（12 属）**：Odoribacter（FDR 3.0e-22）、Alistipes、Bacteroides、Butyricimonas、Parabacteroides（4.5e-16）、Intestinibacter、Parasutterella、Turicibacter、Clostridium sensu stricto 1、Terrisporobacter、Barnesiella、Romboutsia。
**候选风险菌（12 属）**：CAG-56、Holdemanella、[Eubacterium] nodatum group、Solobacterium、Streptococcus、Megasphaera、[Ruminococcus] gauvreauii group、Lachnospiraceae FCS020 group、Bifidobacterium、Faecalitalea、Flavonifractor、Sellimonas。

### 5.2 分类学核验（2026-10-26，`results/tables/candidate_taxonomy_check.tsv`，45 条 = 24 属 + 21 种，两源核验：UniProt taxonomy + ENA any-name，走 NCBI taxid 体系）

- **24 个属候选里 5 个（21%）没有有效发表的名字**：
  - `CAG-56`：共丰度组基因组 bin，UniProt 指向 `Firmicutes bacterium CAG:56`（taxid 1263031，连科都没定）→ 只能当序列 bin。
  - `Lachnospiraceae FCS020 group`、`GCA-900066575`：纯占位名，GTDB/LPSN 均无。
  - `Clostridium sensu stricto 1`：SILVA 受限分支，无对应 taxon，只能按组处理。
  - `[Eubacterium] nodatum group`：核心种 `Eubacterium nodatum` 是有效名但 Risk group 2 / 人源病原；垃圾桶属，属名无系统发育意义。
- 另有 `[Ruminococcus] gauvreauii group`：种为有效名但 GTDB 归 `Ruminococcus_G`；"已改名 Blautia gauvreauii" 不成立（Europe PMC hitCount=0）。
- 19 个属可干净落到 taxid（Odoribacter 283168、Alistipes 239759、Bacteroides 816、Butyricimonas 574697、Parabacteroides 375288、Intestinibacter 1505657、Parasutterella 577310、Turicibacter 191303、Terrisporobacter 1505652、Barnesiella 397864、Romboutsia 1501226、Holdemanella 1573535、Solobacterium 123375、Streptococcus 1301、Megasphaera 906、Bifidobacterium 1678、Faecalitalea 1573534、Flavonifractor 946234、Sellimonas 1769710）。
- 21 个种候选只有 8 个真双名（Bacteroides uniformis 820、B. thetaiotaomicron 818、Bifidobacterium dentium 1689、B. longum 216816、Akkermansia muciniphila 239935、Lactobacillus gasseri 1596、Streptococcus anginosus 1328、Eubacterium limosum 1736）。

### 5.3 检出地板（风险清单的结构性弱点）

自家数据（`gmlp_genus_stats_harmonized.tsv`）：风险候选 mean_relab 普遍 1.7e-4 ~ 1.3e-3（0.017%–0.13%），prevalence 19%–43%。例：Solobacterium 19.4% / 1.7e-4；Sellimonas 21.1%；Faecalitalea 28.3%；Megasphaera 29.7%；Gemella 35.6%；Holdemanella 42.1%；Akkermansia 43.2%（FDR 0.094 不显著）。对照保护候选：Romboutsia 89.4%、Odoribacter 68.6%（FDR 3.0e-22）、Intestinibacter 61.8%、Turicibacter 59.9%。→ 低检出属的"百岁显著降低"由少数样本驱动，只能当假设。（全部 148 属中 85 个 prevalence <50%，"低检出"本身不异常；异常的是"低检出 + 被当靶点"。）

### 5.4 10-26 两个方向的冲突（组会需主动交代）

| 冲突 | 证据 | 处理 |
|---|---|---|
| Parabacteroides / Butyricimonas 方向相反 | 广西巴马 2015（J Microbiol Biotechnol 2015;25(8):1195-1204）报告两者在百岁**更少**；本项目数据为百岁富集（Parabacteroides +1.381 / FDR 4.5e-16；Butyricimonas +2.287 / FDR 1.9e-17） | 队列间矛盾，不是算错；是"广西长寿菌群结论未收敛"的证据 |
| 高变区检出偏倚 | `genus_relab.tsv` 中位属检出率：V4 队列 49.0% vs V3–V4 队列 17.8%，173 个共有属差 **2.8 倍**；6 个候选 ≥3 倍落差，10 个 <1.5 倍 | 分"区域稳健/区域敏感"两组；可实测修正（方案 A：V3–V4 读长裁到 V4 区间重跑） |

- 已撤回的假设：风险候选更受区域偏倚影响 → Mann-Whitney U=66.0，z=−0.35，p=0.729，不成立。

### 5.5 10-26 立论改写与候选收敛

**立论（组会备忘 §2）**：Fan KC 等（Alzheimers Res Ther 2025;17(1):122，doi:10.1186/s13195-025-01769-9）原文称"species within the same genera … showed opposing effects … **Our findings challenge genus-level microbiome analyses, revealing species-specific modulators of AD pathology**"。→ 建议一句话立论：
> 现有 AD–菌群关联研究以属水平为主，而属水平关联跨队列不可重复；本项目用统一流程重处理 3 个 AD 队列（215 例）复现这一不可重复性，并量化高变区选择与检出地板两个可测量贡献。

**候选收敛**（判据 = 分类学可命名 × 长寿端 FDR<1e-5 × 双校正后存活 × AD 端检出落差小 × 文献空白）：
- 🥇 **Odoribacter**（O. splanchnicus）：机制最厚（GDP-L-岩藻糖→eIF4E→ABCB1，Nat Commun 2025;16:10665；口服活菌降琥珀酸 Microbiome 2022;10:135；LCA→NETs Adv Sci 2025；胞外囊泡抗炎 Mol Med 2025）；AD 侧严格检索仅 1 条相关性人群研究，零动物实验/临床试验；广西长寿家系有锚点（Gut Microbes 2022;14:2107288）。
- 🥈 **Intestinibacter**（I. bartlettii）：Mol Psychiatry 2024;29:3064-3075（"Future cognitive decline associated with … lower relative abundance of Intestinibacter"）；Gut Microbes 2026;18:2689610 已做无菌鼠单定植（可复用）；IAA→AhR→CLDN10 通路刚被广西科学院验证（iMeta 2026;5:e70134）。
- 🥉 **Barnesiella**（B. intestinihominis）：Framingham（Sci Rep 2023;13:13622）；Gut Microbes 2023;15:2282796 有七菌定植范式；长寿侧严格 0 条。
- **明确别碰**：Bacteroides（B. thetaiotaomicron 单定植测 AD 表型已做，Microbiol Spectr 2026;14:e0074425；B. fragilis 加重 Aβ 斑块，Nat Commun 2024;15:3872）、Alistipes（广西大学组 Nutrients 2023;15(7):1609 已发）、Parabacteroides、Parasutterella（Gut 2026;75:920-936 无菌鼠单定植证明其经 NETosis 加重结肠炎）、Terrisporobacter。
- **Parabacteroides 方向问题**：Cox TO 等，Nature 2026;652:442-450（doi:10.1038/s41586-026-10191-6）证明产中链脂肪酸的 **Parabacteroides goldsteinii** 经 GPR84 驱动年龄相关认知下降（噬菌体 + 遗传手段）。钉住的是**种**不是属；本项目 Parabacteroides 为百岁富集（+1.381，FDR 4.5e-16）——两件事同时成立，恰好证明属内种间异质性，**不要**写成"Parabacteroides 不行"。
- **风险菌 12 候选无一通过筛选**：三类问题（名字落不到 taxon / 检出在地板上 / 属级证据自相矛盾：Bifidobacterium 唯一正面 MR 自相矛盾且反向证据存在；Akkermansia FDR 0.094 不显著；Lactobacillus gasseri 直接文献全部指向保护）。有真实病原学支持可作"口腔—脑轴/机会感染"切点的：Megasphaera、Streptococcus anginosus、Solobacterium、Flavonifractor、Gemella、Eubacterium nodatum（但都在检出地板上）。
- **广西科学院定位**：GMLP（Nature Aging 2023）与 iMeta 2026;5(3):e70134（Pang SF、Luo WF 等，C. scindens 经 AMIE/ALDH 从色氨酸产 IAA→AhR→CLDN10 修复老龄鼠肠屏障）同一批人；iMeta 摘要未写明队列地点，不能断言同一队列；**C. scindens 属 Clostridium cluster XIVa ≠ 候选里的 "Clostridium sensu stricto 1"，不构成候选菌证据**。另广西大学组（Nutrients 2023;15(7):1609）已发 Alistipes/Bacteroides 等核心长寿属。结论：切入点定位为"**补他们没做的三个空白属**"，不是做他们做过的。
- 局限如实说明：文献结论基于 Europe PMC 摘要未读全文；hitCount 为字段限定；未覆盖 Scopus/WoS 独有文献；当时本机 NCBI 全线不可达（分类学走 UniProt taxonomy + ENA，权威名走 LPSN + GTDB）；两处阴性未做阳性化修饰；建议措辞为"公共文献库中未见报道"。

### 5.6 10-26 推荐的两个切入点

- **方案 A（方法学，可实测）**：同一批 V3–V4 样本，把读长计算裁剪到 V4 区间后重跑，检验 6 个高落差属的检出率是否升到 V4 队列水平。现成资产：`data/public/ref/silva_138.1_dada2_train_V3V4.fa.gz`、`..._V4.fa.gz`、原始数据、`scripts/python/32_trim_ref_region.py`。特点：假说可证伪；约 3 小时/队列（缓存可命中部分步骤）。**尚未开始。**
- **方案 B（方法学综述）**：题"16S 高变区选择与检出地板如何影响菌群—疾病关联的可重复性"；素材 = 0/121 FDR、0/198 MR、Fisher OR 0.80/p=0.65、2.8 倍区域落差、属内种间方向相反、风险清单在地板上、Bifidobacterium 属级合并问题。适合一年期大创、不需湿实验经费；工作量在写作。
- **推荐**：大创主体 = **A + B 一起做**（A 提供原创数据，B 提供框架）；申报书生物信息学主体不需推翻，只需把"找保护菌"改为"量化属水平关联不可重复的原因"。**组会讲的"深入研究方向" = Odoribacter / Intestinibacter 湿实验**，作为后续课题（研究生阶段/下一个基金），不是大创交付内容。


---

## 6. 未完成与待办（截至 2026-12-31）

### 6.1 git 状态（未提交改动，10-26）

```
 M results/tables/gmlp_genus_stats.tsv            (仅补了表头第一格 "genus"，rename_axis)
 M results/tables/gmlp_genus_stats_harmonized.tsv (同上)
 M scripts/python/02_gmlp_differential.py         (rename_axis("genus")，避免无名索引表头)
?? docs/GROUP_MEETING_ANGLE_2026-10-26.md
?? results/tables/candidate_taxonomy_check.tsv
?? scripts/scratch/check_taxonomy.py
```

### 6.2 PROGRESS 报告 §8 未完成项

1. 实测 AD 端种水平真实分辨率并写入局限（参考库侧已测得 L2 24.2%，尚待落文）。
2. 补"V3–V4 库 vs V4 库"等价性对照（用 96 号框架 `96_ref_holdout_validate.R`）。
3. 低价补跑 IdTaxa 冒烟测试（~300 ASV），取得 `strand="top"` vs `"both"` 对比，确认 `idtaxa_to_matrix()` 逐秩覆盖率非零。
4. 补 **MCI 趋势分析**（仅 PRJNA1471705，12 例 MCI 现被丢弃；Jonckheere-Terpstra 或 MCI=0.5 有序编码；成本低、增益大）。
5. Phase 4b：广西 WGS（PRJDB41743）与海南百岁 WGS（PRJNA904419）的候选菌种存在性核查。
6. Phase 6：整合 + 代谢/通路机制假设 + 论文草稿（严格执行 §8 措辞纪律）。
7. 写方法学条目清单（PROGRESS §8 第 11 条，已积累齐全：参考库内存模型随多样性而非条数；撤回"精确"说法；L1/L2/L3 口径；`minBoot=50`/`tryRC=TRUE`；规则 A/B；DECIPHER 训练集只到属；PRJNA1471705 31.5% 保留率；`assignTaxonomy` 不可逐字节重复 + 种子量化效果 8.43%→1.27% 序列；PRJNA1028813 移出依据）。
8. **方案 A 裁剪重跑去噪（10-26 新提）**：尚未开始。
9. **申报书按 10-26 立论改写**：尚未做（现为 10-25 版）。
10. 组会备忘 §8 自列局限（Europe PMC 摘要、NCBI 不可达等）需随文披露。

### 6.3 可选扩展（低优先级）

- PRJNA1090543 的 ITS 半边（家族性 AD 39 vs 家族性对照 39）另做 AD 肠道**真菌组**分析（需 UNITE 参考库；该队列 Phred 恒 Q30，须 `USE_QUALS=FALSE`）。
- 敏感性分析：仅 V4、仅中国队列、剔除 PRJNA1471705。


---

## 7. 环境、运行与复现

- **环境**：Windows 11，R 4.3.3，Python 3，12 核 / 15.2 GB 内存（空闲常驻 2.5–2.7 GB，并发上限 1–2 个队列）；D 盘余 35 GB（90% 已用）。
- **网络（10 月实测）**：NCBI 全站不可达；EBI-ENA、Europe PMC、NGDC 可用；Zenodo、frontiersin.org 不可达；GitHub 直连不通（可用 gitclone.com 镜像、阿里云 PyPI 源）。
- **脚本顺序**（跑错会**静默产出空表**，交集脚本要求显式报错）：

```
长寿端                               AD 端
01_gmlp_prepare                      10_ena_fetch → 11_parallel_download
02_gmlp_differential                 21_build_manifests
04_gmlp_longitudinal                 22_dada2_denoise.R  ← 全流程唯一重计算瓶颈（分类注释）
05_gmlp_harmonize                    23_ad_differential
15_gmlp_species_prepare              24_ad_meta          ← 可 --cohorts/--min-cohorts 敏感性
16_gmlp_species_differential         26_species_level    ← 需 22 产出 asv_table/taxonomy
        │                            27_asv_qc / 28_amplicon_type_qc
        └──────────────┬──────────────┘
        25_intersect_candidates   (属水平，需 gmlp_genus_stats_harmonized + ad_meta_genus)
        29_intersect_species      (种水平，须在 25 之后跑)
        30_mr → 31_mr_integrate   (独立，不依赖 AD 端)
        40_figures → 50_report
```

- **若只复现统计与图件**：`results/asv/*/.cache_*` 与各队列 `*.tsv` 都在库里，从 `23_ad_differential.py` 起跑，无需重跑去噪。
- **重跑单队列**：`Rscript scripts/R/22_dada2_denoise.R <ACCESSION> --threads 6 --min-ram 6`；内存看门狗 `bash scripts/guard_oom.sh <命令匹配串> [阈值MB=1200] [轮询秒=10]` 是**必需**的（不是可选）。串行调 `bash scripts/bash/run_taxB_all.sh`（3 核心队列，入场门槛 8,800 MB）。
- **命令模式**：脚本以 `python -I` 运行（`-I` 连带 `-P`，不把脚本目录加 sys.path），`_taxon_names.py` 靠显式路径 importlib 加载；改动命名规则后**必须同时重跑 15 与 26**，否则 29 交集静默变小。
- **关键方法学实测（避免重复踩坑）**：
  - `assignTaxonomy` 载入完整 SILVA NR99（438,185 条）在本机**物理不可行**（约需 40 GB，是 15.2 GB 的 2.6 倍），不是调参问题；内存随**不同 k-mer 数（分类多样性）**而非条数增长。已选路线 = 压缩库**规则 B**（44,041 条，峰值 6.9 GB，留出验证胜出）。
  - `set.seed(42)` 已进 `fp_tax` 指纹（种子效应：不设种子 8.43% 查询 / 设种子 1.27%；交付批次 0.94% 序列 / 0.153% 格）；**不要**为可重复性降到 1 线程（1 线程与 4 线程残留抖动同量）；**不宣称**逐字节可重复。
  - 恒定质量队列（PRJNA1090543 与 PRJNA1028813）须 `USE_QUALS=FALSE`；`22_dada2_denoise.R` 的 `detect_flat_qual()` 会自动探测（指纹含 `USE_QUALS`，缓存自动失效）。副作用：`maxEE/truncQ` 失效，须写进 Methods。
  - 缓存会造出第二条代码路径（`object 'ddF' not found` 曾只在缓存命中时出现）；队列在跑时**绝不能**改 `scripts/R/*.R`。
  - PROGRESS §6 有 11 条"静默出错"陷阱与对策（看门狗重复启动、自匹配陷阱、监控脚本自伤等），接手时值得通读。


---

## 8. 措辞纪律 / 红线（写论文、答辩、申报书前必读）

1. **两处阴性如实报告**：AD 属水平 meta 0/121 过 FDR、MR 0/198 过 FDR；候选表只是**假设生成清单**（hypothesis-generating），不能写成"发现"；Fisher 检验不支持长寿保护签名在 AD 中富集（OR 0.80, p=0.653）。
2. **3 个 MR 一致属**（Intestinimonas、[Clostridium] innocuum group、Bacteroides）只能称"长寿锚点与 MR 因果方向一致"，**不得**称益生菌/保护菌；都是属水平证据，种水平归属未定；MR 用欧洲人群 GWAS，外推到广西/东亚有局限。
3. **无广西 AD 队列** → 不能支持"广西 AD 特有益生菌"；只能说"广西长寿相关且与 AD 方向一致"；建议措辞"公共文献库中未见报道"。
4. **结论强度分级**：强 = 真双名 + 两端一致 + 分层稳健 + FDR<0.05（例 Bacteroides uniformis 年轻态保留）；中 = `<属> sp.` 级别 + 分层稳健（Odoribacter sp.、Bilophila sp.）；弱（仅线索）= 真双名但属级方向相反或仅单侧显著（B. fragilis、C. perfringens，需 WGS/MR 支持）；不可用 = 多效性门禁不通过（Eggerthella）。
5. V4（PRJEB86129，占 meta 36%）与 V3–V4 混跑 → 须报告"仅 V4"与"仅中国队列"敏感性结果。
6. PRJNA1471705 数据质量异常（嵌合体 93%、reads 保留 31.5%）须写进局限并做剔除敏感性。
7. PRJNA1090543 只有 39 vs 39 细菌 16S 可用（另一半是真菌 ITS）；扩增子类型/区域以 reads 证据为准，不信 ENA 元数据。
8. GMLP 种表行和中位 0.46（LEfSe 子集）→ 不能与 AD 端相对丰度比大小，只能比方向与效应量。
9. 种水平 AD 端上限由参考库决定（L2 = 24.2%，口径须写进 Methods）；GMLP 可分析真双名仅 44 个。
10. 10-26 新立论（"属水平关联不可重复 + 量化技术原因"）有独立文献背书（Fan 2025），是项目的立论重心，不是自我开脱；组会上主动摆出。
11. **文献引用未读全文**（Europe PMC 摘要 + 字段限定 hitCount），未覆盖 Scopus/WoS；分类学走 UniProt taxonomy + ENA（当时 NCBI 不可达），权威名走 LPSN + GTDB。
12. 风险候选的"低检出"问题：prevalence 19–43%、mean_relab 1.7e-4–1.3e-3，只能当假设或从"口腔—脑轴/机会感染"切入，不能从"菌群丰度"角度。
13. Parabacteroides 不能写成"不行"（Nature 2026 钉的是 P. goldsteinii 种 + 产中链脂肪酸表型；本项目数据该属百岁富集）；广西科学院 iMeta 2026 的 C. scindens ≠ 候选的 "Clostridium sensu stricto 1"。
14. 不宣称 DADA2 分类注释逐字节可重复（已量化抖动并固定种子）。


---

## 9. 文件索引

### 9.1 文档（`docs/`）

| 文件 | 大小 | 内容 |
|---|---|---|
| `docs/PROGRESS_REPORT_2026-10-22.md` | 108 KB | 阶段性进展报告（10-23/10-25 更新）：数据、结果、在跑状态、方法学附录（11 条陷阱）、§8 下一步、§4.6 大量实测记录 |
| `docs/ANALYSIS_PLAN.md` | 64 KB | 研究方案（科学问题、队列核验、Phase 1–6、统计纪律、脚本顺序、关键信号、待定/风险） |
| `docs/GROUP_MEETING_ANGLE_2026-10-26.md` | 18 KB | 最新方向：立论改写、分类学核验、检出地板、候选收敛到 2 属、方案 A/B、文献冲突、局限 |
| `docs/PROJECT_HANDBOOK_2026-12-31.md` | 本册 | 交接用速查 |

### 9.2 脚本（`scripts/`）

- `scripts/python/` 34 个：`01_gmlp_prepare`、`02_gmlp_differential`、`04_gmlp_longitudinal`、`05_gmlp_harmonize`、`10_ena_fetch`、`11_parallel_download`、`15_gmlp_species_prepare`、`16_gmlp_species_differential`、`20_silva_reformat`、`21_build_manifests`、`23_ad_differential`、`24_ad_meta`、`25_intersect_candidates`、`26_species_level`、`27_asv_qc`、`28_amplicon_type_qc`、`29_intersect_species`、`30_mr`、`31_mr_integrate`、`32_trim_ref_region`、`33_ref_compress_feasibility`、`34_fetch_decipher_trainingset`、`35_build_compressed_ref`、`36_build_compressed_ref_B`、`37_diag_dup_seq`、`38_diag_species_membership`、`39_watch_mem`、`40_figures`、`41_watch_session`、`50_report`、`60_tech_route_fig`、`_dbg_qual`、`_taxon_names`
- `scripts/R/`：`00_install_R_packages`、`22_dada2_denoise`（DADA2 驱动，阶段缓存 + 内存闸 + 峰值锁 + `set.seed(42)`）、`90–103` 参考库/内存/种子/线程确定性实测脚本（`96_ref_holdout_validate` 规则 A/B 留出验证、`100_tax_determinism`、`101_inspect_jitter`、`102_thread_determinism`、`103_compare_seed_effect`）、`lib_idtaxa.R`
- `scripts/scratch/`：申报书生成与质检（`gen_proposal.py`、`qa_proposal.py`、`dump_docx*.py`、`verify_refs*.py`、`check_taxonomy.py`）
- `scripts/bash/`、`scripts/run_queue.sh`、`guard_oom.sh`、`start_watchdog.sh`、`stop_watchdog.sh`、`queue_status.sh`、`watch_*.sh`

### 9.3 结果（`results/`）

- `results/tables/`：全部统计表（47 个）；要点：`gmlp_genus_stats*.tsv`、`gmlp_signature_summary*.tsv`、`gmlp_species_stats.tsv`、`gmlp_longitudinal_*.tsv`、`ad_PRJ*_genus_stats.tsv`、`ad_meta_genus.tsv`、`ad_meta_summary.tsv`、`ad_meta_species*.tsv`、`ad_summary.tsv`、`asv_qc_summary.tsv`、`intersect_*.tsv`、`species_*.tsv`、`candidates_protective.tsv`、`candidates_risk.tsv`、`candidates_*_species.tsv`、`candidate_taxonomy_check.tsv`、`mr_longevity_integration*.tsv`、`amplicon_type_per_run.tsv`、`amplicon_type_summary.tsv`、`ena_run_meta.tsv`、`genus_name_overlap_summary.tsv`
- `results/mr/`：`mr_summary.tsv`、`mr_all_taxa.tsv`、`mr_harmonised.tsv`
- `results/asv/<accession>/`：DADA2 结果（asv_table / taxonomy / genus_relab / read_tracking）+ `.cache_*` 缓存（重跑直接命中）
- `results/figures/`：fig0–fig7 + Fig1A/1B/1C（png/pdf）
- `results/report/REPORT_zh.md`：中文报告（2026-10-25，50_report.py 生成）
- `results/项目申报书_广西AD脑肠轴_20261025.docx`（+ `.txt`、`项目申报书.docx`）、`qa_report.txt`
- `results/logs/`：运行日志
- `data/`：见 §3；`metadata/gmlp_metadata.tsv`；`refs/skill_zLanqing/`（学术写作技能包）

### 9.4 交接时点的"待确认"事实

- 组会备忘（10-26）是用户自己的组会准备材料；其假设的引用文献为 10-26 当天 Europe PMC 查得，未读全文。
- 申报书 10-25 版是旧立论版本，与 10-26 新立论存在措辞差（"找保护菌" vs "量化不可重复原因"）。
- `D:\AD_brain_gut_data` 下的 `新建文件夹` 与其他附件未逐一核对；`D:\ad脑肠轴` 为空。


---

## 10. 下一步建议（按优先级，供接手 AI 判断）

1. 先问清用户意图：是继续做大创交付（方案 A/B），还是要汇报材料（PPT/报告），还是补分析（MCI 趋势、敏感性分析）。
2. 若继续项目：先提交 git（10-26 的 3 项改动 + 本册），再按 §6.2 排期；方案 A 前先确认原始 fastq 是否仍在 `data/public/raw/`（5.2 GB）及 D 盘余量。
3. 任何对外文本（申报书、报告、PPT）先过 §8 红线。
4. 重跑任何一步前确认依赖顺序（§7），并保留 `results/asv/*/.cache_*` 与 `results/tables/` 的当前版本（可先提交 git）。
