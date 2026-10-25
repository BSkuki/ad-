# 广西 AD–脑肠轴 地域性菌群分析 · 研究方案

版本 v1.0 ｜ 2026-10-22 ｜ 项目目录 `D:\AD_brain_gut_project`

## 1. 科学问题

在广西这一"长寿带 + 地域性饮食/宿主遗传"背景下，寻找**同时具备三重属性**的肠道菌：
1. 在广西百岁老人（GMLP 队列）中富集，且呈现"年轻态"特征；
2. 在阿尔茨海默病（AD）人群中耗竭（或反向：长寿耗竭 / AD 富集 = 风险菌）；
3. 与 AD 存在**因果证据**（孟德尔随机化 MR）而非仅相关。

最终产出"广西长寿相关保护性候选菌"清单，为后续湿实验（菌株分离、定植、FMT、代谢物干预）提供靶点。

## 2. 数据资产

| 数据集 | 内容 | 角色 | 状态 |
|---|---|---|---|
| GMLP（广西长寿，Nature Aging 2023） | 1575 人 16S，**属水平 736 属 + 种水平 1576 种**（种水平取自作者 LEfSe 输入表，见 §2.2 说明）+ 元数据（年龄/性别/BMI/血压/饮酒/饮茶），含 297 位百岁老人、1.5 年随访 | 地域锚点 / 保护性极端表型 | **本地已有**：`data/gmlp/gmlp_genus_relab.tsv`（属）、`data/gmlp/gmlp_species_relab.tsv`（种） |

### 2.1 AD 疾病端队列（已逐条核验标签 + 逐 run 核验扩增子类型，2026-10-22）

所有标签均从 ENA `library_name` / `sample_title` / sample XML 属性读取，并与原文交叉核对，
**没有一个是靠样本编号推测的**。四个肠道队列全部重新跑同一条 DADA2 + SILVA 138.1 流程，
因此属标签天然可比，不需要跨分类体系对名。

**扩增子类型与高变区的判定方法（重要）**：ENA 对扩增子项目只记录
`AMPLICON / METAGENOMIC / PCR`，**不记录目标基因**，也无法从 `library_strategy` 区分
16S 与 ITS。故本研究一律**按 reads 序列本身判定**：取每个 run 的 R1 前 150 条 reads，
在开头做引物/保守区子串匹配，并按**位置**反推高变区
（脚本 `scripts/python/28_amplicon_type_qc.py`，结果 `results/tables/amplicon_type_per_run.tsv`）。

> 高变区必须**按位置**判，不能按"是否出现"判：`GTGCCAGCAGCCGCGGTAA`（515F）是**保守区
> 序列**，V3–V4 扩增子（341F/805R，~460 bp）的第 30 bp 处同样含有它。故规则是看读
> **开头 60 bp** 落在 V3 侧（`GGGGAATATTGCACAATGG` 等）还是 V4 侧
> （V4 框 `GTTATCCGGA` / V4 核心 `GGGCGTAAAG`）。实测判别力：V4 队列 V3=0.00/V4=0.98，
> V3–V4 队列 V3=0.65~0.98/V4=0.00，完全分离。

| Accession | 队列 / 地区 | 分 16S 组（核验后） | 16S 区域 | 测序布局 | 文献 | 是否核心 |
|---|---|---|---|---|---|---|
| **PRJEB86129** | 波多黎各大学 | **51 AD vs 51 对照**（102/102 run 均为 16S；仅取 feces 子集，剔 saliva） | **V4** | SINGLE, MiSeq | PMID 40764790 | ✅ |
| ~~PRJNA1028813~~ | Astana，哈萨克斯坦 | **41 AD vs 42 对照**（83/83 run 均为 16S） | **V3–V4** | SINGLE, HiSeq 1500 | PMID 39346576 | ⚠️ **移出核心**（见下） |
| **PRJNA1090543** | 浙江大学，中国 | **39 AD vs 39 对照**（156 run 中**仅 78 个是 16S**；见下方说明） | **V3–V4** | PAIRED, MiSeq | — | ✅ |
| **PRJNA1471705** | 丽水学院，浙江，中国 | **12 AD / 12 MCI / 11 对照**（35/35 run 均为 16S） | **V3–V4** | PAIRED, NovaSeq 6000 | 新投稿 | ✅ |
| PRJNA1129202 | 美国 Arizona | **脑组织**，非肠道：94 run 中仅 36 个含 16S（宿主线粒体占 51%，10 个无法归类） | 24 未定 / 12 V4 | PAIRED, MiSeq | PMID 39061418 | ❌ 非肠道 |

**合计肠道样本 286 例：143 AD vs 143 对照（+12 MCI）**，组间完全均衡。

> ### ⚠️ 2026-10-25 范围修订：核心改为 **3 个队列 / 215 例（102 AD vs 101 对照，+12 MCI）**
>
> **PRJNA1028813 移出核心分析**（用户批准）。依据是**方法学**，不是算力：
> 其每样本 ASV 数为 **877**，而其余三个队列是 38 / 145 / 247 —— **差 4~23 倍**。
> ASV 数暴增而 reads 总量不变，是 dada2 去噪**未收敛**的特征；它同时是四个队列里
> **唯一恒定 Phred 质量**（全项目 Q30，须 `USE_QUALS=FALSE`）的队列，那很可能正是成因。
>
> 它的去噪结果已缓存，**保留为可选补充队列**（日后要加约 3 小时，完全可逆）。
>
> 因此**本文件下文凡出现"286 例 / 143 vs 143"或"4 个队列"处，均以上述 215 例为准**；
> 详细论证与实测数据见 `docs/PROGRESS_REPORT_2026-10-22.md` §2.2 与 §4.6(j)。

> **PRJNA1090543 是混合扩增子项目（重要修正）**：156 个 run 里 78 个是细菌 16S、
> 78 个是真菌 ITS，且**实验化学与家族性/散发性分组完全嵌套**：
>
> | group_detail | 16S | ITS |
> |---|---|---|
> | sporadic_AD（散发） | 39 | 0 |
> | control（无关对照） | 39 | 0 |
> | familial_AD（家族性） | 0 | 39 |
> | familial_control（家族对照） | 0 | 39 |
>
> 故可用的**细菌**子集只有 **39 散发 AD vs 39 无关对照**（原先记录的 "78 AD vs 78 对照"
> 是把 ITS 那一半也算进来了，属错误）。ITS 那一半（家族性 39 vs 39）是真菌数据，
> **不能过 SILVA**，已单独留作可选的真菌组（mycobiome）分析。
> DADA2 用 `--runs PRJNA1090543_16S_only.tsv` 只跑 16S 子集。

> **区域异质性提示**：1 个队列为 V4（PRJEB86129，102 例），3 个为 V3–V4
> （PRJNA1028813 + PRJNA1090543 + PRJNA1471705，共 196 例）。16S 高变区不同会影响属水平
> 检出谱，故 meta 分析除全队列外，另做 **仅 V4 子集**的敏感性分析，并在讨论中说明。

> **PRJNA1471705 的 12 例 MCI 目前被丢弃 —— 建议做成有序趋势分析（尚未实现）**。
> `23_ad_differential.py` 只取 `group %in% c("AD","CTRL")`，故 MCI 那 12 例不参与。
> 但 MCI 是 AD 的前驱期，若某菌呈 **对照 < MCI < AD 单调递增（或递减）**，其 AD 特异性
> 比单纯的两组比较强得多，也直接回应"因果 vs 反向因果"的质疑（疾病早期就已改变，
> 而非患病后用药/行为改变所致）。实现上只需在 AD 差异脚本里增加一个
> `group` 三水平的 Jonckheere-Terpstra 趋势检验（或把 MCI 记为 0.5 的有序编码）。
> 这一条只有 PRJNA1471705 能做（其余队列无 MCI），故应在报告里注明其队列特异性。

### 2.2 已排除的候选（附原因，避免重复排查）

| Accession | 原因 |
|---|---|
| PRJNA984461（SILCODE，海南） | 127 runs 但**没有逐样本诊断标签**：ENA 无属性，补充材料只有 n=96 的脑 MRI 指标表。无法做病例/对照。 |
| PRJNA1174882（温州） | 论文给出 18 mAD / 23 sAD / 23 HC，但 ENA 的 `tmp` 字段仅为受试者编号 1–64，**无分组**；Frontiers 站点本机被墙拿不到补充表。 |
| PRJNA554827 | **不是 16S**——是 BER/APOE 靶向基因 panel（PMID 31415677），355 runs 与菌群无关。 |
| PRJNA1243403 | 口腔/唾液，非肠道。 |
| CRA014435 / PRJCA022804 | 复旦 AD shotgun，WGS 非 16S；留作 Phase 4 种水平验证。 |
| PRJNA1129202（脑组织） | 非肠道，且宿主污染严重（51% run 以宿主线粒体为主），**不纳入 meta 分析**，仅作脑–肠轴背景参考。 |

**参考库**：SILVA 138.1 SSU NR99（`ftp.arb-silva.de`，197 MB），已由 `20_silva_reformat.py`
转成 DADA2 训练集格式（438,185 条细菌/古菌，7 级）。Zenodo 不可达，故不用 DADA2 官方预打包训练集。

### 2.3 广西本地鸟枪法 metagenome（Phase 4 地域性锚点，新发现）

| Accession | 队列 | 内容 | 用途 |
|---|---|---|---|
| **PRJDB41743**（= PRJCA050978） | 广西医科大学 | **广西 + 江苏** 人群粪便**鸟枪法 WGS**，131 run，NovaSeq 6000，每样本 34–39 M reads（ENA `DRR10068xx`） | 无 AD/长寿标签（原文主题是热浪对菌群动态的影响），但可作为**广西人群肠道种水平存在性参照**：检验 Phase 3 候选菌种是否真实存在于广西人群肠道 |

> 该队列仅取**若干样本做种水平存在性核查**（全量约 1.3 TB，不下载）。
> 采样编号形如 `BY0054`，似为时间序列样本，故不做病例/对照，只做"是否检出"。
> 另有 `PRJNA904419`（海南百岁老人 WGS，75 run）作长寿端种水平验证。

**已确认的约束**
- 公共数据库**不存在广西 AD 肠道菌群队列**（Europe PMC 全库广西+AD 仅 2 篇且非菌群；ENA 无广西 AD 项目）。
  → 地域性由**广西长寿端**（GMLP）承载，疾病端用中国 AD 队列，二者交集即为"广西长寿相关性 + AD 相关性"的候选菌。
- 本机 NCBI 全站不可达（eutils/ SRA/ FTP 均为 000），**EBI/ENA、Europe PMC、NGDC、GitHub 可用**。
  Zenodo、frontiersin.org、ctg.cncr.nl 亦不可达。
- GMLP 本地无原始 fastq，ASV 序列不可得 → **属水平**比较无序列依赖，可直接做。
  但**种水平并非不可得**（原先的"GMLP 端只能做属水平"判断已推翻）：作者随论文提供的
  LEfSe 输入文件 `level7_20-44_100-117vs66-85-subclass.txt` 本身是一张**种水平
  （level 7）相对丰度表**——997 个样本（= 年龄组 20-44 的 314 + 66-85 的 386 +
  100-117 的 297）、1638 个种水平特征。已由 `15_gmlp_species_prepare.py` 提取归一化为
  `data/gmlp/gmlp_species_relab.tsv`（1576 种 × 997 样本，1168 个真双名 + 470 个
  `<属> sp.` 占位），并与官方 level-6 属表交叉验证（逐属相关中位 r = 0.967，
  455/573 个属 r>0.8）。
  → **Phase 4 的种水平分析可以两端都做**（长寿端 + AD 端），不再受"长寿端只有属"的限制。
  注意 GMLP 端的种名来自作者自己的注释，与 SILVA 端靠 `<属> sp.` 占位对齐，属级可比、
  种级需按属内映射谨慎处理，这是种水平分析的主要局限，需在论文中说明。
- 东亚 AD GWAS **无公开 summary stats**（GCST012215 / GCST90558104 等全部 `summaryStatistics="NA"` 且无 FTP 目录），
  MR 只能用欧洲人群暴露+结局，外推限制需在讨论中说明。

## 3. 分析流程

### Phase 1 · 广西长寿端（本地数据，已完成初步）
- 属水平组成型分析：零替换 + CLR 变换；Mann-Whitney U + Cliff's delta + **Hedges' g** + BH-FDR；
  性别/BMI/高血压协变量校正 OLS（**不校正年龄**，分组本身由年龄定义，避免共线抹掉效应）。
- **健康状况分层稳健性检验**（新增，对应原文核心结论）：元数据含 `Health_Status`（H/LH/F/NS，
  原始文件列名为 `Health_Status`）。原文摘要明确写道 "Health status stratification in older
  individuals did not alter the directional trends for these signature comparisons"。
  本研究**独立复现**该检验：在 H、LH 两层内分别重跑 100-117 vs 66-85，统计方向一致性；
  另做一个额外校正 Status 的 OLS 模型（该模型会吸收部分年龄效应，故只作为稳健性证据，不替代主模型）。
  **实测结果：主对比 FDR<0.05 的 100 个属中，87 个（87%）在两层的方向完全一致**；
  额外校正健康状况后仍有 69 个属 FDR<0.05（仅校正年龄/性别/BMI/高血压时为 88 个）。
- 定义四类菌：
  - **A. youth-associated retained**：百岁 vs 老人↑ 且 青年 vs 老人↑（长寿保留的年轻态菌）
  - **B. centenarian-enriched**：仅百岁↑
  - **C. aging-like depletion**：百岁与青年同向↓
  - **D. centenarian-depleted**：仅百岁↓
- 年龄轨迹：Spearman ρ（全体 / 20-85 段 / 66-117 段），刻画非单调"85 岁后回升"现象。
- 输出：`results/tables/gmlp_genus_stats.tsv`

### Phase 2 · 中国 AD 疾病端（公共数据）
- 原始 fastq 统一重处理（DADA2，SILVA 138.1，属水平）。**先按 §2.1 拆出各队列的 16S 子集**
  （`--runs <ACC>_16S_only.tsv`），混合扩增子项目（PRJNA1090543）必须拆分，否则真菌 ITS
  读会混进 SILVA 注释。
- 每个队列内差异丰度 → 跨队列随机效应 meta 分析（DerSimonian–Laird）。
- 批次效应：不做相对丰度的直接合并，只在队列内算效应量再合并（避免批次主导）。
- 敏感性分析：**仅 V4 子集**（PRJEB86129，102 例）单独重跑一遍，检查高变区是否驱动结论。
  注意 PRJEB86129 是 meta 里**唯一**的 V4 队列（占 36% 样本），所以这一条不是可选项。
  实现上没有手工比对，而是让 `24_ad_meta.py` **每次运行自动做留一敏感性（LOO）**：
  逐个剔掉一个队列重算 meta，统计"主分析里 FDR<0.05 的属在剔掉该队列后是否仍同向、
  是否仍显著"，输出 `ad_meta_loo.tsv` / `ad_meta_loo_summary.tsv`，并对 PRJEB86129
  单独打印一行结论（同向率 <80% 时警告"结论可能被扩增子化学差异驱动"）。
  另可 `--cohorts`（配 `--min-cohorts 1 --tag v4only`）取任意子集，输出加后缀不覆盖主结果。
  单队列子集不是 meta 合并，脚本会明确提示不可称"meta 分析"。
- 输出：AD 富集/耗竭菌清单 + 各队列一致性图。

**已实测的两个坑（都会静默产出错误结果，必须写进 Methods）**

**(1) 全项目质量字符恒定的队列 → 必须 `USE_QUALS = FALSE`。**
本队列（PRJNA1090543）每一条 read 的每一个碱基都报 Phred Q30（质量字符恒为 `?`），即 FASTQ 里**没有**
质量信息。后果很隐蔽：`dada()` 用 `loessErrfun` 对 `Q → 错误率` 做 loess 拟合，只有
一个 Q 取值时无从拟合、直接抛错；而 dada2 1.30.0 的 `dada()` 用 `tryCatch` 把这个错
**吞掉**（源码 dada() 第 245–256 行），只在最后抛出误导性的
`Error in getErrors(err, enforce = TRUE) : Error matrix is NULL`。花了很久才定位到真因，
期间一度误以为是代码 bug 或 `learnErrors` 本身失败。

> **⚠️ 更正（2026-10-23 实测）**：本文件早先写过"仅 PRJNA1090543 恒定，**其余队列已逐个核验
> 正常**"—— **那是错的**。逐队列实测的结果是：**PRJNA1090543 与 PRJNA1028813（Astana）
> 两个队列都恒定**（日志均打印"质量分: 1 个取值, 最常见占 100.0%"）。当初写"已核验正常"
> 是把**没测过**当成了**测过**。见下方 §"恒定质量" 一节与 `results/asv/*.log` 的实际输出。

正确做法不是"修 bug"，而是承认这批数据没有质量信息：`22_dada2_denoise.R` 新增
`detect_flat_qual()`，在过滤后抽 2000 条 read 的质量行，若取值数 ≤2 或最常见取值占比
≥99% 则判为恒定质量，自动切 `USE_QUALS = FALSE`。此时 `dada()` 会把错误率估计函数换成
`noqualErrfun`（纯按丰度计数估错，不做 loess），在 dada2 里是官方支持模式。
副作用：该队列的 `maxEE` / `truncQ` 实际不起作用，读长分布与 `mergePairs` 不受影响。

对照证据：同样 V3–V4 双端、同样过滤参数的 PRJNA1471705 有 29 个 Q 取值，正常跑完
6 轮 `selfConsist`。**判别方法就是数 Q 取值个数**，`_dbg_qual.py` 就是干这个的。

**(2) 过滤中间产物目录必须按 run 子集分目录。**
PRJNA1090543 先跑过一次全清单（78 ITS + 78 16S），之后带 `--runs` 只跑 16S，但
`filtered/` 里两种扩增子的文件**同时留下**（312 个文件、138 个不同 run，其中 76 个
不在 16S 清单里）。后果：任何"glob 读 `filtered/` 第一个文件"的代码都会抽到 ITS 样本，
据此估出来的质量分布、失败原因**全是对错数据的判断**——这正是问题 (1) 一开始被误判的
原因之一。已改为 `filtered/`（全清单）与 `filtered_<tag>/`（子集）分开，并删掉陈旧目录。

> 推论（写入 Methods 的通用规则）：**任何按 glob 读取中间产物的步骤都是隐患**，
> 必须显式列出样本清单再按下标取值，不能依赖目录扫描顺序。

### Phase 3 · 交集与候选菌
- 候选保护菌 = A/B ∩ AD 耗竭；候选风险菌 = 长寿耗竭 ∩ AD 富集。
- 排序依据：跨队列一致性、效应量、GMLP 内年龄轨迹、丰度可检测性。
- 输出：候选菌排名表 + 四象限图（长寿效应量 × AD 效应量）。

### Phase 4 · 种水平验证（两端做 + WGS 存在性核查）
- **长寿端**：`16_gmlp_species_differential.py` 在 GMLP 种表上重跑 Phase 1 全部统计
  （CLR / Mann-Whitney / Cliff's δ / Hedges' g + SE / BH-FDR / 协变量校正 OLS /
  健康状况分层 / 年龄轨迹 / 四类签名）。统计函数直接 import `02_gmlp_differential.py`，
  不复制一份，保证两端 Hedges' g 同定义、四象限图可同轴解读。
- **AD 端**：`26_species_level.py` 在 DADA2 的 SILVA 种级注释上做同一套统计。
- **交集**：`29_intersect_species.py` 把 §Phase 3 的属水平交集下推到种水平，锁定"特殊菌种"。
  结果**必须分两层**（这是本节最要紧的口径问题）：

  | tier | 含义 | 能不能当"菌种"结论 |
  |---|---|---|
  | `binomial` | 两侧都是真双名/group 名 | **能**，这是"特殊菌种"的唯一依据 |
  | `genus_remainder` | 两侧都是 `<属> sp.` | **不能**，它实质是属水平信号换了个标签 |

  为什么非分不可：156 个可分析种里 104 个是 `<属> sp.`，而两端对"该属内未定种的那部分"
  都叫这个名字，所以它们**会**匹配上 —— 但那是两堆不同的 ASV/特征恰好共用一个标签。
  若与 44 个真双名混在一张表按 score 排序，104 个属内残差会把真双名挤出 top，而读者
  从表面看不出区别。富集检验（Fisher）也因此**按层各做一次**，合并做得到的 OR 主要在
  描述属水平。脚本另附 `parent_genus_ad_effect` 列做交叉核对：某双名若其母属在属水平
  交集里方向相反或毫无信号，可信度要打折。
  输出：`species_quadrant.tsv`、`candidates_protective_species.tsv`、
  `candidates_risk_species.tsv`、`intersect_species_summary.tsv`。
- **独立存在性核查（WGS）**：海南百岁（PRJNA904419）与广西人群（PRJDB41743，抽样）的
  shotgun 数据，检验候选种在真实人群肠道中是否检出——只用预计算 profile 或轻量比对，
  不下载 TB 级原始数据。
- 输出：属→种映射表 + 种水平热图 + 候选种存在性表。

**已完成（2026-10-22）与必须写进论文的种名处理规范**

`15_gmlp_species_prepare.py` 把 LEfSe 种表（1638 特征 × 997 样本）归一化为可与 AD 端
直接比对的种名。测量结果：

| species_type | 特征数 | 处理方式 |
|---|---|---|
| `binomial` | 410 | 真双名，种加词为单个小写拉丁词（菌株号已去掉，如 `Bifidobacterium dentum Bd1` → `Bifidobacterium dentum`） |
| `group` | 37 | 合法物种级 group 名（`Eubacterium eligens group` 等），保留原名 |
| `genus_only` | 1114 | 只能到属 → `<属> sp.`，与 AD 端 SILVA 未定种 ASV 的命名一致 |
| `unclassified` | 77 | 纯环境名，连属都定不到（`uncultured_uncultured_Clostridium_sp.`） |

（四类合计 1638，与 LEfSe 种表特征数一致。早期记录的 395/37/1133/73 是
`_taxon_names.py` 拆分 `NON_EPITHET` **之前**的旧数，已被上表取代。）

**这是本课题最容易出错、也最容易被审稿人抓的地方**：GMLP 的种级标签里约 700 个的"种加词"
其实是 Greengenes/SILVA 的**环境参考序列名**，不是真正的种。实测形态：
`uncultured bacterium`(434)、`uncultured organism`(81)、`gut metagenome`(60)、
`rumen bacterium`(19)、`Firmicutes bacterium`(17)、`<科名> bacterium`、
`alpha/beta/gamma proteobacterium`、`<属>_<属>_<种加词>`（属名重复）、
`<属>_uncultured_<参考名>`（占位词在中间）。

归一化踩了三轮坑才有现在的实现（脚本内已逐条注释）：
1. 只按**单个词**从末尾剥 → `uncultured organism` 的 `organism` 不匹配正则，循环立刻停住，
   584 个特征变成 `Roseburia uncultured organism` 这类**假种名**，还被算成"真双名"；
2. 改成"剥短语"后仍剩 293 条，因为占位短语会出现在**中间**（阶段 B 才覆盖）；
3. 还需两道闸：**数字后缀**（属名清单里是裸 `Prevotella`，故 `Prevotella_9_uncultured_bacterium`
   剥出残段 `9`，会被当成种加词产出假双名 `Prevotella 9`）与**属名重复**
   （`Acinetobacter_Acinetobacter_calcoaceticus` 要塌缩成 `Acinetobacter calcoaceticus`，
   但若残段开头是**另一个**属名如 `Lachnoclostridium_Clostridium_symbiosum`，说明种级注释
   来自别的属，反而**不能**塌缩）。

**规则必须两端共用 —— `scripts/python/_taxon_names.py`（已落地）**

本课题要把 GMLP 端与 AD 端的**种名**取交集，而两侧"种名"来源完全不同：GMLP 侧是
**一个**特征名字符串（种加词拼在属名后），AD 侧是 SILVA 的**两个独立字段**（第 6 级属
+ 第 7 级种）。故把"什么算真种名"的判断集中到一个模块，两侧只负责把原始标签喂进去
（`split_label()` / `species_from_fields()`），并用同一个 `format_species()` 产出规范名。
任一侧单独改动都会让交集在"哪些菌进候选表"这种**看不出来**的地方错位。

**这修掉了一个静默的高影响缺陷**：AD 端原先把 SILVA 第 7 级字段直接当种名，只排除了
`na`/`unclassified` 两个值。实测 SILVA 138.1 训练集（438,185 条序列）第 7 级里
`uncultured bacterium` 出现 **139,638 次**，是全库最常见的取值，且横跨所有属 —— 照抄的
后果是**所有未定种 ASV 被聚成一个巨大的伪"种"**，其差异丰度是 Blautia / Bacteroides /
Streptococcus 等多个属混在一起的平均值，看起来却像一条正常结果。同类漏过的还有
`unidentified`、`metagenome`、`uncultured rumen bacterium`；属种自相矛盾时（SILVA 属
`Lachnoclostridium` 配种 `Clostridium symbiosum`）还会拼出 `Lachnoclostridium symbiosum`
这种不存在的种名。共用规则后一律降为 `<属> sp.` 或只到属。

`RANK_SUFFIXES` 与 `LINEAGE_WORDS` 必须分开，因为**后果不同**：前者（`subsp.`/`str.`/
`serovar`）出现在种加词之后，真种名就在它前面，应当**忽略后缀、保留种加词**
（`Bifidobacterium longum subsp. longum` 的种就是 `Bifidobacterium longum`；早期把它们
当"证伪标记"整条丢弃，白白丢了 5 个真种名）；后者（`clade`/`lineage`/`phage`）出现即说明
整串不是种名（`Roseobacter clade CHAB-I-5 lineage`、`Dickeya phage phiDP10.3`）。

`gmlp_species_name_map.tsv` 带 `genus_in_vocab` 列：125/1638 个特征的"属名"不在 GMLP
清单里，多为**科级**名（Ruminococcaceae 34、Lachnospiraceae 14、Erysipelotrichaceae 6）
或 RDP 分支名（W5053、F0332、TM7）。把它们当属用不严谨，但 AD 端在属未定到时会写
`<科>_unclassified`，故两侧不会误撞；下游取交集时可据此列单独处理。

**种水平可分析量有限，必须写进局限**：997 样本 × 936 种里只有 **156 个**通过
（检出率 ≥10% 且均丰度 ≥1e-4），其中真双名仅 **44 个**（另有 group 8、属内残差 104）。
而 AD 端的种级注释同样稀疏 —— SILVA 第 7 级里有具体值的只占 81.9%，其中**只有 42.2%
以第 6 级属名开头**，其余是环境参考名。所以"特殊菌种"的结论只能建立在少数真双名 +
多数的属内映射上，措辞必须保守；`29_intersect_species.py` 为此把结果分成
`binomial` / `genus_remainder` 两层（见 Phase 3 后的说明）。

> 另注：LEfSe 种表的**每样本行和中位仅 0.46**（不是 1），即该表只含约 46% 的群落丰度，
> 是作者为 LEfSe 比较筛过的子集。故其丰度阈值与全群落表的含义不同，不能与 AD 端
> 相对丰度直接比大小，只能比方向与效应量。

### Phase 5 · 因果验证（MR）
- 暴露：MiBioGen（211 属）/ DMP 菌群 GWAS；结局：Bellenguez 2022 AD GWAS（必要时补东亚 AD GWAS）。
- 主分析 IVW，敏感性：MR-Egger、加权中位数、异质性/多效性检验、留一法、反向 MR。
- 仅对 Phase 3 候选菌做 MR，控制多重检验。
- 工具：R（TwoSampleMR 或离线 harmonise + 自写 IVW），无 API 依赖。

**已核验的 MR 资源（2026-10-22，全部实测 HTTP 200）**

| 资源 | 地址 | 体积 | 说明 |
|---|---|---|---|
| MiBioGen all-hits | `molgenis26.gcc.rug.nl/downloads/MiBioGen/MBG.allHits.p1e4.txt` | 18 MB | 211 个 taxon；**已可下载** |
| Bellenguez 2022 AD（harmonised） | GWAS Catalog FTP `.../GCST90027158/harmonised/35379992-GCST90027158-MONDO_0004975.h.tsv.gz` | 1.14 GB | 487,511 欧洲人；GRCh38 已 harmonise，含等位基因列 |
| Kunkle 2019（备用结局） | `.../GCST007511/Kunkle_etal_Stage1_results.txt` | 569 MB | 63,926 欧洲人 |

- OpenGWAS 旧域名 `gwas-api.mrcieu.ac.uk` 证书过期不可用；新 API 需 JWT。**故走全离线方案**：
  用 MiBioGen p<1e-4 文件选工具变量，本地按 rsID + EA/NEA 对齐（翻转回文/模糊 SNP 一律丢弃），
  再用 R `MendelianRandomization::mr_ivw` 等做估计。
- 唯一的非离线段是 LD clumping：需 PLINK2 + 1000G 参考面板（从 EBI 取），否则用距离剪枝替代。
- `TwoSampleMR` 不在 CRAN，只能 `remotes::install_github("MRCIEU/TwoSampleMR")`（github 可达）。

**三个已实测的关键决定（2026-10-22）**

**(1) 放弃 MiBioGen 属水平全 summary stats（35 GB）。** 服务器 `content-length` 实测
35,038,535,204 B = **32.6 GiB**，不是先前误记的 ~350 MB（之前看到的 344 MB 只是下到 1% 的
临时文件）。D 盘余量 57 GB，下它要占掉三分之二且耗时极长，而收益仅是多一个 EAF 列。
**已终止下载并删除残包**（368 MB 的不完整 zip）。替代：`MBG.allHits.p1e4.txt`（18 MB，
122,110 行 / 211 taxa，含 beta、SE、EA、N、Ncohorts）本身就是官方给 MR 用的工具变量池，
足够。同时下载 `MiBioGen_TopHits_p0.001.txt`（119 MB）作交叉核对；注意**它也没有 EAF 列**。

**(2) 回文 SNP 的处理**：两个小文件都不含暴露侧 EAF，故按最保守策略**全部丢弃回文 SNP**。
可选改进（需在文中标注为假设）：用结局侧 EAF（Bellenguez 也是欧洲人群）来判链。已核实
Bellenguez harmonised 文件**有** `hm_effect_allele_frequency` 可用。

**(3) 结局文件列配对已逐项验证，这是最容易静默出错的地方。** GCST90027158 harmonised 文件
**没有** `hm_standard_error`，脚本会落到未 harmonise 的 `standard_error`，即"harmonised 的
beta 配未 harmonise 的 SE"。实测前 30 万有效行：

| 检验 | 结果 | 含义 |
|---|---|---|
| `abs(hm_beta) == abs(beta)` | **100.00%** | GWAS Catalog 调和**只翻符号、不重新标定** |
| 用 CI 反推的 SE vs `standard_error` | 中位相对差 **0.09%**，P95 1.3% | 同尺度，差异仅来自文件里 CI 只留 3 位小数 |
| `hm_beta` 与 `beta` 同号比例 | 62.8% | **所以绝不可混用两组列**：必须用 hm_ 组的等位基因配 hm_beta，否则符号错一半 |

推论：SE 配对是安全的；但"取 beta 的列"和"取等位基因的列"必须来自**同一组**。另外
hm_ci_lower/upper 是 **OR 尺度**，若改用 CI 反推 SE 必须在对数尺度上算
（`se = (ln(hi) − ln(lo)) / 2 / 1.959964`），用算术尺度会高估数倍。脚本已按此实现。

**(4) 工具变量产出量已实测，决定了阈值选择（这一步不能靠猜）。**
`MBG.allHits.p1e4.txt` 共 122,110 行 / 211 taxa，其中 **genus 只有 131 个 taxon**（73,038 行）。
在 131 个 genus taxon 上测不同阈值 × 剪枝窗口：

| 阈值 | 剪枝窗口 | 能凑出 ≥2 个独立 SNP 的 taxon | 中位 SNP/taxon | 总 SNP |
|---|---|---|---|---|
| p<5e-8 | 500 kb | **1 / 131** | 3 | 3 |
| p<5e-8 | 10 Mb | **1 / 131** | 2 | 2 |
| p<1e-5 | 500 kb | **131 / 131** | 13 | 1764 |
| p<1e-5 | 10 Mb | **131 / 131** | 13 | 1699 |

两条结论：
1. **p<5e-8 对属水平几乎不可用**（131 个里只有 1 个够用），属水平 MR 事实上只能走
   p<1e-5，与 MiBioGen 系文献一致。脚本"先严后宽"的规则对 130/131 个 taxon 都落到放宽档，
   但每个 taxon 用的阈值会记录在输出里，需在 Methods 说明阈值异质性。
2. **窗口从 500 kb 放宽到 10 Mb 只少 3.7% 的 SNP**，说明 MiBioGen 的 p<1e-5 命中本身很分散、
   不在紧密 LD 块里。**这实质性降低了"没有 LD 面板"这一局限的严重性**：距离剪枝在此数据上
   近似 LD clumping。默认取文献常规值 10 Mb，500 kb 结果留作敏感性对照。

**(5) MR 已跑完，结果是零结果 —— 必须如实报告（2026-10-22）。**
`30_mr.py` 全程 streaming 读取（只取表头 + 逐行筛目标 rsID），从不把 1.14 GB 的结局文件
读进内存，故可与 DADA2 并行跑。实测：

| 量 | 值 |
|---|---|
| 扫描结局行数 | 21,101,022 |
| 命中目标 rsID | 1,989 / 2,062 |
| 调和后可用 SNP-taxon 对 | 2,136（丢回文 384，丢等位基因不可对齐 3） |
| 测试的 taxon | 198（genus 123） |
| 中位 F 统计量 | **21.5**（工具变量强度充足，远高于 10） |
| **通过 FDR<0.05 的 taxon** | **0** |

即：属水平菌群对 AD 的**遗传学因果证据为零**。这与文献一致（属水平菌群 MR 对 AD 普遍
阴性），也是本课题必须写进结论的负结果 —— 它反过来支持"候选菌只能作为关联/风险标志物，
不能说因果"。

**(6) MR 方向与长寿签名对齐（`31_mr_integrate.py`，Phase 5b）。** 零结果不代表没有信息：
把 MR 的因果方向与 GMLP 长寿签名并排看，能挑出两侧互相印证的少数属。123 个 MR 属里
86 个能与 GMLP 属名对上（靠 `30_mr.py` 的 `mkey()`，**必须复用同一实现**，否则对齐会静默
少掉若干个属）。分级后：

| evidence_tier | 数量 | 含义 |
|---|---|---|
| `no_mr_signal` | 80 | MR 不显著 |
| `concordant_clean` | **3** | MR 名义显著 + 与长寿签名同向 + 四种方法同向 + 无多效性 |
| `mr_only` | 2 | MR 显著但长寿端无同名签名 |
| `pleiotropy_flagged` | 1 | Egger 截距 p<0.05，**估计不可用** |

`concordant_clean` 的三个属（这是"特殊菌"最有分量的一组证据）：

| 属 | 长寿侧签名 | 长寿 g (百岁 vs 普通老年) | MR OR | IVW p | Egger 截距 p |
|---|---|---|---|---|---|
| `Intestinimonas` | 百岁特异性富集 | +0.293 | **0.930** | 0.024 | 0.41 |
| `Clostridium innocuum group` | 百岁特异性富集 | +0.490 | **0.941** | 0.032 | 0.75 |
| `Bacteroides` | 百岁与青年同向升高 | +0.498 | **0.895** | 0.045 | 0.97 |

三者方向都是"菌多 → AD 风险低"，与长寿端"百岁富集"完全一致。注意 `Eggerthella` 虽 IVW
p=0.038 且方向为保护，但 **Egger 截距 p=0.038 说明存在方向性多效性，其估计不可用** ——
脚本据此把它单独归入 `pleiotropy_flagged`，不得进入结论。

**但全局富集检验是阴性的，必须同时写出**：长寿"保护签名"与 MR 保护方向的 Fisher
OR=1.65，**p=0.44**（n=62）。即并不存在"长寿保护菌普遍也是 MR 保护"的系统性规律，
上面三个属是**个例**而非趋势。另需说明：IVW / MR-Egger / 加权中位数 / 加权众数用的是
**同一批 SNP**，I² 又普遍为 0，故"四法同向"是低异质性的自然结果，**不构成独立验证**。

### Phase 6 · 整合与交付
- 菌–代谢物–宿主通路推测（gutMGene / 文献），为湿实验设计机制假说（SCFA、色氨酸、次级胆汁酸、AHR 配体等）。
- 交付：结果表、图件、可复现脚本、中文报告 + 英文 Methods/Results 草稿。

**文献机制核查（2026-10-22，对 `concordant_clean` 三个属逐个查证；结论是"必须克制措辞"）**

查证的目的是给湿实验设计机制假说，但结果同时说明了**不能**怎么写：

| 属 | 文献实况 | 能否写成机制结论 |
|---|---|---|
| `Intestinimonas` | 能力层面明确：是 Nε-果糖赖氨酸(FL)降解菌，能把**赖氨酸/FL 发酵成丁酸**。但**没有任何**直接把它与 AD 或认知关联的人群/动物研究。 | **不能**。机制只能写成"丁酸产生能力 → SCFA 抗炎/屏障"的**推断假说**，须标注为待验证。 |
| `Clostridium innocuum group` | 检索**未找到**其与 AD / 认知 / 次级胆汁酸的确切研究。它是已知的 7α-脱羟基类胆汁酸转化相关梭菌，但这条链在 AD 中无实证。另有临床上的机会致病性（菌血症）背景，报告里不宜只讲好的一面。 | **不能**。只能作为"与百岁富集 + MR 保护方向一致"的统计信号列出。 |
| `Bacteroides`（含 `B. fragilis`） | **文献是矛盾的，不能当保护菌推销**：PSA→Foxp3⁺ Treg 的免疫调节在 **EAE(多发性硬化模型)** 中证据充分；但在 **AD 模型里方向相反** —— 有研究报道给予 *B. fragilis* 会**降低小胶质细胞 Trem2 表达**（Trem2 与斑块清除相关，降低可能有害），另有 C/EBPβ 小鼠移植 AD 患者菌群后 *B. fragilis* 升高伴随小胶质细胞**促炎**因子释放。且 *B. fragilis* 本身有产毒株/非产毒株之分。 | **不能**。属水平 MR 保护与种水平百岁富集是**统计一致**，不等于机制上保护。 |

**给报告定下的措辞纪律**：这三个属只能表述为"**在长寿端与 MR 因果方向上互相印证**"，
不能表述为"保护性益生菌"或"机制明确的候选干预靶点"。命中的机制链条（丁酸、PSA-Treg、
次级胆汁酸）一律写成**待验证假说**，并在局限性中说明"三者均无直接的 AD 机制文献支持"。
这条纪律同样适用于 §5.2 的结论强度分级。

## 4. 统计与规范

- 组成型数据一律 CLR / 比例归一化后做参数检验，或直接用秩检验；禁止对原始 counts 做 t 检验。
- 多重检验 BH-FDR，α = 0.05。
- 每个结论需在两个独立数据层重复（长寿端 + AD 端），MR 作为因果层。
- 所有脚本带固定路径与版本记录；结果可重跑。
- 中间产物一律写入 `results/`，原始数据只读。

### 4.1 计算纪律（本机 12 核 / 15.2 GB，跑错会 OOM 或静默跑错）

- **内存峰值阶段必须跨进程互斥**。`removeBimeraDenovo` 与 `assignTaxonomy`（SILVA 138.1
  NR99，加载后每进程多占数 GB）是本流程的峰值。实测三个 Rscript 常驻已占 ~5 GB、可用内存
  一度只剩 1.9 GB，此时若一起进入注释必然打满。`22_dada2_denoise.R` 里加了
  `with_lock()`：以 `results/asv/.peak_stage_lock` 目录作为跨进程锁，同一时刻只允许一个
  队列进入；锁目录带陈旧判定（>90 min 视为进程被强杀后的残留，强制接管），避免死锁。
- **锁之外还要加内存闸 —— 但内存闸必须是"建议性"的，绝不能是硬阻塞（已踩，代价很大）**。
  `free_ram_gb()` 读 Win32 `FreePhysicalMemory`。这条检查的**本意**是防住不认锁的旧进程，
  但它写成了 `fr < need_gb` 就无限等待、超过 `timeout_min` 就 `stop()`。2026-10-22 实测本机：

  | 量 | 值 |
  |---|---|
  | 物理内存 | 15.18 GB |
  | 真正空闲（FreePhysicalMemory） | **0.77 GB** |
  | 待机缓存（可回收） | 0.48 GB |
  | 已提交 / 提交上限 | **21.5 GB / 28.9 GB**（已在用页文件） |
  | 三个 R 队列工作集合计 | 5.4 GB；非 R 基线约 11 GB |

  于是原先的 `need_gb = 4` **在本机永远不可能满足**：唯一能释放内存的方式是进程退出，
  而进程正因为这条检查无法前进。三个队列都在跑了一个多小时后卡在第一次
  `with_lock()`，会在等满 240 分钟后**全部 stop()，且不产出任何结果**。
  更麻烦的是 **R 在 source 时就把 `with_lock` 绑定进内存了，改脚本对已在跑的进程无效**
  —— 只能停掉重跑，1 个多小时的计算全部作废。

  **修正**：`with_lock` 现在把内存检查降级为**带警告放行**（`need_gb` 默认 1，
  低内存持续超过 `ram_wait_min = 10` 分钟就打印醒目警告并继续），并要求**必须仍持有锁**
  才放行 —— 真正的互斥交给锁，内存只作提示。代价是峰值阶段可能走页文件而变慢，
  而这远好于整轮报废。新增 `--min-ram` 可调。停掉三个队列后实测空闲内存
  0.77 → **6.21 GB**、已提交 21.5 → **15.25 GB**，也印证了"减并发"才是根治手段。

  **由此定下的纪律**：这台机器上**并行队列数不超过 2**（峰值阶段由锁串行）。

- **DADA2 必须做阶段缓存（已实现，理由是实测踩过两次）**。DADA2 只在**全部跑完**才写产物，
  所以任何一次中断（关机、OOM、手动 kill）都会让"过滤 + 两轮 selfConsist + 去噪"整体作废。
  本机已因两次中断各损失约 1.5 小时且产出为零。故在 `22_dada2_denoise.R` 里加了五个缓存点：
  `ft`（过滤统计）/ `errF` / `errR` / `seqtab` / `seqtab_nochim` / `taxa`，落在
  `results/asv/<ACC>/.cache_<subset_tag>/`。默认开启，`--no-cache` 可关闭。

  三个关键设计（缺一个都会静默出错）：
  1. **每个缓存带指纹**，由"队列 + 子集标签 + run 列表 + 输入文件大小"构成。同一 outdir 下
     会用不同 `--runs` 子集跑同一个项目（PRJNA1090543 就是 16S 子集），若只按文件名命中，
     拿 ITS 子集或全清单的缓存去喂 16S 子集会**静默产出错误结果**且看不出错。
     指纹里还含 `USE_QUALS`，因为它决定走 loessErrfun 还是 noqualErrfun，是算法开关。
  2. **先落 `.rds` 再写 `.fp`**，且 `.rds` 用"写临时文件 + 原子改名"。反过来的话，进程若在
     两者之间被杀，会留下"指纹在但数据残缺"的组合，下次就会拿一半的缓存继续跑。
  3. **`ft` 命中后仍要逐个核对 `filtered/` 文件存在且非空** —— 缓存记录的是过滤结果，
     真正的输入是那些文件；文件被删或残缺时命中缓存会把错误往下游传。
  单测已覆盖：命中/指纹不符必重建/损坏 rds 返回 NULL 而不报错/`--no-cache` 生效/空文件不算通过。

- **关机/中断后的数据核查已做过一次**（2026-10-22，非正常关机后）：四个队列的原始 reads
  齐全（70 = 35×2、312 = 156×2、102、83 个 `.fastq.gz`），按清单 md5 抽查 12 个文件
  **0 个不符**；SILVA 参考 `gzip -t` 通过；MR 产物与 GMLP 产物完好。
  3 个并发时空闲只剩 0.8 GB，即使放行也必然重度换页。
- **按队列串行、单队列内并行**：并发跑的队列数不超过物理条件允许，宁可排队。
- **Windows 特有坑（已踩）**：`mclapply` 多线程在 Windows 上不可用；`Rscript | tail` 会让
  `$?` 报 tail 的退出码从而**吞掉 R 的失败**（务必 `> log 2>&1; echo EXIT=$?`）；
  R 的 stdout 有缓冲而 stderr 无缓冲，交错日志顺序会乱，排查时以日志文件为准。

- **队列看门狗 `scripts/run_queue.sh`**（2026-10-22 加）：4 个队列原先一次只跑 2 个，这件事
  靠人在旁边盯，已经因为一次关机丢掉整轮计算。看门狗把排队本身自动化，**不再依赖任何会话
  或人醒着**。三条规则都是踩过的坑：
  1. 日志里出现 `EXIT=` 行即视为该队列结束（无论成败）**且不再重跑** —— 失败要人看，
     无限重试只会把同一堵墙撞很多遍。
  2. **启动前若旧日志已有 `EXIT=`，先归档成 `.prev`**：否则一次失败留下的 EXIT 会让这个
     队列被永久判定为"已完成"，从此静默跳过。PRJEB86129 就正好有这样一个旧日志。
  3. **"在不在跑"只认进程、不认日志**：日志是缓冲写的，用日志判断会把刚启动、还没输出
     的作业误判成没在跑，于是重复启动同一个队列，两个进程写同一个 outdir。
     且匹配前要**去掉引号** —— R 会 fork 出 worker，其命令行把每个参数都加了引号
     （`"22_dada2_denoise.R" "PRJNA1471705"`），按原样匹配只能匹配到父进程那一行。

  **并发上限：2026-10-23 由 2 改为 1。** 原因是 `assignTaxonomy`（载入完整 SILVA NR99，
  438,185 条）在本机**从未成功过** —— 3 次尝试全部 `Error: Memory allocation failed.`，
  且都在启动后约 40 秒内失败，每次那一刻另一个队列正在跑 `dada`（占 2–3 GB）。
  该步的内存需求由**参考库**决定而非查询表（102×3,866 的小表失败方式与 35×8,646 的
  完全一样），所以"表小就能过"不成立，**必须让它独占机器**。当前正在验证这个假设。
  若串行后仍失败，则需改小参考库 —— 那会改变属/种水平分辨率，**属方向性决定，须先问用户**。

  **单实例锁 + 心跳（2026-10-23 加）**：启动时先看
  `results/asv/.queue_watchdog.lock/heartbeat` 是否在 3 分钟内写过，是则直接退出；
  否则接管并每轮刷新心跳。锁里同时存 `/proc/$$/winpid`（msys 的 `$$` 在 Windows 侧无意义）。
  配套 `scripts/start_watchdog.sh`（`nohup` + 重定向 + `disown`，**脱离会话**启动 ——
  看门狗存在的意义就是不需要会话，作为会话子进程启动等于白做）与
  `scripts/stop_watchdog.sh`（按锁里的 winpid `taskkill /PID x /F`，**刻意不带 `/T`**：
  看门狗起的 R 作业是它的子进程，`/T` 会连正在跑的队列一起杀掉）。
  `log()` 改为 `tee -a results/asv/queue.log` —— 脱离会话后 stdout 指向临时文件，
  轨迹必须自己落盘。

- **`<ACC>_16S_only.tsv` 只对"混合扩增子"队列才是有效的**（2026-10-22 发现两张陈旧清单）：
  `28_amplicon_type_qc.py` 的逻辑是**纯 16S 队列不写这个文件**（`if types == {"16S"}: continue`）。
  但分类器改过一版，改之前写下的文件不会被覆盖，于是残留成陷阱：
  - `PRJNA1028813_16S_only.tsv` 只有表头（0 run），而该队列**当前分类是 83/83 全 16S**；
  - `PRJEB86129_16S_only.tsv` 是 98 行，而该队列**当前分类是 102/102 全 16S**，
    被漏掉的 4 个 run（1 例 AD + 3 例对照）实测 `frac_16S` = 0.993/0.953/0.840/0.987、
    `frac_ITS` 全 0，确属 16S，是旧版分类器漏判。
  两张都已删除；PRJNA1028813 与 PRJEB86129 因此**不带 `--runs` 用全清单跑**。
  判定规则：若某队列在 `amplicon_type_summary.tsv` 里 `frac == 1` 且类型只有 16S，
  则该队列**不应存在** `_16S_only.tsv`；存在即陈旧，一律不用。

- **清单 layout 混合必须硬停**（新增于 `22_dada2_denoise.R`）：模式判定用的是
  `all(man$layout == "PAIRED")`，属"全有全无"。清单里若混了单端与双端，`paired` 取 FALSE，
  于是 `filterAndTrim` 的 `rev = NULL`、后续也不做 `mergePairs` —— **R2 被静默丢弃**，
  一个错都不报，结果照常产出。单端队列（PRJEB86129 / PRJNA1028813）与双端队列
  （PRJNA1090543 / PRJNA1471705）都合法，但混在一张清单里必是配置错误。

- **队列在跑时绝不能改 `scripts/R/*.R` —— 会静默跑在两个版本的混合体上**（2026-10-22 实测）。
  `Rscript` **不是**先把整个脚本读完再执行：它按**行**惰性读取、边读边执行，并始终按
  **文件偏移量**续读。实测（本机 R 4.3.3）：把 39 KB 的脚本写成"第 1 行 `Sys.sleep(25)` +
  后续全是语句"，在 sleep 期间用内容完全不同的新版覆盖该文件，R 醒来后执行的是**新版本**的
  后续语句（打印 `DONE-NEW`）；换成 8 行的短脚本则执行旧版 —— 因为短文件一次就读完了
  （早先正是用 8 行文件做这个实验，才得出"R 不会重读脚本"的**错误**结论）。
  后果很坏：**改脚本不报任何错**，只是让这条队列后半程跑的语句来自两个不同版本，产出无从判断。
  纪律：四个队列全部结束前，`scripts/R/` 只读不写；确需改动，先停队列、改完重跑。

- **`--threads` 在本机是空转**：`22_dada2_denoise.R` 日志明写
  `Multithreading has been DISABLED, as forking is not supported on .Platform$OS.type 'windows'`，
  故 DADA2 全程单线程。这台 12 核机器的吞吐**只能靠同时跑 2 个队列**（见上面的并发上限），
  调大 `--threads` 不产生任何加速。

- **未结案的故障：`Error: invalid multibyte character in parser (<input>:5:35)`**
  （2026-10-22，先后杀死 PRJNA1471705 与 PRJNA1090543 两个队列）。已逐条排除：
  - **脚本自身**：合法 UTF-8，且全文首个非 ASCII 字节在**第 1 行第 22 列**（标题里的 em dash），
    与报错的行列不符；
  - **编码 / locale**：`LC_CTYPE` 已是 UTF-8（`Chinese (Simplified)_China.utf8`，代码页 65001）；
  - **`dada2` 的 `getErrors()`**：纯记录代码（16 行校验、取值域检查），不解析任何文本；
  - **数据**：两个队列扩增子区域、质量制度（`USE_QUALS` 一真一假）、样本数全不同，
    报错位置却**一模一样** —— 说明被解析的是**固定文本**，与数据无关；
  - **R 库里的 R 源码文件**：已扫描全部 `library/*/R/*` 与项目内 R 文件，
    无任何一处的"首个非法字节"落在第 5 行第 35 列；
  - **"运行中改脚本"**：脚本 mtime 是 17:00:37，而两次失败在 17:17:47 / 17:32:56，当时文件静止；
    且实测 R 按**整行**读取（块边界落在行内会累积到换行符），多字节字符不会被切断；
  - **日志穿插/重复启动**：每份失败日志各只有一组启动标记，无重复启动痕迹。

  确定的事实：报错发生在 `learnErrors()` 内部 `dada()` 打完 `Convergence after N rounds.`
  之后、`errR` 的摘要行打印之前；此时 **`errF.rds` 已经成功写盘**；
  同数据同参数**不可复现**（2 样本重跑成功；带探针的完整重跑已顺利走过 errR 之后的整段）。

  **因应办法（已验证有效）**：`errF` 已在缓存里，重跑会跳过崩点，故两个队列的日志已归档为
  `.failed_parse`，交由看门狗带缓存重跑。**缓存里的 errF 可信** —— 它写入前经
  `getErrors(enforce = TRUE)` 校验（16 行、取值 ∈ [0,1]），且带探针的重跑正是用这份缓存
  继续算出了合理的 errR。

- **`assignTaxonomy` 上的 `Error: Memory allocation failed.`（2026-10-22 18:31，PRJEB86129，EXIT=1）**
  —— 已定位，**归因于诊断进程偷内存，不是脚本缺陷**。当时同时存在 3 个重 R 进程
  （两个真实队列 2.2 + 2.0 GB，外加我自己起的复现实验 1.8 GB），空闲内存只剩 **0.73 GB**，
  该队列在 `assignTaxonomy`（要载入 SILVA NR99 大库，是全流程内存峰值）上硬失败。
  杀掉诊断进程后空闲回到 4.8 GB。

  **要点**：`with_lock()` 的锁**只保证峰值步串行，不能兜底内存压力** —— 它挡不住别的进程
  偷内存，且内存不足时等满 `ram_wait_min = 10` 分钟就**带警告放行**。所以
  **纪律是"队列在跑时不要再起任何额外 R 进程"**（诊断、复现实验都不行；要诊断先停看门狗），
  而不是把 `--min-ram` 往上调。`--min-ram` 现取 6（既然已串行，峰值步就该等到真有 6 GB 才进；
  最坏代价只是每次峰值步多等 10 分钟）。好在缓存救得回来：该队列
  `ft`/`errF`/`seqtab`/`seqtab_nochim` 均已缓存，重跑**只剩 `assignTaxonomy` 一步**。

- **`assignTaxonomy` 是系统性阻塞，不是偶发（2026-10-23 结案）** —— 修掉上面那次自伤之后，
  它**又独立失败了 2 次**：PRJEB86129（02:25:09→02:25:47，**38 秒**）与 PRJNA1471705（02:24:38），
  都是刚启动就在这一步 `Error: Memory allocation failed.`。至此 **3/3 失败，从未成功过**。
  已逐项排除：
  - **参考库文件本身**：438,185 条，长度 900–4000，全部 ACGTN，7 级标题完整；
  - **提交内存**：当时提交上限 28.18 GB、已用 17.76 GB，**余量 10.42 GB**；
  - **读长质量**：实测 PRJNA1471705 过滤后读长全 250 bp，R1 均 Q 34.0→37.1、
    R2 33.3→34.9，**没有任何位置低于 Q20**（探针脚本第一版有 bug，见下）；
  - **查询表规模**：102×3,866 的小表与 35×8,646 的表**失败方式一模一样**。

  → **结论：该步内存需求由「参考库」决定，与查询表无关；完整 SILVA NR99 无法与另一个
  队列并存。** 因应对策是 `MAX_CONC=1` + `--min-ram 6`，即**让它独占机器**。
  **"串行独跑能否通过"是当前正在验证的假设**，PRJEB86129 是第一个试验对象
  （它排队最前，且只剩这一步）。
  **若串行仍失败**，则说明这份全量参考库在本机根本放不下，必须改小/替换参考库 ——
  那会直接影响属水平与**种水平分辨率**（种水平是本课题的卖点），**属方向性决定，须先问用户**，
  不要单方面把参考库换掉。

  附：这次为排除"数据太差"而写的 FASTQ 质量探针，**第一版有 bug** —— 混用 `enumerate`
  与 `fh.readline()` 导致记录错位，输出"读长 top4 = 250/1/65/64"、质量剖面只剩 1 个位置，
  **全是假的**。改写为 4 行生成器后才得到上面的真值。教训：排查用的工具本身也要被怀疑。

- **PRJNA1471705 嵌合体率异常高（2026-10-23 结案，须写进论文局限）** —— 该队列原始 ASV
  数异常地高，追下去发现：
  ```
  原始 ASV 表: 35 样本 x 123,988 ASV
  Identified 115,342 bimeras out of 123,988      ← 93% 是嵌合体
  去嵌合体: ASV 123,988 -> 8,646 | 保留 reads 31.5%
  ```
  对照 PRJEB86129：嵌合体率 **44%**、reads 保留 **94.6%**。
  **判读要克制**：最终 ASV 数 **8,646（约 247/样本）本身完全正常**，所以**不是"数据坏了
  不能用"**。真正的信号是**嵌合体占比 93%、68.5% 的 reads 被丢弃** —— 这是该队列特有的
  数据质量特征。配套证据是 `errR` 的警告
  `Self-consistency loop terminated before convergence.`（10 步未收敛），与嵌合体暴增
  指向同一原因。**不要把这个队列与其他队列同等加权**，敏感性分析中单独报告"剔除该队列"
  的结果。（是否剔除属研究决策，**先摆事实、由用户定**。）

- **杀掉"作业宿主 subshell"会让 `EXIT=` 行永远不出现（2026-10-23 实测）** —— 看门狗用
  `( Rscript ... > log 2>&1; echo "EXIT=$?" >> log ) &` 起队列，那个子 shell 的**命令行与
  看门狗本体完全一样**，所以按进程名清理看门狗时**会把它一起杀掉**。两层后果：
  (1) 杀 bash **不会**杀 R 子进程（R 照常跑完）—— 无害；
  (2) 但 `echo "EXIT=$?"` **再也不会执行**，该队列日志**永远没有 EXIT 行**。
  实测：PRJNA1028813 的 R 进程 53584 的父进程 53428 已不存在，其日志确实不会有 EXIT 行。
  两个推论：
  - **"没有 EXIT 行" ≠ "还在跑"**。`is_done()`（无 EXIT）+ `running_accs()`（无进程）
    合起来仍正确 ⇒ **系统自愈**：跑完的队列会被带缓存重跑一遍，代价极小（全阶段命中缓存），
    顺带补上缺失的 EXIT 行。**所以不需要人工归档。**
  - **任何"等它结束"的守候逻辑都不能只等 `EXIT=`**，否则失败时**静默错过**。
    `scripts/watch_first_taxonomy.sh` 用了三重判据（成功标记 / 错误标记 / **R 进程消失**），
    且只有拿到**明确的 0** 才判定进程消失 —— 进程查询失败返回空串时绝不能当成"已结束"。

- **排查进程时的"自匹配"陷阱（会数出一堆假阳性）** —— 用
  `CommandLine -like '*run_queue.sh*'` 找进程时，**过滤表达式里的字符串本身就在你自己的
  命令行里**，于是把自己也匹配进来。实测把 1 个真看门狗数成过 **8 个**，又把自己的 shell
  链数成 3 个；同一手法在数守候进程时再犯一次。
  → **对策：把搜索串拆开再拼**（PowerShell 里 `$pat='run_'+'queue.sh'`），命令行里只出现
  `run_'+'queue.sh`，不含连缀后的子串，自匹配消失。**观测手段必须先自证无污染。**

- **看门狗会重复启动队列（2026-10-22 18:35 与 2026-10-23 08:01 各实测一次，已根治）**：
  停看门狗时若只杀最外层包装 shell，`bash scripts/run_queue.sh` 本体**会活下来继续轮询**。
  10-22 那次残留下 2 个看门狗，旧的那个按**旧 `JOBS` 顺序**把 PRJNA1471705 起了起来，
  与新的那个并存 —— 表现为 `queue_status.sh` 里的"正在跑"和预期不符。
  另外 `( Rscript ... ) &` 产生的**作业宿主 subshell 会一直活着**（父进程死后变孤儿）。
  **为什么不能靠"数进程"解决**：每次轮询都会 fork 出若干命令行与看门狗**一模一样**的
  瞬时子 shell；而排查用的那条命令，**自身命令行里就含 `run_queue.sh` 这个字符串**，
  于是把自己也匹配进来。实测把 1 个真身数成过 **8 个**，后来又把"我自己的 shell 链"
  数成 3 个 —— 观测手段本身污染了观测对象。
  **根治办法（10-23 已落地并验证）**：
  1. **单实例锁 + 心跳**：`run_queue.sh` 启动时看 `results/asv/.queue_watchdog.lock/heartbeat`
     是否在 3 分钟内被写过，是则**直接退出**；否则接管并每轮刷新心跳。**自证**，不依赖外部观测。
  2. 锁里存 `/proc/$$/winpid`（msys 的 `$$` 在 Windows 侧无意义）；实测该值与
     `Get-CimInstance` 看到的 PID **完全一致**，故停的时候能精确点名。
  3. `scripts/start_watchdog.sh`（**脱离会话**启动：`nohup` + 重定向 + `disown`）与
     `scripts/stop_watchdog.sh`（`taskkill /PID x /F`，**不带 `/T`**，否则会连正在跑的
     R 作业一起杀掉）。思考清楚这一点很重要：**看门狗存在的意义就是不需要会话**，
     把它作为会话的子进程启动等于白做。
  4. `log()` 改为 `tee -a results/asv/queue.log`（脱离会话后 stdout 指向临时文件，
     会话一结束记录就找不到）。
  **验证**：重复启动被拒；进程核对恰好一个 `bash.exe scripts/run_queue.sh`，PID 与锁中 winpid 一致。

### 4.2 脚本运行顺序（依赖关系，跑错会静默产出空表）

长寿端与 AD 端各自独立上下行，两行只在交集处汇合。**交集类脚本对缺输入的处理必须是
显式报错**（`29_intersect_species.py` 与 `25` 都已如此），因为"少跑一步"的典型症状不是
报错而是产出一张列不全或行数为 0 的表。

```
长寿端                          AD 端
01_gmlp_prepare                 10_ena_fetch → 11_parallel_download
02_gmlp_differential            21_build_manifests
04_gmlp_longitudinal            22_dada2_denoise.R  ← 峰值内存, 受 4.1 的锁+内存闸保护
05_gmlp_harmonize               23_ad_differential
15_gmlp_species_prepare         24_ad_meta            ← 可 --cohorts/--min-cohorts 做敏感性
16_gmlp_species_differential    26_species_level      ← 需 22 产出 asv_table/taxonomy
        │                       27_asv_qc / 28_amplicon_type_qc
        └────────┬───────────────┘
        25_intersect_candidates      (属水平, 需 gmlp_genus_stats_harmonized + ad_meta_genus)
        29_intersect_species         (种水平, 需 gmlp_species_stats + ad_meta_species;
                                      可选读取 intersect_quadrant.tsv 做属水平交叉核对
                                      —— 故 29 应在 25 之后跑, 否则少一列核对信息)
        30_mr                        (独立, 只依赖 MiBioGen 工具变量 + Bellenguez 结局)
        31_mr_integrate              (需 30 的输出; 不依赖 AD 端, 可与 DADA2 并行)
        40_figures → 50_report
```

两个命名实现**只有一份**：`scripts/python/_taxon_names.py`。15/26/29 都用显式路径
importlib 加载它（脚本以 `python -I` 运行，`-I` 连带 `-P`，**不把脚本所在目录加进
sys.path**，所以不能写 `from _taxon_names import ...`）。改动这套规则后必须**同时重跑
15 与 26**，否则两端种名不同源，29 的交集会静默变小。

## 5. 已发现的关键信号（Phase 1 初步）

- 155 个属通过丰度/流行度过滤（>10% 样本检出且均丰度>1e-4）。
- 百岁 vs 66-85：**95 个属**在性别/BMI/高血压校正后仍显著。
- 长寿富集（含年轻态）：`Odoribacter`、`Butyricimonas`、`Alistipes`、`Intestinibacter`、`Parabacteroides`、`Desulfovibrio`、`Eisenbergiella`、`Cloacibacillus`、`[Clostridium] innocuum group`、`Ruminococcaceae UCG-004`、`Bilophila`、`Sutterella`、`Turicibacter`、`Marvinbryantia`、`Terrisporobacter` 等。
- 百岁耗竭：`Faecalibacterium`、`Agathobacter`、`Fusicatenibacter`、`Erysipelotrichaceae UCG-003`、`Ruminococcaceae UCG-013/014`、`Subdoligranulum`、`Coprococcus 2`、`Veillonella`、`Prevotella`、`Bifidobacterium` 等。
- 非单调现象：`Sutterella`、`Bilophila`、`Parasutterella`、`Butyricimonas` 在青年与百岁两端均高、中年段低（与原文"85 岁后多样性回升"一致），是"年轻态"叙事的核心证据。

> 注：`Faecalibacterium` 在百岁老人中降低，与"益生菌常识"相反，但与原文结论一致；解释需谨慎（可能与该属在广西人群的种水平构成有关），Phase 4 种水平分析重点核查。

### 5.1 种水平（Phase 4 长寿端，已完成）

**可分析量**：997 样本 × 936 种中，只有 **156 个**通过（检出率 ≥10% 且均丰度 ≥1e-4），
其中**真双名仅 44 个**（另 group 8、属内残差 104）。这是硬约束，措辞必须保守：
所谓"特殊菌种"里能落到真正物种名上的只有 44 个候选，交集时须按 tier 分层报告。

**稳健性**：156 个可分析种里，主对比显著的种中 **104/119（87%）** 在两个可分析的健康状况
分层（H、LH）方向一致；种级方向 vs 属级方向一致率 **80.6%**（用与 Phase 3 取交集**完全相同**
的 `canon()` 归一化，否则会因方括号/`group` 后缀/下划线处理不同而虚低）。

**核心发现——U 型"年轻态保留"扩展到了种水平**：`Parabacteroides sp.`、`Intestinibacter sp.`、
`Butyricimonas sp.`、`Oscillibacter sp.`、`Odoribacter sp.`、`Turicibacter sp.`、
`Sutterella sp.`、`Bilophila sp.`、`Alistipes sp.`、**`Bacteroides uniformis`** 在
20-44 与 100-117 **两端都高于** 66-85 组。这与属水平的非单调现象互相印证，是本课题
"长寿 ≠ 单纯抗衰老，而是保留青年态"叙事的最强证据。

**百岁特异性富集（不在青年端升高）**：`Bacteroides fragilis`（+2.63 CLR，FDR 1.3e-4，
ρ=+0.17）、`Clostridium perfringens`（+1.87，ρ=+0.18）、`Eisenbergiella sp.`（+1.35，
ρ=+0.26）、`Clostridium innocuum group`、`Eubacterium brachy group`。

> 解读风险：`B. fragilis` 与 `C. perfringens` 富集方向反直觉（前者常被认为有益/条件致病，
> 后者是经典致病菌）。可能的解释是广西长寿人群的**菌株特异性**（如产肠毒素型 vs 非产毒型、
> 不同荚膜血清型）与人群饮食背景，这正是 Phase 4b WGS 存在性核查与 Phase 6 机制推测要处理
> 的问题，**不能**仅凭 16S 种级丰度下结论。

### 5.2 结论强度分级（写报告时按此措辞）

| 强度 | 判据 | 例子 |
|---|---|---|
| 强 | 真双名 + 两端一致 + 分层稳健 + FDR<0.05 | `Bacteroides uniformis`（年轻态保留） |
| 中 | `<属> sp.` 级别 + 分层稳健 | `Odoribacter sp.`、`Bilophila sp.` |
| 弱（仅作线索） | 真双名但属级方向相反，或仅单侧显著 | `B. fragilis`、`C. perfringens`（需 WGS/MR 支持） |

## 6. 待定/风险

- 中国 AD 16S 队列的原始数据是否可下载、元数据是否完整 → **已解决**：4 个肠道队列全部可下载、
  标签全部核验，286 例（143 AD vs 143 对照）进 meta 分析。
- **扩增子类型与原记录不符的风险已排除**：手上有 ENA 元数据不能信——PRJNA1090543 的
  "78 AD vs 78 对照 / V4" 就是错的（实为 39 vs 39 的 16S 子集，区域 V3–V4，另一半是 ITS）。
  所有类型/区域结论一律以 reads 序列证据为准（`results/tables/amplicon_type_per_run.tsv`）。
- **GMLP 种水平可比性 → 已实质解决，但降级为"属内映射为主"**。原判断（GMLP 种名来自作者
  注释、AD 端来自 SILVA 138.1，种级不可比）在 Phase 4 被推翻一半：GMLP 随论文提供的
  LEfSe 表本身就是**种水平**丰度表（1638 特征 × 997 样本），经 `15_gmlp_species_prepare.py`
  归一化后可命名对比。归一化结果 410 真双名 / 37 group / 1114 仅到属 / 77 未定，两道独立
  审计确认无占位词残留的假种名，命名规则集中在 `_taxon_names.py` 供两端共用（见 Phase 4）。
  **剩下的真实局限**：① 归一化后只有 44 个真双名进入可分析集，交集主体仍靠属内映射，
  故 `29_intersect_species.py` 分 `binomial` / `genus_remainder` 两层报告；
  ② 125/1638 个特征的"属名"其实不在 GMLP 属清单内（多为科级名如 Ruminococcaceae 34、
  Lachnospiraceae 14，或 RDP 分支名如 W5053、F0332、TM7），靠 `genus_in_vocab` 列单独处理。
  这两条须在论文中明确写出。
- **GMLP 种表每样本行和中位仅 0.46（不是 1）**：该表只含约 46% 的群落丰度，是作者为 LEfSe
  比较筛过的子集。故其丰度阈值与全群落表的含义不同，**不能**与 AD 端相对丰度直接比大小，
  只能比方向与效应量。这一条极易被误当成"归一化没做完"的 bug，必须在 Methods 里说明。
  （同理，AD 端 DADA2 输出的是完整群落相对丰度，两侧的 "1e-4 均丰度" 阈值不等价。）
- **质量字符恒定队列（2026-10-22 更正）**：原文写"仅 PRJNA1090543 恒定、其余队列已核验正常"，
  **实测是错的** —— **PRJNA1028813（Astana）同样是恒定质量**：日志 `质量分: 1 个取值,
  最常见占 100.0% -> 恒定质量(无质量信息), 切换 USE_QUALS=FALSE`。两个队列都须
  `USE_QUALS = FALSE`。
  已不再依赖人工判断：`22_dada2_denoise.R:226` 的 `detect_flat_qual()` 会**自动**探测并切换
  （指纹里含 `USE_QUALS`，所以切换后缓存自动失效重算），日志里会打印"质量分: N 个取值"，
  逐个队列可核。**副作用**（须写进 Methods）：`USE_QUALS=FALSE` 时 `maxEE/truncQ` 不再起作用，
  故这两个队列几乎没有质量过滤 —— PRJNA1028813 保留率 **97.8%**、PRJNA1471705 为 85.3%，
  截断也按 Q 自适应而实际不截断。新增队列仍应先跑 `_dbg_qual.py` 看 Q 取值个数，
  否则会撞上同一个伪装成 `Error matrix is NULL` 的失败。
- PRJEB86129 是唯一 V4 队列（102 例，占 meta 的 36%）：若 V4/V3–V4 混跑导致异质性高，
  需报告"仅 V4"与"仅中国队列"两组敏感性结果，避免结论被单一队列的化学差异驱动。
- 无广西 AD 队列 → 地域性只能由广西长寿端承载；"广西 AD 特有益生菌"这类说法**不能**由
  本分析直接支持，只能支持"广西长寿相关 + AD 相关"的候选菌，措辞需严格。
- MR 采用欧洲人群 GWAS，外推到广西人群存在局限，需在讨论中说明（可补东亚 AD GWAS 敏感性分析）。
- 可选 Scope 扩展：PRJNA1090543 的真菌 ITS 半边（家族性 AD 39 vs 家族性对照 39）数据已在本地，
  可另做一套 AD 肠道**真菌组**分析（需 UNITE 参考库）。属新增分析范围，在属/种主线完成后再决定。