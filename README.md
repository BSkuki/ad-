# 广西长寿人群—阿尔茨海默病脑肠轴候选菌群的跨队列交集解析

以**广西长寿人群**作为保护性极端表型的天然锚点，与公开的**阿尔茨海默病（AD）肠道菌群队列**做双端交集，
再用两样本孟德尔随机化为候选菌补因果方向证据。

本仓库是大学生创新创业训练计划（大创）项目的**完整可复现产物**：全部代码、参数、
中间缓存、结果表与图件。原始测序数据与公共参考库不入库（体积原因，可重新下载，见
「数据来源与重新获取」）。

---

## 一、结论摘要

| 环节 | 结果 |
|---|---|
| 长寿端（GMLP，广西，1575 人 / 297 位百岁老人） | 148 个属进入 signature 分类：百岁富集 15、百岁耗竭 43、青年同向升高 24、青年同向降低 18、不显著 48 |
| 疾病端（3 个公开 AD 16S 队列，215 例 = 102 AD vs 101 对照 + 12 MCI） | 统一流程重处理后，121 个属可做跨队列随机效应 meta |
| 跨队列 meta（属水平） | **0 个属通过 FDR < 0.05**（中位 I² = 0，即队列间方向高度一致但效应量小） |
| 两端交集 | 148 × 121 → **86 个属两端匹配** |
| 候选清单 | 候选保护菌 **12**、候选风险菌 **12**（**假设生成清单，非结论**） |
| 富集检验 | 保护候选 vs AD 耗竭属：Fisher OR = 0.80，**p = 0.65（不显著）** |
| 孟德尔随机化 | 211 个 taxon 全部有工具变量，198 个可检验、2136 个 SNP–taxon 对、中位 F = 21.5；**0 个通过 FDR** |

> **本项目的核心产出是"方法学 + 可复现管线"，不是阳性结论。**
> 上面两处阴性结果（meta 与 MR 均无 FDR 显著项）是如实报告的：公开数据在属水平上
> 不支持"单个菌属稳定区分 AD"，这本身是对当前文献中大量小样本阳性报道的一个校正。
> 候选清单只作后续验证的假设来源。

作为中国**广西**这一地区的特异性探索：公开数据库中**不存在广西 AD 患者肠道菌群队列**，
本项目用「广西长寿端 × 非广西 AD 端」的交集来规避这一缺口，并把该设计选择
写成方法学贡献而非局限。

---

## 二、目录结构

```
scripts/
  python/     01–60  主流程（数据准备 → 差异分析 → 交集 → MR → 出图 → 报告）
  R/          22      DADA2 去噪与分类注释；90–103  参考库/内存/种子确定性的实测脚本
  scratch/           申报书生成与质检工具（gen_proposal.py / qa_proposal.py）
  guard_oom.sh       内存看门狗（见「已知限制」第 4 条）
  run_queue.sh       队列串行调度
docs/
  ANALYSIS_PLAN.md           分析方案（含所有范围修订的论证与实测数据）
  PROGRESS_REPORT_2026-10-22.md  进度报告（含失败记录与方法学实测）
metadata/gmlp_metadata.tsv   长寿队列元数据
results/
  asv/<accession>/           DADA2 去噪 + 注释结果（asv_table / taxonomy / genus_relab / read_tracking）
  asv/<accession>/.cache_*/  去噪与注释缓存 ← **重跑时直接命中，不会重算**
  tables/                    全部统计结果表
  mr/                        孟德尔随机化结果
  figures/                   图件（含技术路线图）
  report/REPORT_zh.md        中文报告
  logs/                      运行日志
  项目申报书_广西AD脑肠轴_20261025.docx  大创申报书成稿
refs/skill_zLanqing/         学术写作技能包（写作规范与编辑原则）
```

---

## 三、复现步骤

环境：Windows 11，R 4.3.3，Python 3，12 核 / 15.2 GB 内存。
R 包安装见 `scripts/R/00_install_R_packages.R`（日志 `results/logs/00_R_install.log`）。

按编号顺序执行 `scripts/python/01…50`，其中 **`22_dada2_denoise.R` 是全流程唯一的重计算瓶颈**
（分类注释已 4/4 因内存失败，最终用**压缩参考库 + 6 线程**才通过，见 `docs/ANALYSIS_PLAN.md`）。

**若只想复现统计与图件**：`results/asv/*/.cache_*` 与各队列的 `*.tsv` 都在库里，
从 `scripts/python/23_ad_differential.py` 起跑即可，无需重跑去噪（省约 3 小时/队列）。

**重跑单队列**（缓存命中即跳过已完成步骤）：

```bash
Rscript scripts/R/22_dada2_denoise.R <ACCESSION> --threads 6 --min-ram 6
```

> 内存看门狗是**必需**的，不是可选项：本机在队列运行期间空闲内存多次掉到 2 GB 以下，
> 曾导致分类注释以 `Error: Memory allocation failed` 失败。
> 用法 `bash scripts/guard_oom.sh <命令匹配串> [阈值MB=1200] [轮询秒=10]`。

---

## 四、数据来源与重新获取

### 已入库（重算不便宜，故保留）

- 3 个核心 AD 队列的去噪缓存与结果表：约 26 MB
- PRJNA1028813 的**去噪缓存**（13 MB）：该队列已移出核心分析（每样本 ASV 数 877，
  是其余队列 38/145/247 的 4~23 倍，为 dada2 未收敛的特征），**保留为可选补充队列**，
  日后加入约 3 小时、完全可逆

### 未入库（体积大或可重新下载）

| 内容 | 体积 | 重新获取 |
|---|---|---|
| `data/public/raw/**` | 数 GB | ENA/SRA，见 `metadata/` 与 `results/tables/ena_run_meta.tsv` |
| `data/public/ref/**` | ~700 MB | SILVA 138.1 SSURef NR99；`scripts/python/20_silva_reformat.py` 重排版；压缩参考库由 `35_/36_build_compressed_ref*.py` 生成 |
| `data/mr/GCST90027158_AD_h.tsv.gz` | 1.09 GB | GWAS Catalog（Bellenguez et al. 2022） |
| `data/mr/MiBioGen_TopHits_p0.001.txt` | 113 MB | MiBioGen 联盟（Kurilshikov et al. 2021） |
| `tools/Miniforge3.exe` | 144 MB | 官方下载 |
| `results/asv/*/filtered*/` | 1.44 GB | `22_dada2_denoise.R` 的 filterAndTrim 输出，按样本重跑即得（依赖上游原始数据） |
| `results/asv/probe/**`、`_ref*.fa` | ~530 MB | 内存探针的临时产物，无保留价值 |

> **超过 GitHub 单文件 100 MB 硬上限的文件全部被 `.gitignore` 排除**，
> 这也是它们不入库的硬性原因，不只是"为了小"。
> 入库后仓库约 **59 MB / 272 个文件**，最大单文件 7.2 MB。
>
> ⚠️ **若要完整保全"连原始数据也不需重下"**：`data/`（5.2 GB）与
> `results/asv/*/filtered*/`（1.44 GB）需要另存（移动硬盘 / 学校网盘 / Zenodo）。
> 只靠本仓库，重跑去噪需先从 ENA/SRA 重新下载原始 fastq —— 但**去噪与注释的缓存
> 和全部结果表都在库里**，最贵的那一步（分类注释，4/4 曾因内存失败）不会重演。

### 队列出处

| Accession | 队列 / 地区 | 分组 | 16S 区域 | 文献 |
|---|---|---|---|---|
| — | GMLP，广西，中国 | 1575 人 / 297 百岁 | — | Pang S, et al. *Nat Aging* 2023;3(4):436-449 |
| **PRJEB86129** | 波多黎各大学 | 51 AD vs 51 对照 | V4 | Sepúlveda-Rivera V, et al. *Sci Rep* 2025;15(1):28505 |
| **PRJNA1090543** | 浙江大学，中国 | 39 AD vs 39 对照 | V3–V4 | 未公开发表（156 run 中仅 78 个为 16S） |
| **PRJNA1471705** | 丽水学院，浙江，中国 | 12 AD / 12 MCI / 11 对照 | V3–V4 | 新投稿 |
| ~~PRJNA1028813~~ | Astana，哈萨克斯坦 | 41 AD vs 42 对照 | V3–V4 | Kozhakhmetov S, et al. *Int J Alzheimers Dis* 2024;2024:9741811（**移出核心**） |
| PRJNA1129202 | Arizona，美国 | 脑组织，**非肠道** | — | Jones TB, et al. *Brain Sci* 2024;14(7):677（**排除**） |

---

## 五、已知限制

1. **没有广西 AD 患者菌群队列**。公开库中不存在（已用 Europe PMC 与 ENA/SRA 全库检索确认）。
   本项目用「广西长寿端 × 非广西 AD 端」的交集绕开，但两端人群不同源，这是设计的固有代价。
2. **AD 队列缺协变量**。下载的元数据只有样本编号与分组，无年龄/性别/BMI，
   故无法校正混杂，也没做协变量敏感性分析。
3. **高变区不一致**：1 个 V4 队列 + 2 个 V3–V4 队列，统一重处理但无法完全消除区域差异。
4. **孟德尔随机化的外推局限**：MiBioGen 与 AD GWAS 均为欧洲人群，东亚结论未必成立；
   且菌群 GWAS 分辨率有限，进入检验的属数量受限。
5. **分类注释在属水平饱和**：属注释率 100%，但种水平跨库名称对齐率有限
   （`results/tables/genus_name_overlap_summary.tsv`、`intersect_species_summary.tsv`），
   菌株水平在本数据上不可分辨。
6. **两处阴性结果如实报告**（meta 与 MR 均无 FDR 显著项）。候选菌清单是假设生成，
   不是可直接用于干预的靶点，需湿实验验证。

---

## 六、引用

若使用本仓库的管线或结果，请引用对应的原始队列文献（见上表）以及本项目：

> 项目申报书：`results/项目申报书_广西AD脑肠轴_20261025.docx`

参考文献题录已逐条经 Europe PMC / Crossref API 核验，核验脚本与日志见
`scripts/scratch/verify_refs*.py`、`refs_verified.tsv`、`refs_log*.txt`。