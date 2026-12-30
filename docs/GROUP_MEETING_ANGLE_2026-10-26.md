# 组会切入点备忘：广西 AD–脑–肠轴候选菌

日期：2026-10-26　｜　依据：本项目全部结果表 + Europe PMC / UniProt / ENA / LPSN / GTDB 实测

---

## 0. 一句话结论

**能做，但项目的立论重心要换。** 有价值的不是"找到某个保护菌"（三个 AD 队列 meta 与 MR
均 0 个 FDR 显著，Fisher OR 0.80 / p = 0.65），而是**一批可复现的阴性结果 + 一条方法学主张**：
菌群—AD 关联在**属水平不可重复**，而不可重复的原因有一部分是**可测量的技术因素**
（高变区选择、检出地板、属内种间方向相反）。这个立论有独立文献背书（见 §2），
不是自我开脱。

**候选清单里真正值得投入湿实验的只有 2 个属**（§4），其余要么名字落不到 taxon、
要么检出率在地板上、要么坑已被占。

---

## 1. 分类学核验（决定"能不能买、能不能培养、能不能设计引物"）

走 NCBI 同一套 taxid 体系（UniProt taxonomy = NCBI 全量导入；ENA 做第二源/含异名端点）。
逐条落盘：`results/tables/candidate_taxonomy_check.tsv`（45 条 = 24 属 + 21 种）。

**24 个属候选里，5 个（21%）没有有效发表的名字：**

| 名字 | 实情 | 能否做湿实验 |
|---|---|---|
| `CAG-56` | 不是 GTDB 名，是**共丰度组基因组 bin**。UniProt 对应 `Firmicutes bacterium CAG:56`（taxid 1263031，parent = "unclassified Bacillota"，**连科都没定**） | ❌ 只能当序列 bin |
| `Lachnospiraceae FCS020 group` | 纯占位（clone-group 编号），GTDB/LPSN 均无 | ❌ |
| `GCA-900066575` | 占位（来自未培养基因组登录号形态），两库均无 | ❌ |
| `Clostridium sensu stricto 1` | SILVA 里 *Clostridium* 属内的**受限分支**，全属是 taxid 1485，但 "s.s. 1" 无对应 taxon | ⚠️ 只能按组处理 |
| `[Eubacterium] nodatum group` | 核心种是有效名 `Eubacterium nodatum`（ATCC 33099，IJSB 1980;30:163-169，**Risk group 2 / human pathogen**），但 "Eubacterium" 是极度多系的垃圾桶属，方括号即此意 | ⚠️ 可指名，但属名无系统发育意义 |

另有 `[Ruminococcus] gauvreauii group`：种是有效名（LPSN correct name，Oscillospiraceae，Risk 1），
但 GTDB 已把它放进 `Ruminococcus_G`（≠ 真 Ruminococcus），方括号即此意。
**"已改名 Blautia gauvreauii" 的说法不成立**——Europe PMC 查该名 hitCount = 0。

**能干净落到 taxon 的 19 个属**（含 taxid）：Odoribacter 283168、Alistipes 239759、Bacteroides 816、
Butyricimonas 574697、Parabacteroides 375288、Intestinibacter 1505657、Parasutterella 577310、
Turicibacter 191303、Terrisporobacter 1505652、Barnesiella 397864、**Romboutsia 1501226**、
Holdemanella 1573535、Solobacterium 123375、Streptococcus 1301、Megasphaera 906、
Bifidobacterium 1678、Faecalitalea 1573534、Flavonifractor 946234、Sellimonas 1769710。

**种水平更差**：21 个种候选只有 **8 个真双名**（Bacteroides uniformis 820、B. thetaiotaomicron 818、
Bifidobacterium dentium 1689、B. longum 216816、Akkermansia muciniphila 239935、
Lactobacillus gasseri 1596、Streptococcus anginosus 1328、Eubacterium limosum 1736）；
其余 13 个是 `X sp.`（属内未定种，11 个谱系带未培养/未分类节点）或占位名。

> 方法学备注：ENA 的 `scientific-name` 端点**不是** NCBI 全量镜像
> （它把 *Clostridium innocuum* 判为不存在，NCBI 现行名是 `[Clostridium] innocuum` taxid 1522），
> 故脚本改用 `any-name` 端点。"查不到"与"存在但分类学有争议"必须分开报。

---

## 2. ⚠️ 最重要的一条：有人独立挑战"属水平分析"本身

> Fan KC, Lin CC, Chiu YL, Koh SH, Liu YC, Chuang YF.
> *Compositional and functional gut microbiota alterations in mild cognitive impairment:
> links to Alzheimer's disease pathology.* **Alzheimers Res Ther 2025;17(1):122.**
> doi:10.1186/s13195-025-01769-9（被引 15；119 MCI + 320 对照，MetaPhlAn4 鸟枪法）
>
> 摘要原文：*"species within the same genera, such as Bacteroides and Ruminococcus,
> showed opposing effects, while Akkermansia muciniphila correlated with reduced amyloid burden,
> suggesting a protective role. … **Our findings challenge genus-level microbiome analyses,
> revealing species-specific modulators of AD pathology.**"*

**它直接质疑本项目"属水平跨队列交集"的框架。** 组会上必须主动摆出来，理由有三：

1. 这是**别人**的结论，不是我们的辩解；
2. 它同时解释了本项目两处阴性（0/121 属通过 FDR、0/198 taxon 通过 MR）——
   属水平本身就是噪声平均后的稀释；
3. 它把项目的**方法学主张**从"我们没做出阳性"升级为"**属水平这条路本身不可重复，
   且我们量化了其中一个可修正的技术原因**"。

**建议的立论改写**（一句话）：
> 现有 AD–菌群关联研究以属水平为主，而属水平关联跨队列不可重复；
> 本项目用统一流程重处理 3 个 AD 队列（215 例）复现这一不可重复性，
> 并量化高变区选择与检出地板两个可测量贡献。

---

## 3. 检出地板：风险清单的结构性弱点

自家数据（`gmlp_genus_stats_harmonized.tsv`，1575 人 / 297 百岁，4 个年龄层）：
风险候选的 `mean_relab` 普遍在 **1.7e-4 ~ 1.3e-3（0.017%~0.13%）**，`prevalence` 多在 19%~43%。

| 风险候选属 | prevalence | mean_relab | 百岁 CLR | FDR (百岁 vs 66–85) |
|---|---|---|---|---|
| Solobacterium | 19.4% | 1.7e-4 | −2.670 | 1.21e-04 |
| Sellimonas | 21.1% | 6.3e-4 | −1.681 | 1.45e-02 |
| Faecalitalea | 28.3% | 2.9e-4 | −2.365 | 1.93e-02 |
| Megasphaera | 29.7% | 1.3e-3 | −1.859 | 2.90e-03 |
| Gemella | 35.6% | 1.9e-4 | −2.756 | 5.02e-06 |
| Holdemanella | 42.1% | 4.2e-3 | −1.596 | 1.33e-05 |
| Akkermansia | 43.2% | 1.7e-2 | −1.401 | **9.35e-02（不显著）** |

对照——保护候选明显更"扎实"：

| 保护候选属 | prevalence | mean_relab | 百岁 CLR | FDR |
|---|---|---|---|---|
| Romboutsia | **89.4%** | 1.95e-2 | 3.862 | 2.26e-04 |
| Odoribacter | **68.6%** | 1.88e-3 | 1.802 | **2.98e-22** |
| Intestinibacter | 61.8% | 3.50e-3 | 2.206 | 3.41e-13 |
| Turicibacter | 59.9% | 1.91e-3 | 0.923 | 1.29e-06 |

**含义**：一个只在 21% 的人里检出的属，其"百岁老人中显著降低"是由少数样本驱动的。
此类条目不能作为干预靶点，只能作为假设。
（参照：全部 148 属中 85 个 prevalence < 50%，故"低检出"本身不异常；
异常的是**低检出 + 被当成靶点**。）

---

## 4. 两支清单各自的真实状况

### 4.1 保护菌侧：收敛到 2 个属

判据 = 分类学可命名 × 长寿端 FDR < 1e-5 × 年龄与健康双校正后存活 × AD 端检出落差小 × 文献空白。

| | 属 | 理由 |
|---|---|---|
| 🥇 | **Odoribacter**（*O. splanchnicus*） | 机制最厚——四条独立通路：GDP-L-岩藻糖→eIF4E→ABCB1(P-gp)（Nat Commun 2025;16:10665，人体队列+小鼠）、口服活菌降琥珀酸（Microbiome 2022;10:135）、LCA→NETs（Adv Sci 2025）、胞外囊泡抗炎（Mol Med 2025）。**AD 侧严格检索仅 1 条纯相关性人群研究，零动物实验、零临床试验。** taxid 283168，名字有效，可培养可买。广西侧有锚点（长寿家系中随增龄富集，Gut Microbes 2022;14:2107288） |
| 🥈 | **Intestinibacter**（*I. bartlettii*） | 空得最干净（长寿 0 / AD 0 / NGP 1）。前瞻队列方向有利：Mol Psychiatry 2024;29:3064-3075 原文 *"Future cognitive decline associated with … lower relative abundance of **Intestinibacter**"*。机制钩子现成：Gut Microbes 2026;18:2689610 原文 *"high-capacity production was confined to the acetogens Blautia hydrogenotrophica and **Intestinibacter bartlettii**"*，**且该文已做 I. bartlettii 无菌鼠单定植**，模型可复用；而 IAA→AhR→CLDN10 通路刚被广西科学院自己验证（iMeta 2026;5:e70134） |
| 🥉 | **Barnesiella**（*B. intestinihominis*） | 唯一"有 AD 邻近人群证据 + 无干预研究"的中间档：Framingham 972 人显示其下降与脑小血管病负荷、执行功能下降相关（Sci Rep 2023;13:13622）；已有无菌鼠 S7 七菌定植范式（Gut Microbes 2023;15:2282796）。风险：长寿侧严格 0 条，广西侧要自己补 |

**明确别碰**：Bacteroides（24795 条；B. thetaiotaomicron 单定植测 AD 表型已做完，
Microbiol Spectr 2026;14:e0074425；B. fragilis 加重 Aβ 斑块已发表，Nat Commun 2024;15:3872）、
Alistipes（已被两家当 NGP 做；广西核心属已被广西大学组发在 Nutrients 2023;15:1609）、
Parabacteroides（见 §4.2）、Parasutterella（Gut 2026;75:920-936 无菌鼠单定植证明
*P. excrementihominis* 经 NETosis **加重**结肠炎/肠癌，作保护菌立论有方向性风险）、
Terrisporobacter（AD/长寿/NGP 严格检索全 0~1 条，连机制都空白）。

### 4.2 一个必须讲清的方向问题：Parabacteroides

> Cox TO, et al. *Intestinal interoceptive dysfunction drives age-associated cognitive decline.*
> **Nature 2026;652(442-450).** doi:10.1038/s41586-026-10191-6
>
> 摘要原文：*"accumulation of gut bacteria that produce medium-chain fatty acids,
> such as **Parabacteroides goldsteinii**, can drive peripheral myeloid cell inflammation
> through **GPR84** signalling… phage targeting of Parabacteroides"*

**属实，而且是因果实验**（噬菌体靶向 + 遗传手段）。但分寸要准：
钉住的是**种**（P. goldsteinii，且限定产中链脂肪酸的表型），**不是整个属**。
我们自己的数据里 Parabacteroides 是百岁富集（CLR +1.381，FDR 4.5e-16）。
**这两件事同时成立**，恰好证明属内种间异质性：该属内 P. distasonis、P. merdae 被报有益，
P. goldsteinii 被证有害。**不要写成"Parabacteroides 不行"。**

### 4.3 风险菌侧：12 个候选没有一个通过筛选

三类问题：

1. **名字落不到 taxon**：CAG-56、Lachnospiraceae FCS020 group、GCA-900066575（§1）
2. **检出在地板上**：7 个 prevalence < 50% 且 mean_relab < 1.3e-3（§3）
3. **属级证据自相矛盾**：
   - **Bifidobacterium**：唯一的直接支持来自一篇 MR
     （J Alzheimers Dis Rep 2026;10:25424823261422629），
     该文原文把 *Bifidobacterium*、*Prevotella* 判为"升高 AD 风险"，
     却把 **Pseudomonas aeruginosa 判为降低 AD 风险**——同一篇内自相矛盾；
     且它列的 taxa 是 GTDB 风格占位名（`Citrobacter A`、`Clostridium E sporosphaeroides`、
     `Eubacterium R`、`Paenibacillus J`），最终只有 14 个 taxon 进入分析。
     反向证据：Bifidobacterium 缺失**诱导** AD 样病变（NPJ Sci Food 2026;10:174）。
   - **Akkermansia**：我们数据里 FDR = 0.094，**不显著**；而主流说法是
     "在健康百岁老人中富集"（Aging Cell 2026;25:e70702）。**标注为"风险"证据极弱。**
   - **Lactobacillus gasseri**：直接文献全部指向保护
     （L. gasseri MG4247 缓解 LPS 诱导认知障碍，Behav Brain Res 2026）→ MR 假阳性。

   **注意**：Bifidobacterium 在我们的设计里**不是**年龄效应——
   对照是**同地区 66–85 岁老人**而非年轻人，其 CLR 为 1.220 vs 百岁 −0.011
   （差 −1.231，FDR 4.78e-03），4 个年龄层单调下降（1.603 → 1.220 → 1.317 → −0.011）。
   所以"百岁老人 Bifidobacterium 更低"在本队列内成立。
   但**这仍不能推出它是 AD 风险菌**——属内 B. dentium 是 Risk 2 病原、
   B. longum 是 Risk 1，属级合并把两种信号搅在一起。

**有真实病原学支持的（可作切入点）**：Megasphaera、Streptococcus anginosus、
Solobacterium（口腔机会致病菌，口-脑轴方向）、Flavonifractor、Gemella、Eubacterium nodatum
——LPSN Risk group 2 + 临床病例报道。但**它们同时都在检出地板上**，
所以只能从"口腔—脑轴"或"机会感染"角度切入，不能从"菌群丰度"角度。

---

## 5. 广西科学院的定位问题（必答）

**你记的那篇"广西科学院的 Nature 文章"确实存在，就是本项目在用的数据集：**

- **Nature Aging 2023;3(4):436-449**（Pang S 等，DOI 10.1038/s43587-023-00389-y，被引 130）
  作者单位含 **"State Key Laboratory of Non-food Biomass and Enzyme Technology,
  Guangxi Academy of Sciences, Nanning"** 与
  **"The Grand Health Industry Research Institute, Guangxi Academy of Sciences"**。
- 同批人 2026 年又发 **iMeta 2026;5(3):e70134**（作者串含 Pang SF、Luo WF，
  单位含 "Institute of Biological Science and Technology, Guangxi Academy of Sciences"），
  机制为 **C. scindens 经 AMIE/ALDH 从色氨酸产 IAA → 激活 AhR → 上调 CLDN10 → 修复老龄鼠肠屏障**。

**两点分寸**：
1. iMeta 2026 的摘要**未写明队列地点**，虽作者与单位高度重叠，**不能断言是同一队列**（未读全文）。
2. **C. scindens 属 Clostridium cluster XIVa，不是我们清单里的 "Clostridium sensu stricto 1"**
   ——该文**不构成**我们候选菌的证据。这一条组会上会被问，必须先分清。

另有一个**不同的**广西组：**Nutrients 2023;15(7):1609**（广西大学 + 广西质检院），
135 份广西样本筛出 5 个核心长寿属（含 Alistipes、Bacteroides）。

**结论**：广西长寿菌群空间有主场团队。任何切入应定位为
**"补他们没做的（Odoribacter / Intestinibacter / Barnesiella 三个空白属）"**，
而非"做他们做过的（Alistipes / Bacteroides / Clostridium）"。

---

## 6. 两个方向冲突（组会需主动交代）

| 冲突 | 证据 | 处理 |
|---|---|---|
| **Parabacteroides / Butyricimonas 方向相反** | 广西巴马 2015（J Microbiol Biotechnol 2015;25(8):1195-1204，被引 129）原文：*"**Parabacteroides, Butyricimonas** … was significantly **less** in centenarians"*。但**我们自己**的数据是百岁富集（Parabacteroides +1.381 / FDR 4.5e-16；Butyricimonas +2.287 / FDR 1.9e-17） | **是队列之间的矛盾，不是我们算错**。两个都是广西队列却方向相反（2015 用早期测序平台与不同年龄分组）。这正好是"广西长寿菌群结论尚未收敛"的证据，也是项目存在的理由 |
| **高变区检出偏倚** | `genus_relab.tsv` 中位属检出率：V4 队列 49.0% vs V3–V4 队列 17.8%，在 173 个共有属上相差 **2.8 倍**；6 个候选 ≥3 倍落差，10 个 <1.5 倍 | 分为"区域稳健"与"区域敏感"两组分别汇报。这是可**实测修正**的技术因素——把 V3–V4 读长裁剪到 V4 区间重跑，看高落差属的检出率是否回到 V4 队列水平 |

（另：我曾假设风险候选更受区域偏倚影响，Mann-Whitney U = 66.0，z = −0.35，**p = 0.729**，
**假设不成立**，已撤回。属 12 vs 12 小样本上的模式匹配。）

---

## 7. 两个切入点，以及推荐

### 方案 A：区域裁剪再分析实验（方法学，可实测）
在同一批 V3–V4 样本上，把读长计算裁剪到 V4 区间后重跑，检验那 6 个高落差属的检出率是否升到 V4 队列水平。
- 现成资产：`silva_138.1_dada2_train_V3V4.fa.gz`、`..._V4.fa.gz`、
  原始数据 447 M + 342 M、`scripts/python/32_trim_ref_region.py`
- 优点：**假说可被证伪**（检出率不升 = 区域不是主因，也是结论）；完全在现有数据内；
  直接对上 §2 的方法学主张
- 缺点：需要重跑去噪（约 3 小时/队列，缓存可命中部分步骤）

### 方案 B：方法学综述
题：**"16S 高变区选择与检出地板如何影响菌群—疾病关联的可重复性"**
- 素材：本项目 3 个 AD 队列的 0/121 FDR、0/198 MR、Fisher OR 0.80 / p = 0.65、
  2.8 倍区域落差、属内种间方向相反（Fan 2025 独立背书）、
  风险清单在地板上、Bifidobacterium 属级合并问题
- 优点：**大创一年期可完成**，不需要湿实验经费；且立论有独立文献支撑
- 缺点：需要广泛检索，工作量在写作而非计算

### 推荐
**两条一起做，但分工不同：**

- **大创项目主体 = A + B**。一年期、无湿实验经费的条件下，这是唯一能做完且有产出的组合。
  A 提供原创数据，B 提供框架。申报书现有的生物信息学主体不需要推翻，
  只需把"找保护菌"的表述改成"量化属水平关联不可重复的原因"。
- **组会讲的"深入研究方向" = Odoribacter / Intestinibacter 湿实验**，
  作为本项目的**后续课题**（研究生阶段 / 下一个基金），不是大创的交付内容。
  这样组会上你既有可交付的东西，又有可延伸的方向。

---

## 8. 如实说明的局限

1. 所有文献结论基于 **Europe PMC 摘要**，**未读全文**；hitCount 为字段限定
   （`TITLE:` / `ABSTRACT:`）结果而非全文检索——自由词检索会被全文污染
   （例：Odoribacter × AD 自由词 638 条 → 字段限定 52 条 → 严格交集 1 条）。
2. 未覆盖 Europe PMC 不索引的文献（Scopus / Web of Science 独有）。
3. 本机 **NCBI 全线不可达**；分类学核验走 UniProt taxonomy（NCBI 全量导入）+ ENA，
   文献走 Europe PMC + Crossref，权威名走 LPSN + GTDB。等价性已在 §1 备注中说明其边界。
4. 两处阴性结果（AD meta 与 MR 均 0 个 FDR 显著）如实报告，未做任何阳性化修饰。
5. 未检索广西 AD 患者菌群队列——公开库中不存在，该前提已用 Europe PMC 与 ENA/SRA 检索确认，
   建议措辞为「公共文献库中未见报道」。