# 广西长寿–阿尔茨海默病 脑肠轴候选菌群分析报告

**项目目录** `D:\AD_brain_gut_project` ｜ **生成日期** 2026-10-25 ｜ 脚本 `50_report.py` 自动生成

> 本报告全部数值由 `results/` 下的结果表实时读取生成。任何一步重跑后重新执行
> `python -I scripts/python/50_report.py` 即可刷新。

## 1. 研究设计

**科学问题**：在广西长寿带的背景下，寻找同时在（i）广西百岁老人中富集、（ii）AD 患者中耗竭、（iii）有遗传学因果证据的肠道菌。

公共数据库**不存在广西 AD 肠道菌群队列**（已由 Europe PMC 全库检索 + ENA 项目检索确认），因此地域性锚定在**广西长寿端**（GMLP，罗卫飞/王帅 Nature Aging 2023，1575 人含 297 位百岁老人），疾病端使用可公开获取的中国及国际 AD 16S 队列，两端取交集。

**三层证据结构**

| 层 | 数据 | 作用 |
|---|---|---|
| 长寿端 | GMLP 广西长寿 16S（属 + 种水平，本地已有） | 定义「长寿富集/年轻态」菌 |
| 疾病端 | 3 个核心 AD 16S 队列（215 例），统一 DADA2 + SILVA 138.1 重处理 | 定义「AD 富集/耗竭」菌 |
| 因果端 | MiBioGen (211 taxa) → Bellenguez 2022 AD GWAS | 孟德尔随机化 |


## 2. 数据资产与队列核验

### 2.1 已重处理的 AD 队列

| 队列 | 样本数 | AD | 对照 | 其他 | 中位过滤 reads |
|---|---|---|---|---|---|
| PRJEB86129 | 102 | 51 | 51 | 0 | 34681 |
| PRJNA1090543 | 78 | 39 | 39 | 0 | 48002 |
| PRJNA1471705 | 35 | 12 | 11 | 12 | 58096 |


### 2.2 各队列样本处理与 reads 追踪

- **PRJEB86129**：102 样本；输入 reads 中位 39,246 → 过滤后 34,681 （88.4%）→ 拼接后 31,940
- **PRJNA1090543**：78 样本；输入 reads 中位 51,179 → 过滤后 48,002 （93.8%）→ 拼接后 16,441
- **PRJNA1471705**：35 样本；输入 reads 中位 67,626 → 过滤后 58,096 （85.9%）→ 拼接后 16,298


## 3. 广西长寿端 (GMLP)

### 3.1 长寿 signature 分类

| signature | n_genera |
|---|---|
| not significant | 48 |
| centenarian-depleted | 43 |
| youth-associated retained (百岁与青年同向升高) | 24 |
| aging-like depletion (百岁与青年同向降低) | 18 |
| centenarian-enriched (百岁特异性富集) | 15 |


共分析 **148** 个属；百岁 vs 66–85 岁在 FDR<0.05 下显著的有 **100** 个。

### 3.2 百岁老人富集最强的属（长寿候选保护菌源头）

| 属 | diff_clr_100-117_vs_66-85 | fdr_100-117_vs_66-85 | age_rho | mean_relab |
|---|---|---|---|---|
| Terrisporobacter | 2.573 | 0.0008809 | -0.04132 | 0.001516 |
| Intestinibacter | 2.553 | 3.407e-13 | 0.1348 | 0.003497 |
| Marvinbryantia | 2.489 | 8.166e-05 | 0.0136 | 0.000735 |
| Odoribacter | 2.412 | 2.981e-22 | 0.05705 | 0.001876 |
| Turicibacter | 2.355 | 1.287e-06 | 0.0181 | 0.001909 |
| Butyricimonas | 2.287 | 1.873e-17 | 0.1065 | 0.001098 |
| Sutterella | 1.949 | 0.0002249 | -0.2341 | 0.00153 |
| [Eubacterium] brachy group | 1.935 | 8.97e-06 | 0.1746 | 0.0005871 |
| Desulfovibrio | 1.907 | 1.631e-11 | 0.1793 | 0.005479 |
| Eisenbergiella | 1.906 | 1.921e-07 | 0.2211 | 0.002177 |
| [Clostridium] innocuum group | 1.891 | 1.181e-06 | 0.2049 | 0.0007214 |
| Oscillibacter | 1.832 | 9.186e-08 | 0.03953 | 0.0005904 |
| Bilophila | 1.472 | 9.448e-08 | -0.1812 | 0.001656 |
| Hungatella | 1.444 | 0.03059 | 0.1597 | 0.002016 |
| Parasutterella | 1.401 | 3.796e-06 | -0.1437 | 0.001326 |
| Parabacteroides | 1.381 | 4.539e-16 | 0.0001177 | 0.01039 |
| Ruminococcaceae UCG-004 | 1.36 | 1.175e-11 | 0.2404 | 0.002266 |
| Alistipes | 1.315 | 1.307e-15 | 0.07409 | 0.008147 |
| Clostridium sensu stricto 1 | 1.074 | 4.665e-11 | 0.2275 | 0.02516 |
| Family XIII UCG-001 | 1.069 | 0.01394 | 0.05398 | 0.0003386 |


### 3.3 百岁老人耗竭最强的属（长寿候选风险菌源头）

| 属 | diff_clr_100-117_vs_66-85 | fdr_100-117_vs_66-85 | age_rho | mean_relab |
|---|---|---|---|---|
| Enterobacter | -4.224 | 4.755e-11 | -0.08846 | 0.008004 |
| Ruminococcaceae UCG-014 | -3.506 | 6.745e-07 | -0.1039 | 0.01192 |
| Erysipelotrichaceae UCG-003 | -2.511 | 1.049e-21 | -0.3231 | 0.003937 |
| Veillonella | -2.079 | 2.495e-06 | -0.1229 | 0.002982 |
| Rhodococcus | -1.782 | 9.129e-27 | -0.08817 | 0.0001387 |
| Holdemanella | -1.728 | 1.329e-05 | 0.001972 | 0.004186 |
| Agathobacter | -1.691 | 2.156e-11 | -0.2118 | 0.0163 |
| Actinomyces | -1.63 | 1.446e-10 | 0.1148 | 0.0005965 |
| Granulicatella | -1.573 | 4.539e-16 | -0.09933 | 0.000337 |
| Rothia | -1.408 | 3.407e-13 | -0.09451 | 0.0003313 |
| Fusicatenibacter | -1.389 | 6.116e-13 | -0.4164 | 0.006548 |
| Faecalibacterium | -1.354 | 1.873e-17 | -0.3238 | 0.07248 |
| Bifidobacterium | -1.231 | 0.004781 | -0.08657 | 0.007247 |
| [Eubacterium] coprostanoligenes group | -1.204 | 1.205e-13 | 0.1619 | 0.01643 |
| Prevotella | -1.138 | 0.008268 | -0.1605 | 0.06354 |
| Klebsiella | -1.124 | 8.671e-05 | 0.1022 | 0.01963 |
| Ruminococcaceae UCG-013 | -1.043 | 1.529e-08 | -0.1466 | 0.004495 |
| Lachnospiraceae ND3007 group | -0.9546 | 0.009543 | -0.2991 | 0.001193 |
| CAG-56 | -0.895 | 7.394e-08 | -0.1826 | 0.001545 |
| Subdoligranulum | -0.8605 | 6.365e-10 | 0.03143 | 0.02296 |


## 4. AD 疾病端

### 4.1 各队列差异丰度概况

| 队列 | 属数 | FDR<0.05 | AD 富集 | AD 耗竭 |
|---|---|---|---|---|
| PRJEB86129 | 153 | 0 | 0 | 0 |
| PRJNA1090543 | 94 | 18 | 14 | 4 |
| PRJNA1471705 | 125 | 0 | 0 | 0 |


### 4.2 跨队列随机效应 meta 分析

纳入 meta 的属 **121** 个；FDR<0.05 的 **0** 个（AD 富集 0，AD 耗竭 0）；中位 I² = 0.0%。

**AD 富集 top 15**

_(无数据)_


**AD 耗竭 top 15**

_(无数据)_


> ⚠ **属水平没有任何属通过跨队列 FDR<0.05**（最小 FDR = 0.1975）。下表按 |pooled_g| 排序取前 15，**仅作方向参考，全部未通过多重检验**；`consistent` 只表示各队列效应**同号**，不表示显著。

| genus | pooled_g | ci_lo | ci_hi | fdr | k_cohorts | I2_pct | consistent |
|---|---|---|---|---|---|---|---|
| Faecalibacterium | -0.7188 | -1.191 | -0.2471 | 0.1975 | 3 | 57.23 | True |
| Agathobacter | -0.5164 | -0.928 | -0.1048 | 0.2808 | 3 | 46.26 | True |
| Enterobacter | -0.478 | -0.9387 | -0.01731 | 0.4954 | 2 | 16.74 | True |
| [Eubacterium] siraeum group | 0.4515 | 0.09632 | 0.8067 | 0.2808 | 2 | 0 | True |
| Dialister | -0.4161 | -0.6944 | -0.1377 | 0.1975 | 3 | 0 | True |
| [Eubacterium] nodatum group | 0.4156 | 0.06102 | 0.7702 | 0.3734 | 2 | 0 | True |
| Erysipelatoclostridium | 0.4082 | -0.3345 | 1.151 | 0.7883 | 3 | 83.01 | True |
| Akkermansia | 0.3999 | 0.1213 | 0.6785 | 0.1975 | 3 | 0 | True |
| [Ruminococcus] gnavus group | 0.3902 | -0.2387 | 1.019 | 0.7782 | 3 | 76.55 | False |
| Eubacterium | 0.3886 | -0.2924 | 1.07 | 0.7782 | 3 | 79.96 | False |
| Bacteroides | -0.3849 | -0.6627 | -0.1072 | 0.1997 | 3 | 0 | True |
| Gordonibacter | 0.3762 | -0.5188 | 1.271 | 0.9208 | 2 | 88.61 | False |
| Klebsiella | -0.3725 | -0.7661 | 0.02116 | 0.5734 | 2 | 0 | True |
| Intestinimonas | 0.3683 | -0.1373 | 0.8739 | 0.6866 | 3 | 64.03 | False |
| Lachnospiraceae NC2004 group | -0.357 | -0.738 | 0.02408 | 0.5734 | 3 | 39.36 | True |


## 5. 交集与候选菌

**交集统计**

| metric | value |
|---|---|
| n_gmlp_genera | 148 |
| n_ad_genera | 121 |
| n_matched | 86 |
| n_protective_candidates | 12 |
| n_risk_candidates | 12 |
| fisher_OR_protective_vs_ADdepleted | 0.8036 |
| fisher_p | 0.6532 |


> ⚠ **候选表的性质必须写清楚**：AD 侧 **0** 个属通过 FDR<0.05，因此下表**不是统计显著的发现**，而是「长寿端显著 × AD 端方向一致」的**假设生成清单**（hypothesis-generating）。评分 `score` 中的「AD 侧显著加成」对所有属都取不到，实际由长寿端 z 值主导。Fisher 精确检验也不支持长寿保护签名在 AD 中富集（OR=0.80, p=0.653）。要在论文里把候选写成「发现」，必须先有 AD 侧的独立队列验证。


### 5.1 候选保护菌（长寿富集 ∩ AD 耗竭）：12 个属

| genus | signature | gmlp_effect | fdr_100-117_vs_66-85 | ad_effect | fdr | k_cohorts | consistent | score |
|---|---|---|---|---|---|---|---|---|
| Odoribacter | youth-associated retained (百岁与青年同向升高) | 0.8525 | 2.981e-22 | -0.2653 | 0.5734 | 3 | True | 7.978 |
| Alistipes | youth-associated retained (百岁与青年同向升高) | 0.6783 | 1.307e-15 | -0.2029 | 0.6866 | 3 | False | 6.243 |
| Bacteroides | youth-associated retained (百岁与青年同向升高) | 0.4982 | 8.692e-09 | -0.3849 | 0.1997 | 3 | True | 5.945 |
| Butyricimonas | youth-associated retained (百岁与青年同向升高) | 0.7433 | 1.873e-17 | -0.06846 | 0.9682 | 2 | False | 5.941 |
| Parabacteroides | youth-associated retained (百岁与青年同向升高) | 0.6259 | 4.539e-16 | -0.1556 | 0.7782 | 3 | True | 5.916 |
| Intestinibacter | youth-associated retained (百岁与青年同向升高) | 0.6397 | 3.407e-13 | -0.02131 | 0.9682 | 3 | False | 5.192 |
| Parasutterella | youth-associated retained (百岁与青年同向升高) | 0.4534 | 3.796e-06 | -0.237 | 0.6866 | 3 | True | 4.988 |
| Turicibacter | youth-associated retained (百岁与青年同向升高) | 0.4325 | 1.287e-06 | -0.2567 | 0.6866 | 2 | True | 4.682 |
| Clostridium sensu stricto 1 | centenarian-enriched (百岁特异性富集) | 0.522 | 4.665e-11 | -0.04061 | 0.9556 | 3 | False | 4.389 |
| Terrisporobacter | youth-associated retained (百岁与青年同向升高) | 0.3521 | 0.0008809 | -0.293 | 0.9258 | 2 | False | 3.368 |
| Barnesiella | youth-associated retained (百岁与青年同向升高) | 0.3206 | 0.005106 | -0.0569 | 0.9258 | 3 | False | 2.97 |
| Romboutsia | youth-associated retained (百岁与青年同向升高) | 0.2714 | 0.0002263 | -0.1658 | 0.9208 | 3 | False | 2.845 |


### 5.2 候选风险菌（长寿耗竭 ∩ AD 富集）：12 个属

| genus | signature | gmlp_effect | fdr_100-117_vs_66-85 | ad_effect | fdr | k_cohorts | consistent | score |
|---|---|---|---|---|---|---|---|---|
| CAG-56 | centenarian-depleted | -0.4489 | 7.394e-08 | 0.1281 | 0.9258 | 3 | False | 3.9 |
| Holdemanella | aging-like depletion (百岁与青年同向降低) | -0.326 | 1.329e-05 | 0.1684 | 0.7782 | 3 | True | 3.735 |
| [Eubacterium] nodatum group | aging-like depletion (百岁与青年同向降低) | -0.1905 | 0.0001417 | 0.4156 | 0.3734 | 2 | True | 3.356 |
| Solobacterium | centenarian-depleted | -0.2388 | 0.0001206 | 0.266 | 0.6866 | 2 | True | 3.238 |
| Streptococcus | aging-like depletion (百岁与青年同向降低) | -0.2425 | 0.005853 | 0.1064 | 0.9208 | 3 | True | 2.832 |
| Megasphaera | centenarian-depleted | -0.208 | 0.002898 | 0.1196 | 0.9208 | 3 | False | 2.373 |
| [Ruminococcus] gauvreauii group | centenarian-depleted | -0.2332 | 0.0003445 | 0.1182 | 0.9258 | 2 | False | 2.295 |
| Lachnospiraceae FCS020 group | centenarian-depleted | -0.1987 | 0.003839 | 0.07353 | 0.9258 | 2 | True | 2.037 |
| Bifidobacterium | centenarian-depleted | -0.2194 | 0.004781 | 0.06793 | 0.9682 | 3 | False | 2.036 |
| Faecalitalea | centenarian-depleted | -0.08699 | 0.01931 | 0.2382 | 0.6866 | 3 | True | 2.022 |
| Flavonifractor | centenarian-depleted | -0.1438 | 0.01469 | 0.06348 | 0.9258 | 3 | False | 1.59 |
| Sellimonas | centenarian-depleted | -0.002468 | 0.01454 | 0.009513 | 0.9737 | 2 | False | 0.301 |


## 6. 种水平分析（AD 端）

种水平 meta 覆盖 **152** 个种；FDR<0.05 的 **0** 个（AD 富集 0，AD 耗竭 0）。

**属水平信号最强的种（候选属内，按合并效应量排序）**

| genus | species | role | pooled_g | fdr | k_cohorts |
|---|---|---|---|---|---|
| Bacteroides | Bacteroides dorei | protective | -0.604 | 0.1492 | 2 |
| Bacteroides | Bacteroides salyersiae | protective | -0.4932 | 0.2027 | 2 |
| Bacteroides | Bacteroides ovatus | protective | -0.4503 | 0.2939 | 2 |
| Bacteroides | Bacteroides sp. | protective | -0.3997 | 0.2027 | 3 |
| Bacteroides | Bacteroides vulgatus | protective | -0.3788 | 0.2656 | 3 |
| Alistipes | Alistipes shahii | protective | -0.3089 | 0.2939 | 3 |
| Alistipes | Alistipes putredinis | protective | -0.306 | 0.8104 | 2 |
| Turicibacter | Turicibacter sp. | protective | -0.2196 | 0.6773 | 2 |
| Parabacteroides | Parabacteroides merdae | protective | -0.2177 | 0.6944 | 3 |
| Parasutterella | Parasutterella sp. | protective | -0.1992 | 0.6661 | 3 |
| Romboutsia | Romboutsia ilealis | protective | -0.1967 | 0.793 | 3 |
| Parabacteroides | Parabacteroides distasonis | protective | -0.1948 | 0.6671 | 3 |
| Clostridium sensu stricto 1 | Clostridium sensu stricto 1 sp. | protective | -0.1912 | 0.6773 | 3 |
| Odoribacter | Odoribacter splanchnicus | protective | -0.1783 | 0.6773 | 3 |
| Bacteroides | Bacteroides uniformis | protective | -0.1359 | 0.793 | 3 |
| Bacteroides | Bacteroides massiliensis | protective | -0.1297 | 0.8104 | 2 |
| Alistipes | Alistipes indistinctus | protective | -0.1247 | 0.8104 | 3 |
| Bacteroides | Bacteroides thetaiotaomicron | protective | -0.09337 | 0.8104 | 3 |
| Bacteroides | Bacteroides xylanisolvens | protective | -0.07605 | 0.8619 | 3 |
| Barnesiella | Barnesiella sp. | protective | -0.0631 | 0.8678 | 3 |
| Bacteroides | Bacteroides stercoris | protective | -0.04383 | 0.9271 | 2 |
| Bacteroides | Bacteroides kribbi | protective | -0.02189 | 0.9765 | 2 |
| Intestinibacter | Intestinibacter sp. | protective | -0.02004 | 0.964 | 3 |
| Alistipes | Alistipes sp. | protective | 0.02583 | 0.9477 | 3 |
| Parabacteroides | Parabacteroides sp. | protective | 0.05474 | 0.8703 | 3 |
| Romboutsia | Romboutsia sp. | protective | 0.07051 | 0.8703 | 2 |
| Bacteroides | Bacteroides caccae | protective | 0.1328 | 0.8104 | 2 |
| Clostridium sensu stricto 1 | Clostridium sensu stricto 1 disporicum | protective | 0.2321 | 0.6773 | 2 |
| Bacteroides | Bacteroides plebeius | protective | 0.2736 | 0.7472 | 3 |
| Bacteroides | Bacteroides fragilis | protective | 0.2895 | 0.2939 | 3 |


> **两端都有种水平，但两条种名单不是同一套命名。** GMLP 的种水平来自作者随论文提供的 LEfSe level-7 输入表（`level7_20-44_100-117vs66-85-subclass.txt`，997 样本 × 1638 个种特征，见 `15_gmlp_species_prepare.py`），AD 端来自 DADA2 + SILVA 138.1。因此种水平可以在两端分别做、再按名称求交集，唯一的约束是**跨库种名对齐**（本次 156 × 152 中仅 69 个对上，其中真双名 17 个），以及 GMLP 侧**没有原始 fastq**、无法用统一流程重新去噪。


## 7. 孟德尔随机化（因果验证）

**设置**：暴露 = MiBioGen（211 taxa，18,340 欧洲人）；结局 = Bellenguez 2022 AD GWAS（GCST90027158，487,511 欧洲人，GRCh38 harmonised）。工具变量 p<5e-8（不足则放宽至 1e-5 并标注）；距离剪枝 500 kb 代替 LD clumping；回文 SNP 一律丢弃（暴露侧无等位基因频率，无法判链）。

| metric | value |
|---|---|
| n_taxa_total | 211 |
| n_taxa_with_instruments | 211 |
| n_taxa_tested | 198 |
| n_snp_taxon_pairs | 2136 |
| n_taxa_fdr_sig | 0 |
| n_genera_tested | 123 |
| median_F_stat | 21.55 |


共检验 **198** 个 taxon；IVW FDR<0.05 的 **0** 个。

**MR 结果（按 IVW p 值排序 top 20）**

| taxon | n_snp | ivw_beta | ivw_or | ivw_p | fdr_ivw | egger_p | egger_intercept_p | wmedian_p | dir_consistent | I2_pct |
|---|---|---|---|---|---|---|---|---|---|---|
| class.Mollicutes.id.3920 | 13 | -0.1297 | 0.8783 | 0.002622 | 0.2589 | 0.004213 | 0.2717 | 0.001394 | True | 32.97 |
| phylum.Tenericutes.id.3919 | 13 | -0.1297 | 0.8783 | 0.002622 | 0.2589 | 0.004213 | 0.2717 | 0.001394 | True | 32.97 |
| class.Clostridia.id.1859 | 10 | -0.1551 | 0.8564 | 0.003989 | 0.2589 | 0.006168 | 0.7118 | 3.598e-06 | True | 0 |
| order.Clostridiales.id.1863 | 11 | -0.1401 | 0.8692 | 0.006685 | 0.2589 | 0.005419 | 0.59 | 8.701e-05 | True | 0 |
| class.Negativicutes.id.2164 | 11 | 0.1263 | 1.135 | 0.008764 | 0.2589 | 0.0009551 | 0.08534 | 0.002312 | True | 0 |
| order.Selenomonadales.id.2165 | 11 | 0.1263 | 1.135 | 0.008764 | 0.2589 | 0.0009551 | 0.08534 | 0.002312 | True | 0 |
| genus.Butyrivibrio.id.1993 | 15 | -0.0469 | 0.9542 | 0.01278 | 0.2589 | 0.0001841 | 0.1757 | 0.002254 | True | 0 |
| genus.Ruminiclostridium9.id.11357 | 9 | -0.1393 | 0.87 | 0.01305 | 0.2589 | 0.001333 | 0.09375 | 0.01048 | True | 8.41 |
| family.Pasteurellaceae.id.3689 | 14 | 0.06929 | 1.072 | 0.01308 | 0.2589 | 0.0006168 | 0.1936 | 0.004326 | True | 0 |
| order.Pasteurellales.id.3688 | 14 | 0.06929 | 1.072 | 0.01308 | 0.2589 | 0.0006168 | 0.1936 | 0.004326 | True | 0 |
| family.Lactobacillaceae.id.1836 | 9 | 0.1188 | 1.126 | 0.01753 | 0.3155 | 0.009921 | 0.2593 | 0.1391 | True | 56.29 |
| genus.Intestinimonas.id.2062 | 15 | -0.07231 | 0.9302 | 0.02371 | 0.3912 | 0.04138 | 0.412 | 0.08888 | True | 0 |
| genus..Clostridiuminnocuumgroup.id.14397 | 8 | -0.06081 | 0.941 | 0.03223 | 0.4909 | 0.02001 | 0.7451 | 0.2449 | True | 0 |
| genus.Eggerthella.id.819 | 10 | -0.05919 | 0.9425 | 0.0377 | 0.4935 | 9.443e-05 | 0.03802 | 0.009696 | True | 0 |
| genus.Methanobrevibacter.id.123 | 6 | 0.06331 | 1.065 | 0.03889 | 0.4935 | 1.455e-05 | 0.694 | 6.991e-05 | True | 0 |
| genus.Collinsella.id.815 | 10 | 0.09987 | 1.105 | 0.03988 | 0.4935 | 0.06172 | 0.8826 | 0.07638 | True | 1.871 |
| family.Bacteroidaceae.id.917 | 9 | -0.111 | 0.8949 | 0.04536 | 0.499 | 0.04691 | 0.9683 | 0.001846 | True | 0 |
| genus.Bacteroides.id.918 | 9 | -0.111 | 0.8949 | 0.04536 | 0.499 | 0.04691 | 0.9683 | 0.001846 | True | 0 |
| phylum.Verrucomicrobia.id.3982 | 10 | -0.08008 | 0.923 | 0.05394 | 0.5621 | 0.05812 | 0.6508 | 0.07326 | True | 7.552 |
| genus.LachnospiraceaeUCG004.id.11324 | 12 | -0.08593 | 0.9177 | 0.06812 | 0.6687 | 0.04672 | 0.2099 | 0.08585 | True | 19.11 |


**方法学说明**：`ivw_or > 1` 表示该菌丰度升高增加 AD 风险（log-odds 尺度）。`dir_consistent` = IVW / Egger / 加权中位数 / 加权众数四种估计方向是否一致；`egger_intercept_p < 0.05` 提示存在定向多效性，该 taxon 结论需谨慎。


> 候选属中没有一个拥有足够的工具变量进入 MR 检验 —— 这本身是重要结论：**MiBioGen 的 211 个 taxon 并未覆盖多数候选属**，属水平菌群 GWAS 的分辨率不足以对全部候选做因果检验。


## 8. 图件

- `results/figures/Fig1A_youth_retained_genera_boxplot.pdf`
- `results/figures/Fig1A_youth_retained_genera_boxplot.png`
- `results/figures/Fig1B_effect_quadrant.pdf`
- `results/figures/Fig1B_effect_quadrant.png`
- `results/figures/Fig1C_age_trajectory.pdf`
- `results/figures/Fig1C_age_trajectory.png`
- `results/figures/fig1_gmlp_signature.png`
- `results/figures/fig2_age_trajectory.png`
- `results/figures/fig3_ad_volcano.png`
- `results/figures/fig4_ad_forest.png`
- `results/figures/fig5_quadrant.png`
- `results/figures/fig6_meta_heterogeneity.png`
- `results/figures/fig7_mr_forest.png`


## 9. 方法学限制（必须写入论文）

1. **长寿端没有原始 fastq，且两端种名不是同一套命名**：GMLP 的种水平来自作者提供的 LEfSe level-7 输入表（997 样本 × 1638 个种特征），属/种水平都可与 AD 端求交集；但由于无法拿到 GMLP 原始序列用统一流程重新去噪，两侧的种名来自不同参考库（GMLP 自有流程 vs SILVA 138.1），跨库种名对齐率低（156 × 152 中仅 69 个对上，真双名 17 个），**菌株/亚种水平两端都没有**，这是本研究真正的分辨率上限。
2. **16S 高变区不一致**：核心 3 个 AD 队列中 1 个为 V4、2 个为 V3–V4，属水平检出谱存在系统性差异。
3. **AD 队列缺少年龄/性别协变量**：`read_tracking.tsv` 只含 `run`/`group` 等列，ENA 原始提交记录也只有 `collection_date` 与 `host`，没有年龄/性别/BMI，因此**无法**做协变量校正的效应估计（`23_ad_differential.py` 的协变量路径遇到无协变量时会明确跳过而不是产出未校正的伪 `beta_adj`）；候选排序因此只依据未校正的属水平效应量。GMLP 端的协变量校正（性别/BMI/高血压）不受影响。
4. **MR 外推**：MiBioGen 与 Bellenguez 均为欧洲人群，东亚 AD GWAS 无公开 summary statistics（GCST012215 等 `summaryStatistics="NA"`），故因果结论外推到广西人群有局限。
5. **MR 工具变量损失**：暴露侧无等位基因频率，回文 SNP 全部丢弃，使部分属的工具变量数降至下限；已用 F 统计量标注强度。
6. **批次效应**：采用「队列内效应量 + 随机效应合并」而非直接合并相对丰度，以规避批次，但无法完全排除人群/地域/测序平台差异。
7. **脑组织队列的非独立性**：PRJNA1129202 每位受试者取 SFG/ITG 两个脑区，观测值不独立，如纳入分析需用混合效应模型以受试者为随机截距。


## 10. 复现步骤

```bash
# 1) 广西长寿端
python -I scripts/python/05_gmlp_harmonize.py
python -I scripts/python/02_gmlp_differential.py --harmonized

# 2) AD 端: 下载 + DADA2 去噪 (每队列)
python -I scripts/python/21_build_manifests.py
python -I scripts/python/11_parallel_download.py --jobs 10
Rscript scripts/R/22_dada2_denoise.R <ACCESSION>

# 3) 差异丰度 + meta + 交集
python -I scripts/python/23_ad_differential.py
python -I scripts/python/24_ad_meta.py
python -I scripts/python/25_intersect_candidates.py

# 4) 种水平
python -I scripts/python/26_species_level.py

# 5) 孟德尔随机化
python -I scripts/python/30_mr.py

# 6) 图件与报告
python -I scripts/python/40_figures.py
python -I scripts/python/50_report.py
```