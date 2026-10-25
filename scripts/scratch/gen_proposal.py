# -*- coding: utf-8 -*-
"""按《大学生创新训练项目申报书》模板生成**已填写**的申报书（新文件，绝不覆盖原模板）。

设计要点与踩过的坑，逐条写在下面：

1. **只填不重建**。模板里的表格边框、列宽、合并单元格、页面设置都是学校定的，
   用 python-docx 从零画一张 16x12 的表几乎不可能还原。所以做法是：复制模板 →
   在**已有的合并单元格**里换文字。写单元格时用 `urow()` 去重，因为 python-docx
   对合并区域会把同一个 `w:tc` 重复返回，直接按索引取会写到错的格子里。

2. **中文字体必须显式写 `w:eastAsia`**。`run.font.name = "宋体"` 只设 ascii/hAnsi，
   Word 里中文会退回默认字体，和模板其它段落明显不一致。这里统一用 `set_font()`。

3. **正文首行缩进用 Pt(24)**（12 pt 字 × 2 字符），不用空格凑 —— 空格在两端对齐下会漂。

4. **模板末尾自带两份**完全空白**的表格副本**（TABLE 7~22，与前半部分结构相同但无任何
   标题文字）。一份"已完成的申报书"不该以两张空白表收尾，故删除；原模板文件未改动，
   随时可恢复。

5. **参考文献题录全部来自 Europe PMC / Crossref API 的返回值**（见 scratch/refs_verified.tsv），
   没有一条是凭记忆写的 —— 这是本技能包的硬规矩。

用法: python -I gen_proposal.py <template.docx> <out.docx>
"""
import os
import re
import shutil
import sys

from docx import Document
from docx.enum.table import WD_ALIGN_VERTICAL
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Pt, Inches, RGBColor

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

ROOT = r"D:\AD_brain_gut_project"
FIG = os.path.join(ROOT, "results", "figures")

PROJECT_TITLE = "广西长寿人群—阿尔茨海默病脑肠轴候选菌群的跨队列交集解析与因果验证"
PLACEHOLDER = "（请填写）"

# ----------------------------------------------------------------------------
# 中英混排补空格
# ----------------------------------------------------------------------------
# Python 的跨行字符串隐式拼接会在**断行处**把 "浙江大学" 和下一行的 "39 vs 39"
# 接成 "浙江大学39"，把 "汇总了" 和 "AD 与 MCI" 接成 "汇总了AD 与 MCI"。
# 这种 glitch 自己校对时极难发现（2026-10-25 本文档实际出现了 4 处），
# 但在评委眼里就是排版事故。所以在写进 docx 之前统一过一遍，并把每次改动打印出来备查。
_CJK = r"一-鿿"
_FIX_CJK_ASCII = re.compile(rf"([{_CJK}])([A-Za-z0-9])")
_FIX_ASCII_CJK = re.compile(rf"([A-Za-z0-9])([{_CJK}])")

_SPACE_LOG = []


def zh_space(s, tag=""):
    """在中文字符与相邻的 ASCII 字母/数字之间补一个空格，返回 (新串, 改动数)。"""
    if not isinstance(s, str):
        return s, 0
    out, n1 = _FIX_CJK_ASCII.subn(r"\1 \2", s)
    out, n2 = _FIX_ASCII_CJK.subn(r"\1 \2", out)
    if n1 + n2:
        for m in _FIX_CJK_ASCII.finditer(s):
            _SPACE_LOG.append(f"    {tag}: ...{s[max(0,m.start()-8):m.end()+8]!r}")
        for m in _FIX_ASCII_CJK.finditer(s):
            _SPACE_LOG.append(f"    {tag}: ...{s[max(0,m.start()-8):m.end()+8]!r}")
    return out, n1 + n2

# ============================================================================
# 封面
# ============================================================================
COVER = {
    "项目名称": f"项目名称   {PROJECT_TITLE}",
    "项目负责人": f"项目负责人   {PLACEHOLDER}        联系电话   {PLACEHOLDER}",
    "所在学院": f"所在学院   {PLACEHOLDER}",
    "学": f"学    号   {PLACEHOLDER}      专业班级   {PLACEHOLDER}",
    "指导教师": f"指导教师   {PLACEHOLDER}        联系电话   {PLACEHOLDER}",
    "E-mail": f"E-mail   {PLACEHOLDER}",
    "申请日期": "申请日期   2026 年 10 月 25 日",
    "起止年月": "起止年月   2026 年 11 月  至  2027 年 10 月",
}

PROJECT_DURATION = "一年期"
PROJECT_SPAN = "2026 年 11 月  至  2027 年 10 月"
PROJECT_CATEGORY = PLACEHOLDER

# 项目简介
BRIEF = (
    "阿尔茨海默病（AD）的发病与肠道菌群失调相关，但现有证据主要来自欧美人群，广西尚无公开的 AD "
    "肠道菌群队列。本项目以“广西长寿人群”作为保护性极端表型的天然锚点（GMLP，1575 人，含 297 位"
    "百岁老人），以 3 个公开 AD 16S 队列（215 例）为疾病端，用统一的 DADA2 + SILVA 138.1 流程重新"
    "去噪与注释，求“长寿富集 × AD 耗竭”与“长寿耗竭 × AD 富集”的双向交集；再以 MiBioGen 菌群 GWAS "
    "对 Bellenguez 2022 AD GWAS 做两样本孟德尔随机化，为候选菌补上因果方向证据。项目已完成全部核心"
    "分析并产出可复现管线：148 个长寿端属的 signature 分类、3 队列跨队列随机效应 meta（属水平 0 个属"
    "通过 FDR<0.05，如实报告）、86 个两端匹配属、候选保护菌 12 个 + 候选风险菌 12 个（标注为假设生成"
    "清单）、211 个 taxon 的孟德尔随机化检验与 7 组图件。全部代码、参数与结果表开源可复算。"
)

# ============================================================================
# 二、立项依据 正文
# 每项: ("h1"/"h2"/"p"/"ref"/"img"/"cap"/"blank", 内容)
# ============================================================================
BODY = [
("h1", "研究目的"),
("p", "广西是国内外公认的长寿地区，百岁老人密度长期居全国前列；与此同时，阿尔茨海默病（AD）在广西"
      "老龄化人群中的疾病负担持续上升。二者处在同一片土地、同一套生活方式之下，却几乎没有把它们联系"
      "起来的菌群证据——本课题组系统检索 Europe PMC 全库与 ENA/SRA 项目库后确认：公共数据库中不存在"
      "广西 AD 肠道菌群队列。这既是本研究面临的困难，也恰好是本研究的设计切入点。"),
("p", "本研究的目的，是用“保护性极端表型”替代缺失的本地疾病队列：以广西长寿人群（GMLP，1575 人，"
      "含 297 位百岁老人）作为地域锚点，与可公开获取的中国及国际 AD 16S 队列取交集，建立一条不依赖"
      "新建队列的“长寿—AD”菌群比较路径，并回答三个可被证伪的具体问题："),
("p", "（1）哪些菌属在广西百岁老人中显著富集、同时在 AD 患者中方向一致地耗竭（候选保护菌）？"),
("p", "（2）哪些菌属方向相反——长寿耗竭 ∩ AD 富集（候选风险菌）？"),
("p", "（3）在孟德尔随机化框架下，上述候选中有哪些能获得独立的遗传学方向证据，而不是停留在相关性？"),
("p", "除科学产出之外，本研究把“可复现”本身作为交付物：下载、去噪、分类注释、差异丰度、跨队列合并、"
      "孟德尔随机化与绘图全部脚本化，固定随机种子并公开中间结果表，使第三方能够一键复算本项目报告的"
      "每一个数字。"),

("h1", "研究内容"),
("h2", "内容一：广西长寿端菌群签名构建"),
("p", "基于 GMLP 广西长寿 16S 数据（属水平 736 属、种水平 1576 种，含年龄、性别、BMI、血压、饮酒、"
      "饮茶等元数据），沿“百岁（100–117 岁）vs 老年对照（66–85 岁）”与“百岁 vs 青年（20–44 岁）”"
      "两个对比方向，把属划分为四类签名：百岁特异性富集（centenarian-enriched）、百岁与青年同向升高"
      "（youth-associated retained，即“年轻态保留”）、百岁与青年同向降低（aging-like depletion）"
      "与百岁耗竭（centenarian-depleted）。已完成的分析在 148 个可用属中筛出 100 个 FDR<0.05 的属。"),
("h2", "内容二：AD 疾病端多队列统一重处理"),
("p", "取 3 个公开 AD 16S 队列（PRJEB86129 波多黎各 51 AD vs 51 对照；PRJNA1090543 浙江大学"
      "39 vs 39；PRJNA1471705 丽水学院 12 AD / 11 对照 / 12 MCI），合计 215 例。全部用同一套 DADA2 "
      "流程、同一个 SILVA 138.1 参考库重新去噪与分类注释，避免“直接合并已发表相对丰度表”所引入的"
      "流程与批次混杂。"),
("h2", "内容三：队列内差异丰度与跨队列随机效应 meta 分析"),
("p", "队列内先用 CLR（中心对数比）变换，再以 Hedges' g 估计 AD 与对照的效应量；随后用随机效应模型"
      "合并各队列，报告 I² 异质性与 Benjamini–Hochberg FDR。同时保留仅 V4 子集的敏感性分析，以应对"
      "高变区不一致带来的属水平检出谱差异。"),
("h2", "内容四：两端交集与候选排序"),
("p", "把长寿端签名与 AD 端合并效应量按属名对齐（86 个属可在两端匹配），按“长寿端显著 × AD 端方向"
      "一致”生成候选保护菌与候选风险菌清单，并给出每个候选的效应量、FDR、跨队列一致性与评分。"),
("h2", "内容五：种水平扩展与跨库名称对齐"),
("p", "两端都有种水平数据，但命名体系不同：长寿端来自作者随论文提供的 LEfSe level-7 输入表"
      "（997 样本 × 1638 个种特征），AD 端来自 SILVA 138.1。本内容实际测量跨库种名对齐率"
      "（156 × 152 中 69 个对齐、真双名 17 个），只在可对齐子集上做种水平比较，并明确标出分辨率上限。"),
("h2", "内容六：两样本孟德尔随机化因果验证"),
("p", "暴露为 MiBioGen 菌群 GWAS（211 个 taxon，18,340 人）；结局为 Bellenguez 2022 AD GWAS"
      "（GWAS Catalog GCST90027158）。工具变量按 p<5×10⁻⁸ 选取，不足者放宽至 1×10⁻⁵ 并逐条标注；"
      "用 500 kb 距离剪枝替代 LD clumping；回文 SNP 一律丢弃（暴露侧无等位基因频率，无法判定链方向）。"
      "以 IVW 为主估计，以 MR-Egger、加权中位数与加权众数做敏感性分析，并报告 F 统计量以标注工具变量强度。"),
("h2", "内容七：地域性存在性核查（前期扩展）"),
("p", "取广西本地粪便鸟枪法 WGS 项目 PRJDB41743（广西医科大学，广西 + 江苏人群）与海南百岁老人 WGS "
      "项目 PRJNA904419 的若干样本，核查候选菌在广西/华南人群中的种水平存在性；不下载全量数据"
      "（约 1.3 TB），以样本级存在性代替丰度推断。"),
("h2", "内容八：可复现性工程"),
("p", "固定随机种子并实测分类注释的线程确定性；构建压缩版参考库，使 6 线程注释可在 15.2 GB 内存的"
      "工作站上完成；为每次队列作业配置内存看门狗，避免分析把宿主机拖垮。这一部分不产出新结论，"
      "但它是上面所有数字可被第三方复算的前提。"),

("h1", "国、内外研究现状和发展动态"),
("h2", "临床问题：AD 菌群研究“有信号、无靶点”"),
("p", "AD 是老年期最常见的痴呆类型，其病理特征是 β-淀粉样蛋白沉积与 tau 蛋白过度磷酸化。近十年，"
      "肠道菌群作为可干预的环境因素进入 AD 研究视野：多项 16S 研究报道 AD 患者肠道菌群组成改变，"
      "包括促炎菌属（如 Escherichia/Shigella）增加、抗炎菌属（如 Eubacterium rectale）减少[6,7]；"
      "中国队列研究进一步发现，遗忘型轻度认知障碍（aMCI）与 AD 患者的菌群改变方向相似，提示菌群"
      "变化可能早于临床痴呆出现[8,9]。脑—肠轴通过迷走神经、免疫、内分泌与微生物代谢产物（尤其是"
      "短链脂肪酸）四条通路与中枢神经系统双向通讯，其机制研究已相当系统[26]。"),
("p", "然而，把这些“信号”转化为“靶点”遇到了明确困难。2026 年发表的一项系统综述与 meta 分析汇总了"
      "AD 与 MCI 的菌群改变，结论是跨研究的复现性有限、效应量普遍偏小，且高度受地域与实验流程影响[10]。"
      "换言之，该领域目前欠缺的不是“又一篇发现某属升高的队列研究”，而是能在多队列上稳定复现、"
      "并且带有因果方向的候选清单。"),
("h2", "三个断裂带：地域、统计稳健性与因果方向"),
("p", "断裂带一：地域。现有 AD 菌群证据主要来自欧美人群[6,7,11,12]。中国人群研究虽已有若干高质量"
      "队列[8,9]，但广西——一个具有独特饮食结构与超长寿命表型的地区——没有公开的 AD 菌群队列。"
      "直接用外地队列得到的靶点指导广西人群的干预，前提并不成立。"),
("p", "断裂带二：统计稳健性。多数单队列研究的样本量在数十例量级，而菌群数据的个体间变异极大、"
      "零膨胀且具有组成性（compositional）。若只用单队列的 FDR 阈值挑选“显著菌”，得到的名单往往"
      "无法跨队列复现[10]。本项目在实施过程中直接观察到了这一点：3 个核心队列各自的显著属数量"
      "完全不均衡（0 / 18 / 0），说明必须以跨队列合并结果、而不是单队列显著性来定义候选。"),
("p", "断裂带三：因果方向。相关性研究无法区分“菌群改变导致 AD”与“AD 引起的饮食、活动与免疫改变"
      "反过来塑造菌群”。在缺少纵向队列的条件下，这一方向问题无法用观察性数据解决，必须引入遗传学"
      "工具变量。"),
("h2", "长寿人群：AD 研究里被忽视的“保护性极端表型”"),
("p", "与研究“病人身上多了什么”相反，长寿研究问的是“健康活到 100 岁的人身上保留了什么”。这使百岁"
      "老人成为寻找保护性菌群的天然极端表型。已有证据支持这一思路：意大利百岁老人的菌群在物种多样性"
      "与促炎菌比例上都不同于年轻成人和普通老人[27]；中国长寿人群的菌群中也鉴定出与长寿相关的特征"
      "类群[28]；更大规模的“健康衰老”分析显示，菌群组成随年龄呈非线性变化，而老年阶段仍保持“年轻态”"
      "模式的个体生存率更高[29,30]。"),
("p", "广西在这一方向上具有独特积累。本项目使用的 GMLP 数据集取自广西长寿人群，1575 名受试者覆盖"
      "20–117 岁，其中百岁老人 297 名，并包含 1.5 年随访以及年龄、性别、BMI、血压、饮酒、饮茶等"
      "元数据[2]。同一地区还有多项独立工作：基于广西长寿人群的研究报告了菌群组成与乙酸吸收对高血压"
      "相关损伤的保护作用[5]；另有研究从广西长寿人群菌群中挖掘“长寿相关核心菌群”，并在小鼠上验证了"
      "相应益生菌组合的效果[4]；近期同一团队进一步在百岁老人中鉴定出微生物关键类群（keystone taxa）"
      "及其代谢特征[3]。这说明“广西长寿相关菌”一侧已有可靠且可复现的数据基础，所缺少的只是与 AD "
      "的连接。"),
("h2", "从相关到因果：菌群 GWAS 与孟德尔随机化"),
("p", "孟德尔随机化（MR）的基本逻辑是：以遗传变异作为工具变量，若某菌群特征的工具变量同时影响 AD "
      "风险，则在该工具变量假设成立的前提下，提示该菌群对 AD 存在因果效应[17,18]。这条路在菌群研究"
      "中变得可行，是因为大规模菌群 GWAS 的建立：MiBioGen 联盟对 24 个队列、18,340 人做全基因组关联"
      "分析，定位到影响菌群组成的宿主遗传位点，并提供了 211 个 taxon 的公开 summary statistics[14]；"
      "英国家系队列也独立报告了菌群 GWAS 结果并讨论了其因果推断含义[15]。在此类数据基础上，已有研究"
      "用 MR 检验菌群与代谢病、炎症性肠病等结局的因果关系，并发展出系统的工具变量强度与多效性诊断"
      "方法[16,19]；针对 AD 的两样本 MR 研究也已出现，但多在欧洲人群数据上开展、且很少与地域性长寿"
      "数据结合[20]。"),
("h2", "方法学背景：为什么“同流程重处理”不可省略"),
("p", "不同研究使用的 16S 高变区、测序平台、去噪算法与参考库，都会系统性改变群落组成估计。DADA2 通过"
      "建模测序错误率实现单碱基分辨率的 ASV 推断，已成为主流去噪方案[21]；分类注释则依赖参考库与"
      "分类器，如 SILVA 数据库与 q2-feature-classifier 的朴素贝叶斯分类器[22,23]。因此，把不同论文"
      "公开的相对丰度表直接相加，等于把流程差异当作生物学信号。本项目因此选择下载原始 fastq 并用统一"
      "流程重处理：代价是算力，换来的是可比性。"),
("h2", "研究缺口与本项目的定位"),
("p", "综合以上可以看出三点：AD 菌群研究有信号但缺少稳定靶点；广西拥有公认的长寿菌群资源，却缺少与"
      "AD 端的连接；孟德尔随机化提供了从相关走向因果的工具，但现有 MR 研究很少与地域性长寿数据结合。"
      "本研究的定位正是这三者的交叉点——用广西长寿端的“保护性极端表型”弥补本地 AD 队列的缺失，"
      "用跨队列 meta 替代单队列显著性以提升稳健性，用孟德尔随机化把候选从“相关”推进到“有方向的假说”，"
      "并把全部流程开源以接受复算。"),

("h1", "参考文献"),
("ref", "[1] Bellenguez C, Küçükali F, Jansen IE, et al. New insights into the genetic etiology of "
        "Alzheimer's disease and related dementias. Nat Genet. 2022;54(4):412-436. "
        "doi:10.1038/s41588-022-01024-z"),
("ref", "[2] Pang S, Chen X, Lu Z, et al. Longevity of centenarians is reflected by the gut microbiome "
        "with youth-associated signatures. Nat Aging. 2023;3(4):436-449. doi:10.1038/s43587-023-00389-y"),
("ref", "[3] Lin WC, Zhang C, Lei HH, et al. Microbial keystone taxa and metabolic signatures in "
        "centenarians regulate intestinal homeostasis during aging. iMeta. 2026;5(3):e70134. "
        "doi:10.1002/imt2.70134"),
("ref", "[4] Li RD, Zheng WX, Zhang QR, et al. Longevity-associated core gut microbiota mining and effect "
        "of mediated probiotic combinations on aging mice: case study of a long-lived population in "
        "Guangxi, China. Nutrients. 2023;15(7):1609. doi:10.3390/nu15071609"),
("ref", "[5] Zhang Q, Meng N, Liu Y, et al. Protection effect of gut microbiota composition and acetate "
        "absorption against hypertension-induced damages on the longevity population in Guangxi, China. "
        "Front Nutr. 2022;9:1070223. doi:10.3389/fnut.2022.1070223"),
("ref", "[6] Vogt NM, Kerby RL, Dill-McFarland KA, et al. Gut microbiome alterations in Alzheimer's "
        "disease. Sci Rep. 2017;7(1):13537. doi:10.1038/s41598-017-13601-y"),
("ref", "[7] Cattaneo A, Cattane N, Galluzzi S, et al. Association of brain amyloidosis with "
        "pro-inflammatory gut bacterial taxa and peripheral inflammation markers in cognitively impaired "
        "elderly. Neurobiol Aging. 2017;49:60-68. doi:10.1016/j.neurobiolaging.2016.08.019"),
("ref", "[8] Liu P, Wu L, Peng G, et al. Altered microbiomes distinguish Alzheimer's disease from "
        "amnestic mild cognitive impairment and health in a Chinese cohort. Brain Behav Immun. "
        "2019;80:633-643. doi:10.1016/j.bbi.2019.05.008"),
("ref", "[9] Li B, He Y, Ma J, et al. Mild cognitive impairment has similar alterations as Alzheimer's "
        "disease in gut microbiota. Alzheimers Dement. 2019;15(10):1357-1366. doi:10.1016/j.jalz.2019.07.002"),
("ref", "[10] Liu Y, Wang X, Huang W, et al. Gut microbiota alterations in Alzheimer's disease and mild "
        "cognitive impairment: a systematic review and meta-analysis. J Alzheimers Dis. "
        "2026;113(1):49-64. doi:10.1177/13872877261465913"),
("ref", "[11] Haran JP, Bhattarai SK, Foley SE, et al. Alzheimer's disease microbiome is associated with "
        "dysregulation of the anti-inflammatory P-glycoprotein pathway. mBio. 2019;10(3):e00632-19. "
        "doi:10.1128/mbio.00632-19"),
("ref", "[12] Sepúlveda-Rivera V, Olivieri-Henry G, Morales-González H, et al. Gut microbiota "
        "distinguishes aging hispanics with Alzheimer's disease: associations with cognitive impairment "
        "and severity. Sci Rep. 2025;15(1):28505. doi:10.1038/s41598-025-13262-2"),
("ref", "[13] Wang J, Liu H, Lai H, et al. Identifying candidate gut microbiota indicators for "
        "Alzheimer's disease through integrated data. mSystems. 2026;11(4):e0175425. "
        "doi:10.1128/msystems.01754-25"),
("ref", "[14] Kurilshikov A, Medina-Gomez C, Bacigalupe R, et al. Large-scale association analyses "
        "identify host factors influencing human gut microbiome composition. Nat Genet. "
        "2021;53(2):156-165. doi:10.1038/s41588-020-00763-1"),
("ref", "[15] Hughes DA, Bacigalupe R, Wang J, et al. Genome-wide associations of human gut microbiome "
        "variation and implications for causal inference analyses. Nat Microbiol. 2020;5(9):1079-1087. "
        "doi:10.1038/s41564-020-0743-8"),
("ref", "[16] Sanna S, van Zuydam NR, Mahajan A, et al. Causal relationships among the gut microbiome, "
        "short-chain fatty acids and metabolic diseases. Nat Genet. 2019;51(4):600-605. "
        "doi:10.1038/s41588-019-0350-x"),
("ref", "[17] Bowden J, Davey Smith G, Burgess S. Mendelian randomization with invalid instruments: "
        "effect estimation and bias detection through Egger regression. Int J Epidemiol. "
        "2015;44(2):512-525. doi:10.1093/ije/dyv080"),
("ref", "[18] Verbanck M, Chen CY, Neale B, Do R. Detection of widespread horizontal pleiotropy in causal "
        "relationships inferred from Mendelian randomization between complex traits and diseases. "
        "Nat Genet. 2018;50(5):693-698. doi:10.1038/s41588-018-0099-7"),
("ref", "[19] Burgess S. Sample size and power calculations in Mendelian randomization with a single "
        "instrumental variable and a binary outcome. Int J Epidemiol. 2014;43(3):922-929. "
        "doi:10.1093/ije/dyu005"),
("ref", "[20] Monaghan G, Hatcher C, Anderson EL, Wade KH. The causal relationship between gut microbiome "
        "composition and Alzheimer's disease: a two-sample Mendelian randomization analysis. medRxiv "
        "[preprint]. 2025. doi:10.1101/2025.08.20.25333769"),
("ref", "[21] Callahan BJ, McMurdie PJ, Rosen MJ, et al. DADA2: high-resolution sample inference from "
        "Illumina amplicon data. Nat Methods. 2016;13(7):581-583. doi:10.1038/nmeth.3869"),
("ref", "[22] Quast C, Pruesse E, Yilmaz P, et al. The SILVA ribosomal RNA gene database project: "
        "improved data processing and web-based tools. Nucleic Acids Res. 2013;41(Database issue):D590-6. "
        "doi:10.1093/nar/gks1219"),
("ref", "[23] Bokulich NA, Kaehler BD, Rideout JR, et al. Optimizing taxonomic classification of "
        "marker-gene amplicon sequences with QIIME 2's q2-feature-classifier plugin. Microbiome. "
        "2018;6(1):90. doi:10.1186/s40168-018-0470-z"),
("ref", "[24] Higgins JP, Thompson SG. Quantifying heterogeneity in a meta-analysis. Stat Med. "
        "2002;21(11):1539-1558. doi:10.1002/sim.1186"),
("ref", "[25] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful "
        "approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57(1):289-300. "
        "doi:10.1111/j.2517-6161.1995.tb02031.x"),
("ref", "[26] Cryan JF, O'Riordan KJ, Cowan CSM, et al. The microbiota-gut-brain axis. Physiol Rev. "
        "2019;99(4):1877-2013. doi:10.1152/physrev.00018.2018"),
("ref", "[27] Biagi E, Franceschi C, Rampelli S, et al. Gut microbiota and extreme longevity. Curr Biol. "
        "2016;26(11):1480-1485. doi:10.1016/j.cub.2016.04.016"),
("ref", "[28] Kong F, Hua Y, Zeng B, et al. Gut microbiota signatures of longevity. Curr Biol. "
        "2016;26(18):R832-R833. doi:10.1016/j.cub.2016.08.015"),
("ref", "[29] Wilmanski T, Diener C, Rappaport N, et al. Gut microbiome pattern reflects healthy ageing "
        "and predicts survival in humans. Nat Metab. 2021;3(2):274-286. doi:10.1038/s42255-021-00348-0"),
("ref", "[30] Ghosh TS, Shanahan F, O'Toole PW. The gut microbiome as a modulator of healthy ageing. "
        "Nat Rev Gastroenterol Hepatol. 2022;19(9):565-584. doi:10.1038/s41575-022-00605-x"),
("ref", "[31] Lenoir M, Martín R, Torres-Maravilla E, et al. Butyrate mediates anti-inflammatory effects "
        "of Faecalibacterium prausnitzii in intestinal epithelial cells through Dact3. Gut Microbes. "
        "2020;12(1):1-16. doi:10.1080/19490976.2020.1826748"),
("ref", "[32] Li J, Xu J, Guo X, et al. Odoribacter splanchnicus—a next-generation probiotic candidate. "
        "Microorganisms. 2025;13(4):815. doi:10.3390/microorganisms13040815"),

("h1", "创新点与项目特色"),
("p", "1. 把“缺失的本地队列”转化为方法学设计，而不是当作研究限制写进局限。公共数据库中没有广西 AD "
      "菌群队列，常规做法是就此止步或直接改用外地数据。本项目改用“长寿端锚定 + 疾病端多队列”的双端"
      "交集设计：地域性由广西长寿数据承担，疾病相关性由 3 个可比 AD 队列承担，两端取交集。这一设计使"
      "研究在无法新建队列的条件下仍然保持地域针对性。"),
("p", "2. 候选清单从“单队列显著”改为“跨队列方向一致 + 多重检验标注”。本项目不挑某一队列的显著菌"
      "当作结论，而以随机效应 meta 合并后统一报告 FDR。当 AD 端在属水平与种水平都没有属通过跨队列 "
      "FDR<0.05 时，本项目把它作为结果如实报告，并把候选表明确标注为假设生成清单"
      "（hypothesis-generating）而非发现。这种“负结果优先”的处理方式，是本项目在方法学上区别于"
      "同类学生项目的地方。"),
("p", "3. 为候选清单补上因果方向的证据。用 MiBioGen 菌群 GWAS 对 AD GWAS 做两样本孟德尔随机化，"
      "对每一个 taxon 报告四种估计方法的方向一致性、MR-Egger 截距检验（定向多效性）与 F 统计量"
      "（工具变量强度）[17,18,19]。同时明确交代“候选属是否进入了 MR 检验”，而不是只报告显著项。"),
("p", "4. 把种水平与菌株水平的分辨率上限显式量化，而不是含糊表述。项目两端都有种水平数据，但命名"
      "体系不同；本项目实际测量了跨库名称对齐率，并明确指出两端都没有菌株/亚种水平数据，把它写成"
      "研究的真实分辨率上限，而不是用“有待进一步研究”一笔带过。"),
("p", "5. 把可复现性本身作为交付物。项目固定随机种子，实测并报告分类注释在单线程与多线程下的确定性"
      "（同一批次 23,833 条序列、166,831 个分类格，差异 255 格 / 224 条序列，其中真正的命名改变只有 "
      "16 格），明确区分“随机抖动”与“真实差异”；并用内存看门狗保护宿主机，使整套分析可以在 15.2 GB "
      "内存的普通工作站上重跑。"),

("h1", "技术路线、拟解决的问题及预期成果"),
("h2", "1. 技术路线"),
("p", "技术路线分四个阶段推进（图 0）。第一阶段完成数据获取与前提核验：本地化 GMLP 长寿端丰度表与"
      "元数据，从 ENA/SRA 检索并下载 3 个 AD 16S 队列的原始 fastq，同时用 Europe PMC 全库检索确认"
      "“公共库不存在广西 AD 菌群队列”这一前提。第二阶段做统一重处理：3 个队列走同一套 DADA2 去噪与 "
      "SILVA 138.1 分类注释流程，固定随机种子，并用压缩参考库与看门狗把内存占用控制在工作站可承受的"
      "范围内。第三阶段做统计合并与两端交集：队列内计算 CLR 与 Hedges' g，跨队列用随机效应模型合并，"
      "再与长寿端 signature 取交集，得到候选保护菌与候选风险菌。第四阶段做因果验证与扩展：以 MiBioGen "
      "对 AD GWAS 做两样本孟德尔随机化，并做种水平跨库对齐与广西/海南 WGS 的候选菌存在性核查。"),
("img", os.path.join(FIG, "fig0_technical_route.png")),
("cap", "图 0  本项目技术路线（四阶段）"),
("h2", "2. 拟解决的问题"),
("p", "（1）广西长寿相关菌与 AD 相关菌之间，是否存在可复现的交集？该交集在统计上是否支持“长寿保护"
      "签名在 AD 中富集”？本项目已用 Fisher 精确检验给出初步答案：不支持（OR = 0.80，p = 0.653），"
      "因此把候选定义为假设生成清单，而不是发现。"),
("p", "（2）在缺少广西 AD 队列的条件下，如何给出对广西人群有意义的地域性结论？解决办法是让长寿端"
      "承载地域性、疾病端承载疾病相关性，并把外推局限显式写进结论。"),
("p", "（3）候选菌是否存在遗传学方向的因果证据？属水平菌群 GWAS 的分辨率是否足够覆盖候选？"),
("p", "（4）两端种水平数据能否直接比较？跨库种名对齐率是多少，真正的分辨率上限在哪里？"),
("p", "（5）整套分析能否在普通学生工作站的算力与内存条件下完成，并且结果可被第三方复算？"),
("h2", "3. 预期成果"),
("p", "（1）一套可复现的分析管线：Python / R / bash 脚本 52 个以上（Python 34、R 18、bash 1），覆盖"
      "下载、去噪、分类注释、差异丰度、meta 分析、孟德尔随机化、绘图与报告生成；"),
("p", "（2）可提交的候选菌清单：候选保护菌 12 个属、候选风险菌 12 个属，含效应量、FDR、跨队列一致性"
      "与综合评分；"),
("p", "（3）结果表：属水平与种水平两端交集表、跨队列 meta 结果表、孟德尔随机化结果表、队列质控与 "
      "reads 追踪表；"),
("p", "（4）图件 7 组（长寿签名、年龄轨迹、AD 火山图、AD 森林图、效应象限图、异质性图、MR 森林图），"
      "同时提供 PDF 与 PNG 两种格式；"),
("p", "（5）一份中文分析报告（现 114 行，全部数值由结果表实时读取生成，任何一步重跑后重新执行报告"
      "脚本即可刷新）；"),
("p", "（6）一篇论文或学术会议摘要投稿。"),

("h1", "项目研究进度安排"),
("p", "本项目为一年期，起止时间为 2026 年 11 月至 2027 年 10 月，分四个阶段推进，每月首个周末做一次"
      "进度记录，脚本与结果表同步归档。"),
("p", "第一阶段（2026.11–2027.01）：数据与质控。复核长寿端 signature 分类与协变量校正；复跑 3 个 AD "
      "队列的去噪结果并完成质控，包括随机种子固定、压缩版参考库的可用性验证、reads 追踪与高变区判别。"
      "阶段产出：属水平长寿签名表、3 队列 ASV 与分类注释结果、质控报告。"),
("p", "第二阶段（2027.02–2027.04）：统计合并与候选。完成队列内差异丰度分析、跨队列随机效应 meta 分析、"
      "两端交集与候选排序，并补充仅 V4 子集的敏感性分析。阶段产出：候选保护/风险菌清单、meta 结果表、"
      "异质性图与效应象限图。"),
("p", "第三阶段（2027.05–2027.07）：因果与扩展。完成种水平扩展与跨库名称对齐；完成两样本孟德尔随机化"
      "因果验证；完成广西本地 WGS（PRJDB41743）与海南百岁 WGS（PRJNA904419）的候选菌存在性核查。"
      "阶段产出：种水平交集表、孟德尔随机化结果表、存在性核查表。"),
("p", "第四阶段（2027.08–2027.10）：整合与产出。完成结果整合、图表定稿、中文报告与论文撰写、答辩"
      "准备。阶段产出：最终报告、论文投稿、答辩材料。"),

("h1", "已有基础"),
("h2", "与本项目有关的研究积累和已取得的成绩"),
("p", "本项目的分析管线已经搭建并跑通，GMLP 长寿端与 AD 疾病端两条线的核心分析全部完成。"),
("p", "（一）长寿端（GMLP）。148 个属完成“百岁 vs 老年”与“百岁 vs 青年”双对比分析，其中 100 个属在 "
      "FDR<0.05 下显著。按签名划分：百岁特异性富集 15 个、年轻态保留（百岁与青年同向升高）24 个、"
      "衰老样耗竭 18 个、百岁耗竭 43 个、不显著 48 个。富集最强的属包括 Terrisporobacter"
      "（ΔCLR = 2.573，FDR = 8.8×10⁻⁴）、Intestinibacter（2.553，3.4×10⁻¹³）、Marvinbryantia"
      "（2.489，8.2×10⁻⁵）、Odoribacter（2.412，3.0×10⁻²²）与 Turicibacter（2.355，1.3×10⁻⁶）；"
      "耗竭最强的属包括 Enterobacter（−4.224，4.8×10⁻¹¹）、Ruminococcaceae UCG-014（−3.506，"
      "6.7×10⁻⁷）与 Erysipelotrichaceae UCG-003（−2.511，1.0×10⁻²¹）。"),
("p", "（二）疾病端（AD）。3 个队列完成 DADA2 去噪与 SILVA 138.1 分类注释，属水平注释率 100%；"
      "AD 端共检出 364 个属名，其中 262 个（72.0%）可与 GMLP 的属清单匹配。各队列过滤后 reads 中位数"
      "分别为 34,681（PRJEB86129）、48,002（PRJNA1090543）与 58,096（PRJNA1471705）。"),
("p", "（三）跨队列合并。121 个属进入随机效应 meta 分析。结果如实报告为：属水平 0 个属通过跨队列 "
      "FDR<0.05（最小 FDR = 0.1975，中位 I² = 0.0%）；种水平覆盖 152 个种，同样 0 个通过 FDR<0.05。"
      "仅 PRJNA1090543 单队列出现 18 个显著属，但未能跨队列复现。"),
("p", "（四）交集与候选。86 个属在两端匹配，生成候选保护菌 12 个与候选风险菌 12 个。排序第一的候选"
      "保护菌为 Odoribacter（长寿端 FDR = 3.0×10⁻²²，AD 端方向一致，覆盖 3 个队列），其余包括 "
      "Alistipes、Bacteroides、Butyricimonas、Parabacteroides、Intestinibacter、Parasutterella、"
      "Turicibacter 等；候选风险菌包括 CAG-56、Holdemanella、[Eubacterium] nodatum group、"
      "Solobacterium、Streptococcus 等。"),
("p", "（五）孟德尔随机化。211 个 taxon 全部获得工具变量，198 个通过检验，累计 2136 个 SNP–taxon 对，"
      "中位 F 统计量 21.55；IVW FDR<0.05 的 taxon 为 0 个。其中 class.Mollicutes（OR = 0.878，"
      "p = 2.6×10⁻³）与 class.Clostridia（OR = 0.856，p = 4.0×10⁻³）为名义显著且四种估计方向一致。"),
("img", os.path.join(FIG, "fig1_gmlp_signature.png")),
("cap", "图 1  广西长寿队列（GMLP）属水平差异与长寿 signature 分类（A）及百岁老人效应最强的 24 个属（B）"),
("img", os.path.join(FIG, "fig5_quadrant.png")),
("cap", "图 2  四象限图：广西长寿效应（横轴）× AD 跨队列合并效应（纵轴）。左上 = 候选保护菌，右下 = 候选风险菌"),
("p", "（六）复现性工程。全部流程脚本化（Python 34 个、R 18 个、bash 1 个）；固定 set.seed(42) 并实测"
      "了分类注释的线程确定性；构建压缩版参考库使 6 线程注释可在 15.2 GB 内存工作站上完成；为队列作业"
      "配备内存看门狗（阈值 800 MB），全程未触发内存告警。7 组图件（PNG + PDF）与一份自动生成的中文"
      "分析报告（114 行）均已产出，任何一步重跑后重新执行报告脚本即可刷新全部数值。"),
("h2", "已具备的条件，尚缺少的条件及解决方法"),
("p", "已具备的条件："),
("p", "1. 数据。广西长寿端 GMLP 的 16S 属/种水平丰度表与元数据已本地化；AD 端 3 个队列的原始 fastq "
      "已下载并完成去噪；SILVA 138.1 参考库（含压缩版）已本地化。"),
("p", "2. 算力。一台 12 核 / 15.2 GB 内存的 Windows 工作站，配合 R 4.3.3 与 Python 环境，配合压缩"
      "参考库与内存看门狗可以完成全部计算；关键步骤已实测耗时（单队列去噪在 0.4 至 82.7 小时之间，"
      "取决于 ASV 规模）。"),
("p", "3. 人员与指导。项目负责人已完成全部分析流程的搭建与调试，对数据格式、流程参数与失败模式有"
      "一手经验；指导教师提供选题方向与结果判读支持。"),
("p", "4. 检索基础。已完成 Europe PMC 全库检索与 ENA/SRA 项目检索，确认“公共数据库不存在广西 AD "
      "肠道菌群队列”这一前提，并据此确定了本研究的设计方案。"),
("p", "尚缺少的条件及解决方法："),
("p", "1. 缺少广西 AD 患者肠道菌群队列。这是本研究最大的限制。解决方法：以广西长寿人群承担地域性、"
      "以公开 AD 队列承担疾病端，两端取交集；同时在结论中明确写出因果与地域外推的局限；项目后期尝试"
      "联系区内医院探索合作采样的可能性，作为后续课题，不纳入本期交付。"),
("p", "2. AD 队列缺少年龄、性别、BMI 等协变量。下载的元数据表只有样本编号与分组，ENA 原始提交记录"
      "也只含采样日期与宿主信息，无法做协变量校正的效应估计。解决方法：在代码中对无协变量的队列明确"
      "跳过校正路径，而不是输出未校正的伪校正值；同时在讨论中说明未校正对结论强度的影响。"),
("p", "3. 16S 高变区不一致（1 个 V4 队列 + 2 个 V3–V4 队列）。解决方法：保留全队列结果，另做仅 V4 "
      "子集的敏感性分析，并在讨论中说明属水平检出谱的系统性差异。"),
("p", "4. 两端种水平命名体系不同。解决方法：实际测量跨库名称对齐率，只在可对齐子集上做种水平比较，"
      "并明确写出“两端均无菌株水平数据”这一真实分辨率上限。"),
("p", "5. 孟德尔随机化的外推局限。MiBioGen 与 AD GWAS 均基于欧洲人群，东亚 AD GWAS 目前无公开 "
      "summary statistics。解决方法：把孟德尔随机化结果定位为“方向性证据”而非广西人群的直接因果结论，"
      "并在报告中显式标注外推限制。"),
("p", "6. 菌群 GWAS 分辨率不足。进入孟德尔随机化检验的候选属数量有限，这本身作为结论报告，说明属"
      "水平菌群 GWAS 的分辨率尚不足以覆盖全部候选。解决方法：项目后期继续检索可用的菌群 GWAS 资源；"
      "若仍无合适数据，则如实报告这一上限，而不是用间接证据填补。"),
]

# ============================================================================
# 三、经费预算
# ============================================================================
BUDGET_SUMMARY = ("0", "6000", "6000")  # 财政拨款 / 学校拨款 / 申请金额合计

BUDGET_DETAIL = [
    # (行标签, 预算经费, 主要用途, 前半阶段, 后半阶段)
    ("1. 业务费", "6000", "本项目全部开支均在业务费科目下", "3600", "2400"),
    ("（1）计算、分析、测试费", "3000",
     "云端算力租用与本地服务器机时，用于 3 个 AD 队列 DADA2 去噪、分类注释、压缩参考库构建与孟德尔随机化重跑", "2000", "1000"),
    ("（2）能源动力费", "0", "由学校提供的工作站与实验环境承担，不单独列支", "0", "0"),
    ("（3）会议、差旅费", "1200",
     "国内学术会议注册与差旅；区内合作单位（医院、疾控）调研往来的交通与住宿", "600", "600"),
    ("（4）文献检索费", "500",
     "数据库使用费与校外文献获取（含参考文献题录核验所需的全文获取）", "300", "200"),
    ("（5）论文出版费", "1300", "论文版面费、彩图制作费与开放获取费用分摊", "700", "600"),
    ("2. 仪器设备购置费", "0", "本项目为计算分析类课题，使用学校已有工作站，不新购设备", "0", "0"),
    ("3. 实验装置试制费", "0", "不涉及湿实验装置试制", "0", "0"),
    ("4. 材料费", "0", "不涉及耗材采购（候选菌的实验验证留作后续课题）", "0", "0"),
]

MEMBER_ROLE_1 = "项目负责人：总体设计、数据获取与质控、孟德尔随机化分析、论文撰写"
MEMBER_ROLE_OTHERS = PLACEHOLDER

SUPERVISOR_SUPPORT = PLACEHOLDER


# ============================================================================
# 工具函数
# ============================================================================
def urow(row):
    """返回一行里**去重后**的单元格。合并单元格在 row.cells 里会重复出现，
    直接按索引取会写进同一个格子（或错格）。按底层 w:tc 的 id 去重。"""
    seen, out = set(), []
    for c in row.cells:
        if id(c._tc) not in seen:
            seen.add(id(c._tc))
            out.append(c)
    return out


def set_font(run, name="宋体", size=12, bold=False):
    """同时设置西文字体与中文字体。只设 run.font.name 的话，中文会退回默认字体。"""
    run.font.name = name
    run.font.size = Pt(size)
    run.font.bold = bold
    rpr = run._element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = rpr.makeelement(qn("w:rFonts"), {})
        rpr.insert(0, rf)
    rf.set(qn("w:ascii"), name)
    rf.set(qn("w:hAnsi"), name)
    rf.set(qn("w:eastAsia"), name)
    return run


def clear_cell(cell):
    """清空单元格的全部段落，只保留一个空段落作为容器。
    直接删 tc 再建 w:p 会丢掉 tcPr（列宽/边框），所以是删 p 不是删 tc。"""
    tc = cell._tc
    for p in list(tc.findall(qn("w:p"))):
        tc.remove(p)
    return cell


def add_par(cell, text="", *, font="宋体", size=12, bold=False,
            indent_chars=0, align=None, space_before=None, space_after=None,
            line_spacing=None):
    p = cell.add_paragraph()
    pf = p.paragraph_format
    if indent_chars:
        pf.first_line_indent = Pt(size * indent_chars)
    if align is not None:
        pf.alignment = align
    if space_before is not None:
        pf.space_before = Pt(space_before)
    if space_after is not None:
        pf.space_after = Pt(space_after)
    if line_spacing is not None:
        pf.line_spacing = line_spacing
    if text:
        set_font(p.add_run(text), font, size, bold)
    return p


def add_pic(cell, path, width_in):
    p = cell.add_paragraph()
    p.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(6)
    p.paragraph_format.space_after = Pt(2)
    if os.path.exists(path):
        p.add_run().add_picture(path, width=Inches(width_in))
    else:
        set_font(p.add_run(f"[缺图: {path}]"), "宋体", 10)
    return p


def set_cell(cell, text, *, font="宋体", size=12, bold=False, align=None,
             indent_chars=0, line_spacing=None):
    clear_cell(cell)
    add_par(cell, text, font=font, size=size, bold=bold, align=align,
            indent_chars=indent_chars, line_spacing=line_spacing)
    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    return cell


def replace_par_text(p, text):
    """保留首个 run 的格式，替换整段文字。"""
    runs = p.runs
    if not runs:
        p.add_run(text)
        return
    runs[0].text = text
    for r in runs[1:]:
        r._element.getparent().remove(r._element)


# ============================================================================
# 主流程
# ============================================================================
def fill_cover(doc):
    hits = 0
    for p in doc.paragraphs:
        t = p.text.strip()
        if not t:
            continue
        for key, val in COVER.items():
            if t.startswith(key):
                replace_par_text(p, val)
                hits += 1
                break
    return hits


def fill_basic_table(doc):
    t = doc.tables[0]
    log = []
    rows = t.rows
    # 逐行按去重后的单元格写
    def put(ri, ci, text, **kw):
        cells = urow(rows[ri])
        if ci >= len(cells):
            log.append(f"  [warn] tbl0 r{ri} 只有 {len(cells)} 个去重格, 跳过 c{ci}")
            return
        set_cell(cells[ci], text, **kw)

    put(0, -1, PROJECT_TITLE)           # 项目名称 -> 值在最后一个去重格
    put(1, -1, PROJECT_DURATION)        # 项目期限
    put(2, -1, PROJECT_SPAN)            # 起止时间
    put(3, -1, PROJECT_CATEGORY)        # 所属专业类

    # 学生成员表: r4 表头, r5..r8 数据
    for i in range(4):
        ri = 5 + i
        cells = urow(rows[ri])
        n = len(cells)
        if n < 12:
            log.append(f"  [warn] tbl0 r{ri} 去重后 {n} 格 (<12)")
        for ci in range(min(n, 12)):
            if ci == 10:      # 项目中的分工
                txt = MEMBER_ROLE_1 if i == 0 else MEMBER_ROLE_OTHERS
            elif ci == 11:    # 是否负责人
                txt = "是" if i == 0 else PLACEHOLDER
            else:
                txt = PLACEHOLDER
            set_cell(cells[ci], txt, font="仿宋", size=10.5,
                     align=WD_ALIGN_PARAGRAPH.CENTER)

    # 指导教师表: r9 表头, r10..r11 数据
    for i in range(2):
        cells = urow(rows[9 + 1 + i])
        for c in cells:
            set_cell(c, PLACEHOLDER, font="仿宋", size=10.5,
                     align=WD_ALIGN_PARAGRAPH.CENTER)

    # 项目简介 / 负责人曾经参与科研的情况 / 指导教师承担科研课题情况 / 指导教师支持情况
    short = [
        (12, BRIEF, 10.5),
        (13, PLACEHOLDER, 12),
        (14, PLACEHOLDER, 12),
        (15, SUPERVISOR_SUPPORT, 12),
    ]
    for ri, txt, sz in short:
        cells = urow(rows[ri])
        if len(cells) < 2:
            log.append(f"  [warn] tbl0 r{ri} 去重后只有 {len(cells)} 格")
            continue
        clear_cell(cells[-1])
        add_par(cells[-1], txt, font="仿宋", size=sz, indent_chars=0,
                line_spacing=1.25)
        cells[-1].vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    return log


def fill_body(doc):
    """二、立项依据 —— 模板里是一整张 1x1 的表。"""
    t = doc.tables[1]
    cell = t.cell(0, 0)
    clear_cell(cell)
    for kind, val in BODY:
        if kind == "h1":
            add_par(cell, val, font="宋体", size=12, bold=True,
                    space_before=8, space_after=4, line_spacing=1.25)
        elif kind == "h2":
            add_par(cell, val, font="楷体", size=12, bold=True,
                    indent_chars=2, space_before=4, space_after=2, line_spacing=1.25)
        elif kind == "p":
            add_par(cell, val, font="宋体", size=12, indent_chars=2,
                    space_before=0, space_after=0, line_spacing=1.25)
        elif kind == "ref":
            p = add_par(cell, val, font="宋体", size=10.5, line_spacing=1.15)
            p.paragraph_format.left_indent = Pt(24)
            p.paragraph_format.first_line_indent = Pt(-24)
        elif kind == "img":
            add_pic(cell, val, width_in=5.75)
        elif kind == "cap":
            add_par(cell, val, font="宋体", size=10.5,
                    align=WD_ALIGN_PARAGRAPH.CENTER, space_after=8)
    return len(BODY)


def fill_budget(doc):
    log = []
    ts = doc.tables[2]
    rows = urow(ts.rows[1])          # 数据行（原样例行）
    for c, v in zip(rows, BUDGET_SUMMARY):
        set_cell(c, v, font="仿宋", size=12, align=WD_ALIGN_PARAGRAPH.CENTER)
    # 删掉多出来的空白行
    if len(ts.rows) > 2:
        ts._tbl.remove(ts.rows[2]._tr)
        log.append("  tbl2: 删除多余空白行")

    td = doc.tables[3]
    for i, (label, fee, use, first, second) in enumerate(BUDGET_DETAIL):
        ri = 2 + i
        cells = urow(td.rows[ri])
        if len(cells) < 5:
            log.append(f"  [warn] tbl3 r{ri} 去重后 {len(cells)} 格 (<5): {label}")
            continue
        # 首格可能是带"（1）"前缀的左侧标签, 保持原样, 只填右侧
        set_cell(cells[1], fee, font="仿宋", size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER)
        set_cell(cells[2], use, font="仿宋", size=10.5)
        set_cell(cells[3], first, font="仿宋", size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER)
        set_cell(cells[4], second, font="仿宋", size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER)
    return log


def drop_blank_copies(doc, keep_tables=7):
    """删除模板末尾自带的空白表格副本（TABLE 7~22）。

    这些表在正文里没有任何标题文字，结构却与前半部分相同，是模板自带的多余份数。
    原模板文件未被改动，需要时随时可以取回。

    两个必须小心的地方：
      * 按**出现顺序**计数，不要拿 `list.index()` 比元素 —— 那既慢又依赖对象相等语义；
      * 绝不要顺手删 body 末尾的 `w:sectPr`，那是页面设置，删了整个版式就变了。
    """
    body = doc.element.body
    kids = list(body.iterchildren())
    tbl_positions = [i for i, ch in enumerate(kids) if ch.tag == qn("w:tbl")]
    n_removed_tbl = 0

    # 1) 删掉第 keep_tables 张及其之后的所有表
    for idx in tbl_positions[keep_tables:]:
        body.remove(kids[idx])
        n_removed_tbl += 1

    # 2) 删掉最后一张保留表**之后**的空段落（末尾残留的空行）
    if len(tbl_positions) >= keep_tables:
        cut = tbl_positions[keep_tables - 1]
        n_removed_p = 0
        for i in range(cut + 1, len(kids)):
            ch = kids[i]
            if ch.tag == qn("w:p") and ch.getparent() is body:
                body.remove(ch)
                n_removed_p += 1
    else:
        n_removed_p = 0

    return n_removed_tbl, n_removed_p


def drop_orphan_media(doc):
    """删掉模板遗留、正文已不再引用的图片部件。

    模板原有两个示意图，它们所在的段落随 tbl1 单元格一起被清空，但**图片部件仍然
    留在 docx 包里** —— python-docx 不会自动回收。它们不会被显示，但文件会白白大
    一兆左右，且里面是别的项目的图。

    python-docx 保存时是沿部件关系图序列化的，所以把关系删掉，部件就不会被写出去。
    """
    import re
    try:
        used = set(re.findall(r'r:(?:embed|link)="(rId\d+)"', doc.element.xml))
    except Exception:
        return []
    dropped = []
    try:
        for rId, rel in list(doc.part.rels.items()):
            if rel.reltype.endswith("/image") and rId not in used:
                doc.part.drop_rel(rId)
                dropped.append(rId)
    except Exception as e:  # noqa: BLE001
        return dropped + [f"ERR:{e}"]
    return dropped


def normalize_content():
    """把上面所有手写内容过一遍 zh_space（就地替换模块级对象）。

    在**写入 docx 之前**统一处理，而不是逐条手改：这类 glitch 是跨行拼接造成的，
    逐条改只能修掉这一次，下次改文字又会冒出来。
    """
    global BRIEF, COVER, BODY, BUDGET_SUMMARY, BUDGET_DETAIL
    global MEMBER_ROLE_1, MEMBER_ROLE_OTHERS, SUPERVISOR_SUPPORT, PROJECT_TITLE
    global PROJECT_DURATION, PROJECT_SPAN, PROJECT_CATEGORY

    PROJECT_TITLE = zh_space(PROJECT_TITLE, "标题")[0]
    PROJECT_DURATION = zh_space(PROJECT_DURATION, "项目期限")[0]
    PROJECT_SPAN = zh_space(PROJECT_SPAN, "起止时间")[0]
    PROJECT_CATEGORY = zh_space(PROJECT_CATEGORY, "专业类")[0]
    MEMBER_ROLE_OTHERS = zh_space(MEMBER_ROLE_OTHERS, "成员分工")[0]
    BRIEF = zh_space(BRIEF, "项目简介")[0]
    COVER = {k: zh_space(v, f"封面/{k}")[0] for k, v in COVER.items()}
    BODY = [(k, zh_space(v, f"正文/{k}")[0]) for k, v in BODY]
    BUDGET_SUMMARY = tuple(zh_space(x, "预算表头")[0] for x in BUDGET_SUMMARY)
    BUDGET_DETAIL = [tuple(zh_space(x, "预算明细")[0] for x in row) for row in BUDGET_DETAIL]
    MEMBER_ROLE_1 = zh_space(MEMBER_ROLE_1, "成员分工")[0]
    SUPERVISOR_SUPPORT = zh_space(SUPERVISOR_SUPPORT, "导师支持")[0]


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    tpl, out = sys.argv[1], sys.argv[2]
    if os.path.abspath(tpl) == os.path.abspath(out):
        print("[FATAL] 输出路径与模板相同 —— 拒绝覆盖原模板")
        sys.exit(2)

    shutil.copyfile(tpl, out)
    doc = Document(out)

    normalize_content()

    log = []
    n_cover = fill_cover(doc)
    log.append(f"封面段落替换 {n_cover} 处")
    log += fill_basic_table(doc)
    log.append(f"立项依据写入 {fill_body(doc)} 个块")
    log += fill_budget(doc)

    nt, npar = drop_blank_copies(doc)
    log.append(f"删除模板自带空白副本: {nt} 张表, {npar} 个空段落")

    droppped = drop_orphan_media(doc)
    log.append(f"回收未被引用的模板图片部件: {len(droppped)} 个 {droppped}")

    doc.save(out)

    print("=== 生成日志 ===")
    for l in log:
        print(l)
    print(f"\n=== 中英夹排空格修正 {len(_SPACE_LOG)} 处 ===")
    for l in _SPACE_LOG:
        print(l)
    print(f"\n输出: {out}")
    print(f"大小: {os.path.getsize(out):,} bytes")


if __name__ == "__main__":
    main()