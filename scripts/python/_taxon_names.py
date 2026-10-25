"""
_taxon_names.py — 属/种名归一化的**唯一**实现, 供两端共用。

为什么必须共用:
  本课题要把 GMLP (广西长寿, 作者注释的 LEfSe 特征名) 与 AD 端 (DADA2 + SILVA 138.1
  注释) 的**种名**取交集。两侧的"种名"来源完全不同:
    * GMLP 侧是**一个**特征名字符串, 种加词被拼在属名后面:
        "Roseburia_uncultured_organism"、"Ruminococcaceae UCG-014 gut group"、
        "Acinetobacter_Acinetobacter_calcoaceticus"
    * SILVA 侧是**两个独立字段**: 第 6 级属名 + 第 7 级种名, 而第 7 级经常是
        "uncultured bacterium"(出现 139,638 次, 是全库最常见的值!)、"unidentified"、
        "metagenome"、"uncultured rumen bacterium" 这类**环境参考名**, 根本不是种。
  如果两侧各写一套"什么算真种名"的规则, 任何一边改动都会让交集悄悄错位 —— 而且
  错的是"哪些菌被算进候选表"这种看不出来的地方。故规则集中在这里, 两侧只负责把
  各自的原始标签喂进来。

SILVA 侧特别容易踩的坑 (已实测 silva_138.1_dada2_train.fa.gz, 438,185 条序列):
  * 第 7 级有具体值的占 81.9%, 但其中**只有 42.2% 以第 6 级属名开头**;
    剩下 57.8% 是 "uncultured bacterium" / "uncultured organism" / "metagenome" 等。
  * 最常见的第 7 级值是 "uncultured bacterium"(139,638), 横跨所有属。若照抄该字段
    当种名, 所有未定种 ASV 会被**聚成一个巨大的伪"种"**, 其差异丰度结果是多个属混在
    一起的平均值, 毫无意义且看不出来。
  * 还存在 "Pseudomonas amygdali pv. morsprunorum"(带 pv. 致病变种)、
    "Dickeya phage phiDP10.3"(噬菌体)、"Roseobacter clade CHAB-I-5 lineage"(环境谱系)。
"""

import re

# ---- 词表 -----------------------------------------------------------------
# 占位短语的"头词": 出现在末尾即说明这是环境参考名而非真种加词
PLACEHOLDER_HEADS = {
    "bacterium", "bacteria", "organism", "microorganism", "metagenome",
    "proteobacterium", "cyanobacterium", "prokaryote", "archaeon", "archaea",
    "spirochete", "sp.", "sp", "unclassified", "uncultured", "unknown",
    "candidate", "candidatus",
}
# 只可能出现在占位短语里的修饰词 (真种加词是拉丁文小写, 不会撞这些)。
# **不要把 "group" 放进来**: "Eubacterium eligens group"、
# "Ruminococcaceae NK4A214 group" 是合法的物种级分类名, 末尾正是 group。
PLACEHOLDER_MODS = {
    "uncultured", "unidentified", "unclassified", "gut", "human", "rumen",
    "compost", "soil", "oral", "marine", "freshwater", "activated", "sludge",
    "fecal", "faecal", "alpha", "beta", "gamma", "delta", "epsilon",
}
# 种加词里"出现即证伪"的标记
SPECIES_DISQUALIFIERS = PLACEHOLDER_HEADS | PLACEHOLDER_MODS
# 不是种加词的分类学/等级词。这里必须再分两类, 因为两类词的**后果不同**:
#
#   RANK_SUFFIXES —— 等级后缀, 出现在种加词**之后**。真种名就在它前面, 应当
#     **忽略后缀、保留种加词**。例: "Bifidobacterium longum subsp. longum" 的种
#     就是 Bifidobacterium longum; "Streptococcus gallolyticus subsp. macedonicus"
#     的种就是 Streptococcus gallolyticus。若把这些当"证伪标记"整条丢弃, 会白白
#     丢掉 Bifidobacterium longum 这种重要肠道菌 —— 实测这样丢了 5 个真种名。
#   LINEAGE_WORDS —— 环境谱系/非细菌实体词, 出现即说明整串**不是**种名, 必须放弃。
#     例: "Roseobacter clade CHAB-I-5 lineage"、"Dickeya phage phiDP10.3"。
RANK_SUFFIXES = {
    "subsp.", "subsp", "subspecies", "str", "strain", "serovar", "biovar",
    "pathovar", "pv.", "pv", "isolate", "clone", "genomosp.", "nov.",
}
LINEAGE_WORDS = {
    "clade", "lineage", "symbiont", "endosymbiont",
    "phage", "bacteriophage", "virus", "viroid", "plasmid",
}
NON_EPITHET = RANK_SUFFIXES | LINEAGE_WORDS

# 属名里出现这些词, 说明它根本不是属名 (环境/未培养标签), 整个特征应判为未定。
# 实测 GMLP 种表里 75 条特征的"属名"含占位词, 其中 73 条已被前面的逻辑正确判为
# unclassified, 只有 2 条漏成了 genus_only:
#     "Candidatus Melainabacteria bacterium MEL.A1" (含 bacterium)
#     "mouse gut metagenome"                        (含 metagenome)
# 这种假属名若进属水平交集, 看起来就像一条真信号, 必须挡掉。
# **排除 candidatus/candidate**: "Candidatus Soleaferrea" 是合法的暂定属名,
# 实测它的种 "Candidatus Soleaferrea massiliensis" 会被正确判为真双名。
UNREAL_GENUS_WORDS = PLACEHOLDER_HEADS - {"candidate", "candidatus"}


def is_unreal_genus(genus):
    return any(t.lower() in UNREAL_GENUS_WORDS for t in str(genus).split(" "))
# 05_gmlp_harmonize.py 用的同一条数字后缀合并规则
SUFFIX_RE = re.compile(
    r"^(Coprococcus|Ruminococcus|Tyzzerella|Ruminiclostridium)\s+\d+$")

# 真种加词: 全小写拉丁词, 至少 3 个字母, 允许连字符 (如 "prausnitzii"、"massiliensis")
EPITHET_RE = re.compile(r"^[a-z][a-z\-]{2,}$")

# 类型取值
BINOMIAL = "binomial"        # 真种加词
GROUP = "group"              # 合法的物种级 group 名
GENUS_ONLY = "genus_only"    # 只能定到属 -> 种加词为 ""
UNCLASSIFIED = "unclassified"  # 连属都定不到


def harmonize_genus(g):
    """数字后缀属名合并 (与 05_gmlp_harmonize.py 同一规则)。"""
    m = SUFFIX_RE.match(str(g).strip())
    return m.group(1) if m else str(g).strip()


def canon(name):
    """跨库比对 key: 去方括号、去尾部 ' group'、小写、空白归一。

    与 25_intersect_candidates.py 的实现必须一致, 否则"方向一致率"这类统计会因
    方括号/group 后缀/下划线处理不同而虚低。
    """
    n = str(name).strip().replace("[", "").replace("]", "")
    n = re.sub(r"\s+", " ", n)
    n = re.sub(r"\s*group$", "", n, flags=re.I)
    n = n.replace("_", " ")
    return re.sub(r"\s+", " ", n).strip().lower()


def norm_tokens(label):
    """下划线/多空白 -> 空格, 去首尾空白。"""
    return re.sub(r"\s+", " ", str(label).strip().replace("_", " ")).strip()


def is_placeholder_head(word):
    return word.lower() in PLACEHOLDER_HEADS


def strip_placeholder(toks, vocab=None, vocab_norm=None):
    """从末尾剥掉占位短语, 返回剩余的词。

    三步 (顺序不能反):
      1. 末尾是占位头词 (bacterium / metagenome / organism / prokaryote / sp. ...)
         -> 剥, 反复剥;
      2. 末尾是占位修饰词 (uncultured / gut / rumen / alpha ...) -> 剥, 反复剥;
      3. 末尾以大写开头 (如 "Firmicutes bacterium" 的 Firmicutes、
         "Clostridiales bacterium" 的 Clostridiales) —— 这些是**门/目/科级**的环境
         标签而不是属名 -> 剥。但若该词本身就在属名清单里, 它就是真正的属名, 必须
         保留 (例如 "Ruminococcus Firmicutes bacterium" 只该剥到 Ruminococcus)。
         保底: 剥到只剩一个词就停, 不让 core 变空。
    """
    vocab = vocab or set()
    vocab_norm = vocab_norm or set()
    toks = list(toks)
    while toks and toks[-1].lower() in PLACEHOLDER_HEADS:
        toks.pop()
    while toks and toks[-1].lower() in PLACEHOLDER_MODS:
        toks.pop()
    while len(toks) > 1 and toks[-1][:1].isupper():
        if toks[-1] in vocab or toks[-1].lower() in vocab_norm:
            break
        toks.pop()
    return toks


def _genus_parts(genus):
    """复合属名 ("Escherichia-Shigella") 的各段小写集合; 单名则返回自身。"""
    g = str(genus).strip().lower()
    if "-" in g:
        return {p for p in g.split("-") if p}
    return {g}


def consume_genus_prefix(toks, genus):
    """从 toks 开头吃掉"重复的属名", 返回 (剩余词, 是否合法)。

    三种合法形态 (两端共用同一条规则, 否则种名会错位):
      1. 逐词相同:      genus="Prevotella 9", toks=["Prevotella","9","copri"]
                        -> ["copri"]      (必须逐词吃, 否则残留的 "9" 会挤掉真种加词)
      2. 复合属名的一段: genus="Escherichia-Shigella", toks=["Escherichia","coli"]
                        -> ["coli"]
      3. 不是重复属名:    genus="Lachnoclostridium", toks=["Clostridium","symbiosum"]
                        -> 不合法。SILVA 两个字段自相矛盾, 只能降到属, 绝不能拼成
                           "Lachnoclostridium symbiosum"。
    若 toks 开头本来就是小写 (裸种加词, 如 "uniformis"), 视为无需吃, 合法返回。
    """
    toks = list(toks)
    if not toks:
        return toks, False
    gtoks = str(genus).strip().lower().split()
    if gtoks:
        consumed = 0
        while (consumed < len(gtoks) and consumed < len(toks)
               and toks[consumed].lower() == gtoks[consumed]):
            consumed += 1
        if consumed == len(gtoks):
            return toks[consumed:], True
        if consumed > 0:
            # 只吃掉一部分 (如 genus="Prevotella 9" 但 toks 只有 ["Prevotella","copri"])
            # -> 视为已吃到属, 剩下的是种加词
            return toks[consumed:], True
    if toks[0][:1].isupper():
        if toks[0].lower() in _genus_parts(genus):
            return toks[1:], True
        return toks, False
    return toks, True          # 裸种加词


def _match_genus(core, vocab, vocab_norm):
    """最长前缀匹配属名 (最多取前 4 个词), 以正确处理 "Prevotella 9" 这类带数字的属名。"""
    words = core.split(" ")
    for n in range(min(4, len(words)), 0, -1):
        cand = " ".join(words[:n])
        if cand in vocab or cand.lower() in vocab_norm:
            return cand, n
    return None, 0


def _epithet_from(rest):
    """从"属名之后的残段"里取种加词; 不合法则返回 (None, 原因)。

    返回 (epithet_or_None, kind)。
    """
    if not rest:
        return None, GENUS_ONLY
    toks = [t for t in rest.split(" ") if t]
    low = [t.lower() for t in toks]
    # 残段里任何一个词是占位/非种加词标记 -> 只能到属
    if any(t in SPECIES_DISQUALIFIERS for t in low):
        return None, GENUS_ONLY
    if toks[-1].lower() == "group":
        return " ".join(toks), GROUP
    # 取第一个真拉丁种加词; 若第一个词就不是 (如 "UCG-014"、"pv."), 则放弃
    epi = toks[0]
    if epi.lower() in SPECIES_DISQUALIFIERS or epi.lower() in NON_EPITHET:
        return None, GENUS_ONLY
    if not EPITHET_RE.match(epi):
        return None, GENUS_ONLY
    # 种加词**之后**只允许出现等级后缀 (subsp./str./serovar...); 一旦出现环境谱系
    # 词或占位词 (clade/lineage/phage/bacterium/uncultured...), 整串就不是种名。
    # 注意 RANK_SUFFIXES 与 LINEAGE_WORDS 的后果不同, 见常量处的说明。
    for t in toks[1:]:
        tl = t.lower()
        if tl in LINEAGE_WORDS or tl in SPECIES_DISQUALIFIERS:
            return None, GENUS_ONLY
    return epi, BINOMIAL


def split_label(label, vocab=None, vocab_norm=None):
    """把**单个特征名**归一化成 (属, 种加词, 类型)。用于 GMLP 侧。

    类型见模块顶部常量。

    阶段 A: 剥掉**结尾**的占位短语。必须先做, 否则
            "Rikenellaceae RC9 gut group uncultured bacterium" 里的属名
            "Rikenellaceae RC9 gut group" 会被 group 之后的词截断而匹配不上。
    阶段 B: 切出属名后, 若剩余种加词仍含占位标记 (处理中间型
            "<属>_uncultured_<参考名>", 以及 "<属>_<科>_bacterium_<菌株号>"),
            一律降为 "sp."。
    """
    vocab = vocab or set()
    vocab_norm = vocab_norm or set()
    core = " ".join(strip_placeholder(norm_tokens(label).split(" "),
                                      vocab, vocab_norm)).strip()
    if not core:
        return None, "", UNCLASSIFIED

    genus, n_tok = _match_genus(core, vocab, vocab_norm)
    if genus is None:
        # 匹配不上属名清单: 拿第一个词当属, 但它必须本身**不是占位词**。
        # 否则 "uncultured_Eubacterium_sp." 会变成属="uncultured"、种="Eubacterium sp."
        first = core.split(" ")[0]
        if first.lower() in SPECIES_DISQUALIFIERS:
            return None, "", UNCLASSIFIED
        genus = first
        rest = " ".join(core.split(" ")[1:]).strip()
    else:
        rest = " ".join(core.split(" ")[n_tok:]).strip()

    # 假属名 (含 bacterium / metagenome / uncultured ...) -> 整个特征无效。
    # 放在这里而不是种加词那一步: 否则 "mouse gut metagenome" 配上任何像样的
    # 词都会产出以假属名开头的"种名", 那种条目进了交集根本看不出是垃圾。
    if is_unreal_genus(genus):
        return None, "", UNCLASSIFIED

    # 特征名常把属名重复一遍: <属>_<属>_<种加词>[_菌株号] -> 塌缩。
    # 规则与 SILVA 侧共用 consume_genus_prefix(), 保证两端种名一致。
    if rest:
        rest_toks, ok = consume_genus_prefix(rest.split(" "), genus)
        if ok:
            rest = " ".join(rest_toks).strip()
        else:
            # 种级注释来自**别的**属 -> 只到属 (与 species_from_fields 同步)
            return genus, "", GENUS_ONLY

    epi, kind = _epithet_from(rest)
    if epi is None:
        if genus.lower() in SPECIES_DISQUALIFIERS:
            return None, "", UNCLASSIFIED
        return genus, "", GENUS_ONLY
    return genus, epi, kind


def species_from_fields(genus_field, species_field, vocab=None, vocab_norm=None):
    """把 **SILVA 的第 6/7 级两个字段**归一化成 (属, 种加词, 类型)。用于 AD 端。

    与 split_label 的关键差别: SILVA 已经给出属名, 不需要前缀匹配; 但第 7 级大量是
    环境参考名 ("uncultured bacterium" 最常见), 必须一律降为 `<属> sp.`。

    例:
      ("Blautia", "uncultured bacterium")  -> ("Blautia", "", "genus_only")
      ("Bacteroides", "Bacteroides uniformis") -> ("Bacteroides", "uniformis", "binomial")
      ("Pseudomonas", "Pseudomonas amygdali pv. morsprunorum")
                                             -> ("Pseudomonas", "amygdali", "binomial")
                                             (pv. 是等级后缀, 忽略后缀保留种加词)
      ("Bifidobacterium", "Bifidobacterium longum subsp. longum")
                                             -> ("Bifidobacterium", "longum", "binomial")
      ("Dickeya", "Dickeya phage phiDP10.3") -> ("Dickeya", "", "genus_only")
                                             (phage 是环境谱系词 -> 整串不是种名)
      ("Escherichia-Shigella", "Escherichia coli")
                                             -> ("Escherichia-Shigella", "coli", "binomial")
    """
    vocab = vocab or set()
    vocab_norm = vocab_norm or set()
    g_raw = str(genus_field).strip() if genus_field is not None else ""
    if not g_raw or g_raw.lower() in ("na", "nan", "none"):
        g_raw = ""
    if g_raw.lower() in ("unclassified", "unidentified", "uncultured"):
        g_raw = ""
    if not g_raw:
        return None, "", UNCLASSIFIED
    genus = harmonize_genus(g_raw)
    if is_unreal_genus(genus):
        return None, "", UNCLASSIFIED

    s = norm_tokens(species_field) if species_field is not None else ""
    if not s or s.lower() in ("na", "nan", "none"):
        return genus, "", GENUS_ONLY

    toks = strip_placeholder(s.split(" "), vocab, vocab_norm)
    if not toks:
        return genus, "", GENUS_ONLY

    # SILVA 的种名字段通常自带属名 ("Bacteroides uniformis"), 须与第 6 级属名一致;
    # 规则与 GMLP 侧共用 consume_genus_prefix()。
    toks, ok = consume_genus_prefix(toks, genus)
    if not ok or not toks:
        return genus, "", GENUS_ONLY

    epi, kind = _epithet_from(" ".join(toks))
    if epi is None:
        return genus, "", GENUS_ONLY
    return genus, epi, kind


def format_species(genus, epithet, kind):
    """(属, 种加词, 类型) -> 可比的规范种名。两端必须走同一个函数。"""
    if not genus:
        return "unclassified"
    if kind == GROUP and epithet:
        return f"{genus} {epithet}"
    if kind == BINOMIAL and epithet:
        return f"{genus} {epithet}"
    return f"{genus} sp."