"""
15_gmlp_species_prepare.py — 从 GMLP 补充材料中取出**种水平**丰度表 (关键发现)。

背景: 原先判定 "GMLP 只公开到属水平" 是基于 `taxonomy.txt` (Greengrass D_0..D_5,
只到属)。但作者随论文提供的 LEfSe 输入文件
  `level7_20-44_100-117vs66-85-subclass.txt`
其实是一张**种水平 (level 7) 相对丰度表**: 997 个样本
(= 20-44 的 314 + 66-85 的 386 + 100-117 的 297, 恰好对应三个年龄组),
1638 个种水平特征。有了它, Phase 4 的种水平分析可以**两端都做**,
不再受"长寿端只有属"的限制。

文件结构 (LEfSe 输入格式, 转置存放):
    行 = 特征, 列 = 样本, 第 1 列名 `sampleid`
    前两行是 LEfSe 的 `class` / `subclass` 标签行 -> 必须剔除, 不是分类单元
    特征名用下划线连接, 如 `Bacteroides_fragilis`、
    `Prevotella_9_uncultured_bacterium` (未培养占位)

命名归一化 (两端可比的关键):
    * `uncultured bacterium` / `uncultured organism` / `sp.` 等占位符
      -> 该特征实际只能到属, 记为 "<属> sp."
      (AD 端 DADA2+SILVA 对未定到种的 ASV 也用同样的 "<属> sp.", 因此可比)
    * 真双名 `Bacteroides_fragilis` -> "Bacteroides fragilis"
    * 属名含数字后缀 (Prevotella_9 / Ruminococcus_2 / Tyzzerella_4) 需用
      GMLP 自身的属名清单做最长前缀匹配才能正确切分, 不能简单按最后一个下划线切
    * 属名再做与 05_gmlp_harmonize.py 一致的数字后缀合并, 以便与 SILVA 端对齐

输出:
  data/gmlp/gmlp_species_relab.tsv          997 样本 x 种 (相对丰度)
  data/gmlp/gmlp_species_relab_genusagg.tsv 同数据的属水平聚合 (用于与 level-6 交叉验证)
  results/tables/gmlp_species_name_map.tsv  原始特征名 -> 归一化种名/属名

用法: python -I scripts/python/15_gmlp_species_prepare.py
"""
import os
import re
import sys

import numpy as np
import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")
sys.stdout.reconfigure(encoding="utf-8", errors="replace")

SRC_CANDIDATES = [
    os.path.join(ROOT, "data", "gmlp", "paper_lefse",
                 "level7_20-44_100-117vs66-85-subclass.txt"),
    r"D:\AD_brain_gut_data\GMLP_NatureAging_2023\data\Boxplot of differential "
    r"microbial compositions\lefse\level7_20-44_100-117vs66-85-subclass.txt",
    r"D:\AD_brain_gut_data\GMLP_NatureAging_2023\Boxplot of differential "
    r"microbial compositions\lefse\level7_20-44_100-117vs66-85-subclass.txt",
]

# ---- 占位短语 (环境/未培养参考序列名) 的识别 ------------------------------
# GMLP 种水平标签里 1638 个特征中约 700 个的"种加词"其实是 Greengenes/SILVA
# 的**环境参考序列名**, 不是真正的种。实测结尾词频次 (raw_feature 最后两个词):
#   uncultured bacterium 434 | uncultured organism 81 | gut metagenome 60
#   rumen bacterium 19 | Firmicutes bacterium 17 | group metagenome 10
#   alpha/beta/gamma proteobacterium | uncultured prokaryote | uncultured archaeon
#   <科名> bacterium (Ruminococcaceae/Clostridiaceae/Eubacteriaceae/Veillonellaceae)
#   compost bacterium ...
# 这些特征只能定到属 -> 记为 "<属> sp.", 与 AD 端 DADA2+SILVA 对未定种 ASV 的
# 命名方式一致, 两端才可比 (见 22_dada2_denoise.R 的 `ifelse(sp, sp., ...)`)。
#
# 教训 (两轮才做对):
#   v1 只按**单个词**从末尾 pop 匹配 PLACEHOLDER_RE —— "uncultured organism" 里
#      "organism" 单独不匹配该正则, 循环立刻停住, 于是 584 个特征变成
#      "Roseburia uncultured organism"、"Ruminococcaceae UCG-014 gut" 这类
#      **假种名**, 还被计入"真双名"。
#   v2 改成"剥短语"(头词+修饰词+门/目级大写词)后仍剩 293 条, 因为占位短语
#      还会出现在**中间**: `<属>_uncultured_<参考名>` (如
#      Blautia_uncultured_Blautia_sp.、Megasphaera_uncultured_Ruminococcus_sp.)。
#   v3 (现在) 分两段做:
#      A. 先剥**结尾**的占位短语 —— 这样 "Rikenellaceae RC9 gut group" 这类
#         合法属名末尾的 group 不会被误伤, 属名才能被完整匹配上;
#      B. 属名切出去后, 再看**剩下的种加词**里是否还含任何占位标记 —— 含则一律
#         降为 "sp."。这一步同时覆盖了中间型 (A 剥不掉的) 和
#         `<属>_<某科>_bacterium_<菌株号>` 这类环境菌株名。
# ---- 规则实现集中在 _taxon_names.py (两端共用) ------------------------------
# 上面那些规则**不再在本脚本里实现**: AD 端 (26_species_level.py) 必须用同一套
# "什么算真种名"的判断 —— 16S 的 SILVA 第 7 级同样大量是 "uncultured bacterium"
# 这类环境参考名 (实测是全库最常见的取值, 139,638 次)。若两侧各写一套, 任一侧改动
# 都会让交集在"哪些菌进候选表"这种看不出来的地方错位。故词表与函数都搬到
# scripts/python/_taxon_names.py, 这里只取回来, 保持单一实现来源。
#
# 导入方式: 脚本用 `python -I` 运行, 而 -I 会连带启用 -P, 即**不把脚本所在目录
# 加进 sys.path**, 所以不能写 `from _taxon_names import ...`。改用显式路径导入。
def _load_shared():
    import importlib.util
    path = os.path.join(ROOT, "scripts", "python", "_taxon_names.py")
    spec = importlib.util.spec_from_file_location("_taxon_names", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


_tn = _load_shared()
PLACEHOLDER_HEADS = _tn.PLACEHOLDER_HEADS
PLACEHOLDER_MODS = _tn.PLACEHOLDER_MODS
SPECIES_DISQUALIFIERS = _tn.SPECIES_DISQUALIFIERS
NON_EPITHET = _tn.NON_EPITHET
SUFFIX_RE = _tn.SUFFIX_RE
harmonize_genus = _tn.harmonize_genus
strip_placeholder = _tn.strip_placeholder
split_label = _tn.split_label


def load_genus_vocab():
    """GMLP 自身的属名清单 (level-6.txt 表头), 用于最长前缀匹配。

    这一项留在本脚本: 它读的是**项目数据**而不是命名规则, 只有 GMLP 侧需要。
    """
    cands = [
        os.path.join(ROOT, "data", "gmlp", "level-6.txt"),
        os.path.join(ROOT, "data", "gmlp", "level-6-20-44_66-85_100-117.txt"),
        os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab.tsv"),
    ]
    for p in cands:
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8", errors="replace") as f:
            hdr = f.readline().rstrip("\n").split("\t")
        vocab = [h for h in hdr[1:] if h]
        if vocab:
            print(f"属名清单来源: {os.path.basename(p)} ({len(vocab)} 个)")
            return vocab
    return []


def main():
    src = next((p for p in SRC_CANDIDATES if os.path.exists(p)), None)
    if src is None:
        print("[error] 找不到 level7 种水平文件。已查找:")
        for p in SRC_CANDIDATES:
            print("   ", p)
        return 1
    print(f"输入: {src}")

    raw = pd.read_csv(src, sep="\t", index_col=0, low_memory=False)
    print(f"原始 shape (特征 x 样本): {raw.shape}")

    # LEfSe 的 class/subclass 标签行不是分类单元
    drop = [i for i in raw.index if str(i).strip().lower() in ("class", "subclass")
            or str(i).strip().lower().startswith("class_")]
    if drop:
        print(f"剔除 LEfSe 标签行: {drop}")
        raw = raw.drop(index=drop)

    # 全部转数值
    mat = raw.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    print(f"特征数: {mat.shape[0]} | 样本数: {mat.shape[1]}")

    # ---- 样本与元数据对齐 ----
    meta = pd.read_csv(os.path.join(ROOT, "metadata", "gmlp_metadata.tsv"), sep="\t")
    mt = meta.set_index("Sample-id")
    cols = [c for c in mat.columns if c in mt.index]
    print(f"样本能在元数据中匹配上: {len(cols)} / {mat.shape[1]}")
    mat = mat[cols]
    sub = mt.loc[cols]
    print("年龄组分布:")
    print(sub["Group"].value_counts().to_string())

    # ---- 标签归一化 ----
    vocab = load_genus_vocab()
    vocab_norm = {v.lower(): v for v in vocab}
    # 清单也要做同一条数字后缀合并再比: 清单里是 "Ruminococcus 1"/"Ruminococcus 2",
    # 归一化后是 "Ruminococcus", 不合并会把这 30 个特征误报成"属名不在清单内"。
    vocab_h = {harmonize_genus(v) for v in vocab}
    print(f"\nGMLP 属名清单: {len(vocab)} 个 (合并数字后缀后 {len(vocab_h)} 个)")

    rows, species_labels, genus_labels = [], [], []
    for lab in mat.index:
        g, sp, stype = split_label(lab, set(vocab), vocab_norm)
        if g is None:
            species_labels.append("unclassified")
            genus_labels.append("unclassified")
        else:
            gh = harmonize_genus(g)
            species_labels.append(f"{gh} {sp}" if sp else f"{gh} sp.")
            genus_labels.append(gh)
        rows.append({"raw_feature": lab, "genus": g, "species_epithet": sp,
                     "species_type": stype,
                     "genus_harmonized": genus_labels[-1],
                     "species_normalized": species_labels[-1],
                     # 属名是否真的落在 GMLP 属名清单里。为 False 的多半是
                     # **科级**名 (Ruminococcaceae/Lachnospiraceae/Erysipelotrichaceae)
                     # 或 RDP 分支名 (W5053/F0332/TM7) —— 它们被当作"属"用是不严谨的,
                     # 但 AD 端在属未定到时会写 "<科>_unclassified", 故两边不会误撞。
                     # 下游取交集时可用此列把这类特征单独处理。
                     "genus_in_vocab": bool(g is not None and
                                            genus_labels[-1] in vocab_h)})

    nm = pd.DataFrame(rows)
    nm.to_csv(os.path.join(TAB, "gmlp_species_name_map.tsv"), sep="\t", index=False)

    print("\n特征类型分布 (species_type):")
    print(nm["species_type"].value_counts().to_string())
    n_binom = int((nm["species_type"] == "binomial").sum())
    print(f"-> 真双名 {n_binom} | group 名 {int((nm['species_type']=='group').sum())} | "
          f"仅到属 {int((nm['species_type']=='genus_only').sum())} | "
          f"未定 {int((nm['species_type']=='unclassified').sum())}")
    print(f"归一化后唯一属: {nm['genus_harmonized'].nunique()} | "
          f"唯一种名: {nm['species_normalized'].nunique()}")

    # ---- 审计: 归一化后是否还残留占位短语 --------------------------------
    # 这是防止"假种名"再次溜进下游的关键闸门。v1 就是因为 "organism"/"gut"
    # 这类词没被剥掉, 产生 584 个假种名 (如 "Roseburia uncultured organism"),
    # 还被当成真双名统计。此处把残留全部列出来, 一个都不放过。
    #
    # 查两件事 —— 都必须是**代码真正执行的那条不变式**, 否则审计只会自己产生假警报:
    #   (a) 种加词里不得残留占位词 (v1 的漏洞就在这里);
    #   (b) 属名不得是"假属名" —— 用 is_unreal_genus(), 而不是拿整个种名去比对
    #       占位词表。后者会把 "Candidatus Soleaferrea"(合法暂定属)、
    #       "FukuN18 freshwater group"(合法属名) 全部误报; 实测这样会误报 10 条,
    #       全是假警报。此外 genus_only 的规范名本来就以 " sp." 结尾, 也不能算残留。
    ep = nm["species_epithet"].fillna("").str.lower()
    hit = nm[[any(t in SPECIES_DISQUALIFIERS for t in e.split(" ")) for e in ep]]
    unreal = nm[[_tn.is_unreal_genus(g) for g in nm["genus_harmonized"]]]
    # 排除未定条目: 它们的 genus_harmonized 是哨兵值字符串 "unclassified" 本身,
    # 不查这一条会把全部 77 条未定记录当成"假属名"误报。
    unreal = unreal[unreal["species_type"] != "unclassified"]
    if len(hit):
        print(f"\n[warn] 归一化后仍含占位词的**种加词** {len(hit)} 条 (不应出现):")
        print(hit[["raw_feature", "species_normalized"]].head(15).to_string(index=False))
    elif len(unreal):
        print(f"\n[warn] 归一化后仍出现**假属名** {len(unreal)} 条 (不应出现):")
        print(unreal[["raw_feature", "genus_harmonized"]].head(15).to_string(index=False))
    else:
        print("\n[check] 占位短语已全部剥净 (种加词无残留, 且无假属名)")

    # ---- 审计: 属名是否落在 GMLP 属名清单内 ------------------------------
    n_no_vocab = int((~nm["genus_in_vocab"] & (nm["genus_harmonized"] != "unclassified")).sum())
    print(f"[check] 属名不在 GMLP 清单内的特征: {n_no_vocab}/{len(nm)} "
          f"(多为科级名/RDP 分支名, 见 name_map 的 genus_in_vocab 列; "
          f"另有 {int((nm['genus_harmonized']=='unclassified').sum())} 条完全未定)")
    if n_no_vocab:
        bad_g = nm[~nm["genus_in_vocab"] & (nm["genus_harmonized"] != "unclassified")]
        print("        最常见的前 10 个: " +
              ", ".join(f"{k}({v})" for k, v in
                        bad_g["genus_harmonized"].value_counts().head(10).items()))

    # 同一种名可能来自多个原始特征 -> 按**位置**分组求和
    # (mat.index 此时可能有重复标签, 用 Series 做 key 会走索引对齐而错位, 故传 ndarray)
    # mat.T 是 样本 x 特征, 特征在列上 -> axis=1
    # (mat.index 可能有重复标签, 用 Series 做 key 会走索引对齐而错位, 故传 ndarray)
    sp_mat = mat.T.groupby(np.asarray(species_labels), axis=1).sum().T   # 种 x 样本
    sp_mat = sp_mat.loc[sp_mat.index != "unclassified"]

    # 每样本归一化为相对丰度
    totals = sp_mat.sum(axis=0)
    print(f"\n每样本原始总和: 中位 {totals.median():.4f} | "
          f"最小 {totals.min():.4f} | 最大 {totals.max():.4f}")
    relab = sp_mat / totals.replace(0, np.nan)
    relab = relab.fillna(0.0)
    print(f"种水平相对丰度表: {relab.shape[1]} 样本 x {relab.shape[0]} 种")

    # 输出方向必须与 genus 表一致: 行 = 样本, 列 = 分类单元。
    # (gmlp_genus_relab.tsv 是 1575 样本 x 736 属; 若这里写成 种 x 样本,
    #  02/16 的 `relab.loc[meta["Sample-id"]]` 会直接 KeyError。)
    out = os.path.join(ROOT, "data", "gmlp", "gmlp_species_relab.tsv")
    relab.T.to_csv(out, sep="\t", float_format="%.8g")
    print(f"-> {out} ({relab.shape[1]} 样本 x {relab.shape[0]} 种)")

    # ---- 属水平聚合: 与官方 level-6 交叉验证 ----
    agg = mat.T.groupby(np.asarray(genus_labels), axis=1).sum().T
    agg = agg.loc[agg.index != "unclassified"]
    agg_rel = agg / agg.sum(axis=0).replace(0, np.nan)
    out2 = os.path.join(ROOT, "data", "gmlp", "gmlp_species_relab_genusagg.tsv")
    agg_rel.T.fillna(0.0).to_csv(out2, sep="\t", float_format="%.8g")
    print(f"-> {out2} (属水平聚合, 与 level-6.txt 对照用; 同样是 样本 x 属)")

    # 校验: 与已有属表比相关性 (抽样几个样本)
    gp = os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab_harmonized.tsv")
    if os.path.exists(gp):
        ref = pd.read_csv(gp, sep="\t", index_col=0)
        common_s = [s for s in agg_rel.columns if s in ref.index]
        common_g = [g for g in agg_rel.index if g in ref.columns]
        if common_s and common_g:
            # 注意 ravel 顺序: 两张表一张是 属x样本、一张是 样本x属,
            # 直接 ravel 会把 (属,样本) 与 (样本,属) 的顺序错配 -> 必须都转成 样本x属
            a = agg_rel.T.loc[common_s, common_g].values.ravel()
            b = ref.loc[common_s, common_g].values.ravel()
            r = np.corrcoef(a, b)[0, 1]
            print(f"\n校验: 种水平聚合 vs 官方属表 (harmonized) 重叠 "
                  f"{len(common_g)} 属 x {len(common_s)} 样本, Pearson r = {r:.4f}")
            # 逐属相关, 看是否有系统性错配 (整体 r 可能被极少数高通量属带偏)
            rs = []
            for g in common_g:
                x = agg_rel.loc[g, common_s].values
                y = ref.loc[common_s, g].values
                if np.std(x) > 0 and np.std(y) > 0:
                    rs.append(np.corrcoef(x, y)[0, 1])
            rs = np.array(rs)
            if rs.size:
                print(f"  逐属相关: 中位 {np.median(rs):.3f} | "
                      f">0.8 的属 {int((rs > 0.8).sum())}/{rs.size} "
                      f"({100*(rs>0.8).mean():.0f}%)")
            if r < 0.9:
                print("  [warn] 相关性偏低 — 检查 level7 与 level6 是否同一批样本/同一归一化")
                if rs.size and np.median(rs) > 0.8:
                    print("  [note] 逐属相关很高 -> 整体 r 低是少数极端属造成的, 数据本身可用")
    return 0


if __name__ == "__main__":
    sys.exit(main())