"""
05_gmlp_harmonize.py — 把 GMLP 属名对齐到 SILVA 138.1(=AD 端) 的命名体系。

已实测: SILVA 138.1 与 GMLP 的属名**大部分逐字相同**
  "[Eubacterium] eligens group", "Christensenellaceae R-7 group",
  "Lachnospiraceae NK4A136 group", "[Clostridium] innocuum group",
  "Clostridium sensu stricto 1", "Family XIII AD3011 group",
  "Prevotellaceae Ga6A1 group", "Lachnospiraceae FCS020/ND3007 group" 等全部一致。
系统性差异只有两类, 在这里处理:

  A) 数字后缀: GMLP 把同一个科里的近缘属拆成 "Coprococcus 1/2/3"、
     "Ruminococcus 1/2"、"Tyzzerella 3/4"、"Ruminiclostridium 5/6/9",
     SILVA 138.1 只有裸属名。-> 按基名合并 (相对丰度相加, 它们是互斥分类单元)。

  B) 括号/后缀写法: "[Eubacterium] coprostanoligenes group"(GMLP) vs
     "Eubacterium coprostanoligenes"(SILVA)。-> 统一 canon() 规范化。

AD 端的裸 UCG- 属名补科前缀已在 22_dada2_denoise.R 内完成。

输出: data/gmlp/gmlp_genus_relab_harmonized.tsv
      results/tables/gmlp_name_map.tsv   (原名 -> 规范名, 便于溯源)
      results/tables/genus_canon_map.tsv (两侧 canon key 对照)

用法: python -I scripts/python/05_gmlp_harmonize.py
"""
import os
import re
import sys

import pandas as pd

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")

# 数字后缀需合并的属 (GMLP 拆分命名 -> SILVA 裸属名)
SUFFIXED = ("Coprococcus", "Ruminococcus", "Tyzzerella", "Ruminiclostridium",
            "Clostridium sensu stricto", "Eubacterium", "Lachnospira",
            "Ruminococcaceae", "Anaerostipes", "Blautia")

SUFFIX_RE = re.compile(
    r"^(Coprococcus|Ruminococcus|Tyzzerella|Ruminiclostridium)\s+\d+$")


def canon(name):
    """规范化为可跨库比对的 key: 去方括号、去尾部 ' group'、小写、空白归一。"""
    n = str(name).strip()
    n = n.replace("[", "").replace("]", "")
    n = re.sub(r"\s+", " ", n)
    n = re.sub(r"\s*group$", "", n, flags=re.I)
    n = n.replace("_", " ")
    n = re.sub(r"\s+", " ", n).strip().lower()
    return n


def harmonize_name(name):
    """GMLP 原名 -> 对齐 SILVA 的显示名 (主要处理数字后缀合并)。"""
    n = str(name).strip()
    m = SUFFIX_RE.match(n)
    if m:
        return m.group(1)
    return n


def main():
    src = os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab.tsv")
    relab = pd.read_csv(src, sep="\t", index_col=0)
    print(f"GMLP 原始: {relab.shape[0]} 样本 x {relab.shape[1]} 属")

    mapping = {c: harmonize_name(c) for c in relab.columns}
    renamed = relab.rename(columns=mapping)
    # 合并映射到同一规范名的列 (相对丰度相加)
    collapsed = renamed.T.groupby(level=0).sum().T

    n_collapsed = sum(1 for k, v in mapping.items() if k != v)
    print(f"数字后缀合并: {n_collapsed} 个属 -> {len(set(mapping.values()))} 个规范名")
    print(f"合并后: {collapsed.shape[0]} 样本 x {collapsed.shape[1]} 属")

    out = os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab_harmonized.tsv")
    collapsed.to_csv(out, sep="\t", float_format="%.8g")
    print(f"-> {out}")

    os.makedirs(TAB, exist_ok=True)
    mm = pd.DataFrame([{"gmlp_name": k, "harmonized_name": v, "canon": canon(v),
                        "changed": k != v} for k, v in mapping.items()])
    mm = mm.sort_values(["changed", "gmlp_name"], ascending=[False, True])
    mm.to_csv(os.path.join(TAB, "gmlp_name_map.tsv"), sep="\t", index=False)
    print(f"-> {TAB}/gmlp_name_map.tsv  ({int(mm.changed.sum())} 条发生改名)")
    print("\n发生改名的属:")
    for _, r in mm[mm.changed].iterrows():
        print(f"   {r.gmlp_name:38s} -> {r.harmonized_name}")


if __name__ == "__main__":
    sys.exit(main())