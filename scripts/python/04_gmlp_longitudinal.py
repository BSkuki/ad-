"""
04_gmlp_longitudinal.py — GMLP 百岁老人 1.5 年随访子队列: 配对分析。

问题: 横断面看到的"年轻态保留"菌属, 在同一个体 1.5 年后是继续升高、稳定还是回落?
      即: 长寿菌群特征是"稳定维持"还是"动态逆龄"?

方法: 属水平 CLR, 配对 Wilcoxon 符号秩检验 (baseline vs follow-up),
      与 Phase1 的"年轻态保留"标签做富集检验 (Fisher)。

输出: results/tables/gmlp_longitudinal_paired.tsv
      results/tables/gmlp_longitudinal_summary.tsv

用法: python -I scripts/python/04_gmlp_longitudinal.py
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = r"D:\AD_brain_gut_project"


def clr(mat):
    x = mat.astype(float).copy()
    out = np.zeros_like(x)
    for j in range(x.shape[1]):
        col = x[:, j]
        nz = col[col > 0]
        if nz.size == 0:
            continue
        col = np.where(col > 0, col, 0.5 * nz.min())
        out[:, j] = col
    gm = np.exp(np.log(out).mean(axis=1, keepdims=True))
    return np.log(out / gm)


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    r = p[order] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(r, 0, 1)
    return out


def load_followup_genus():
    """随访样本在单独的 ASV 计数表里: 用 taxonomy.txt 折叠到属水平。"""
    ft = pd.read_csv(os.path.join(ROOT, "data", "gmlp", "feature-table.txt"),
                     sep="\t", index_col=0)
    tax = pd.read_csv(os.path.join(ROOT, "data", "gmlp", "taxonomy.txt"),
                      sep="\t", index_col=0)
    genus = tax["Taxon"].str.extract(r"D_5__([^;]+)")[0]
    genus = genus.reindex(ft.index)
    mat = ft.T.copy()                     # samples x ASV
    mat = mat.T                           # ASV x samples (与 genus 索引对齐)
    mat["__genus__"] = genus.values       # genus 已按 ft.index 对齐
    g = mat.groupby("__genus__", dropna=False).sum().T
    g.index.name = "Sample-id"
    g.columns = [c if isinstance(c, str) else "unclassified" for c in g.columns]
    relab = g.div(g.sum(axis=0), axis=1)  # 按样本归一
    return relab


def main():
    relab = load_followup_genus()
    print("随访属水平表:", relab.shape)
    fu = pd.read_csv(os.path.join(ROOT, "data", "gmlp", "metadata_follow-up.txt"),
                     sep="\t")
    fu.columns = [c.strip() for c in fu.columns]
    print("follow-up metadata cols:", list(fu.columns))
    print("n rows:", len(fu), "| Sample:", fu["Sample"].value_counts().to_dict())

    # 配对: Sample 形如 "B-3"/"F-3", 用编号配对, Group 给分期
    fu["pair_id"] = fu["Sample"].astype(str).str.split("-").str[-1]
    piv = fu.pivot_table(index="pair_id", columns="Group", values="Sample-id",
                         aggfunc="first")
    piv = piv.dropna(subset=["Baseline", "Follow-up"])
    print(f"完整配对数: {len(piv)}")
    base_ids = piv["Baseline"].tolist()
    fu_ids = piv["Follow-up"].tolist()
    keep = [s for s in base_ids + fu_ids if s in relab.index]
    print(f"两期样本都在丰度表中的: {len(keep)}/{2*len(piv)}")

    stats_tbl = pd.read_csv(os.path.join(ROOT, "results", "tables",
                                         "gmlp_genus_stats.tsv"), sep="\t",
                            index_col=0)
    taxa = [t for t in stats_tbl.index if t in relab.columns]
    # Phase 1 过滤标准: 重新计算流行度
    sub = relab.loc[[s for s in base_ids + fu_ids if s in relab.index]]
    prev = (sub > 0).mean(axis=0)
    keep_taxa = [t for t in taxa if prev[t] >= 0.10 and sub[t].mean() >= 1e-4]
    print(f"纳入配对分析的属: {len(keep_taxa)}")

    X = clr(relab.loc[[s for s in base_ids + fu_ids if s in relab.index], keep_taxa].values)
    idx = {s: i for i, s in enumerate([s for s in base_ids + fu_ids
                                       if s in relab.index])}
    usable = [(b, f) for b, f in zip(base_ids, fu_ids) if b in idx and f in idx]
    bi = np.array([idx[b] for b, _ in usable])
    fi = np.array([idx[f] for _, f in usable])
    print(f"最终配对 n = {len(usable)}")

    res = []
    for k, t in enumerate(keep_taxa):
        a, b = X[bi, k], X[fi, k]
        if np.allclose(a, b):
            continue
        w, p = stats.wilcoxon(a, b, zero_method="wilcox")
        res.append({
            "genus": t,
            "n_pairs": len(usable),
            "median_clr_baseline": float(np.median(a)),
            "median_clr_followup": float(np.median(b)),
            "delta_clr_fu_minus_bl": float(np.median(b) - np.median(a)),
            "mean_delta_clr": float(np.mean(b - a)),
            "p_paired": float(p),
            "n_increase": int((b > a).sum()),
            "n_decrease": int((b < a).sum()),
        })
    df = pd.DataFrame(res).set_index("genus")
    df["fdr_paired"] = bh(df["p_paired"].values)
    df = df.join(stats_tbl[["signature", "diff_clr_100-117_vs_66-85"]])
    df = df.sort_values("mean_delta_clr", ascending=False)
    df.to_csv(os.path.join(ROOT, "results", "tables",
                           "gmlp_longitudinal_paired.tsv"), sep="\t",
              float_format="%.6g")

    # 富集检验: "年轻态保留" 属是否更倾向在随访中升高?
    df["increased_sig"] = (df["fdr_paired"] < 0.05) & (df["mean_delta_clr"] > 0)
    df["direction"] = np.where(df["mean_delta_clr"] > 0, "up", "down")
    tab = pd.crosstab(df["signature"].str.contains("retained"),
                      df["direction"])
    print("\n方向 × 年轻态保留 标签:\n", tab)
    orr, p_fisher = stats.fisher_exact(tab.values) if tab.shape == (2, 2) else (np.nan, np.nan)
    n_sig = int((df["fdr_paired"] < 0.05).sum())
    summary = pd.DataFrame([
        {"metric": "n_pairs", "value": len(usable)},
        {"metric": "n_genera_tested", "value": len(df)},
        {"metric": "n_genera_fdr_sig", "value": n_sig},
        {"metric": "n_up", "value": int((df.direction == 'up').sum())},
        {"metric": "n_down", "value": int((df.direction == 'down').sum())},
        {"metric": "fisher_OR_retained_vs_direction", "value": orr},
        {"metric": "fisher_p", "value": p_fisher},
    ])
    summary.to_csv(os.path.join(ROOT, "results", "tables",
                                "gmlp_longitudinal_summary.tsv"), sep="\t",
                   index=False)
    print("\n=== summary ===")
    print(summary.to_string(index=False))
    print("\n=== 随访中升高最多的 12 个属 ===")
    print(df.head(12)[["mean_delta_clr", "fdr_paired", "n_increase",
                       "signature"]].to_string())
    print("\n=== 随访中降低最多的 8 个属 ===")
    print(df.tail(8)[["mean_delta_clr", "fdr_paired", "n_increase",
                      "signature"]].to_string())


if __name__ == "__main__":
    sys.exit(main())