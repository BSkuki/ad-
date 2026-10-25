"""
03_gmlp_figures.py — GMLP 广西长寿队列 Phase 1 图件。

Fig1A  年龄序列箱线图: 关键"年轻态保留"菌属的相对丰度 (有序蓝色阶)
Fig1B  效应量四象限图: 百岁 vs 老人 × 青年 vs 老人
Fig1C  年龄轨迹 (LOESS 平滑): 四象限代表菌属

配色遵循 dataviz 规范: 有序编码用单色阶 (已通过 validator), 类别编码用固定顺序,
发散编码用 蓝<->红 + 灰中点。

用法: python -I scripts/python/03_gmlp_figures.py
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = r"D:\AD_brain_gut_project"
FIG = os.path.join(ROOT, "results", "figures")

# ---- 设计令牌 (dataviz 参考palette, 已通过 validate_palette.js) ----
ORDINAL = ["#86b6ef", "#5598e7", "#2a78d6", "#1c5cab", "#0d366b"]   # 有序: 年龄
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
DIVERGE_POS = "#2a78d6"
DIVERGE_NEG = "#d03b3b"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"

AGE_ORDER = ["20-44", "45-65", "66-85", "90-99", "100-117"]

plt.rcParams.update({
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "font.family": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
    "axes.unicode_minus": False,
    "font.size": 9,
    "axes.edgecolor": AXIS,
    "axes.linewidth": 0.8,
    "axes.labelcolor": INK2,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "text.color": INK,
    "axes.titlesize": 10,
    "legend.frameon": False,
})


def load():
    relab = pd.read_csv(os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab.tsv"),
                        sep="\t", index_col=0)
    meta = pd.read_csv(os.path.join(ROOT, "metadata", "gmlp_metadata.tsv"), sep="\t")
    meta = meta[meta["Sample-id"].isin(relab.index)].reset_index(drop=True)
    stats = pd.read_csv(os.path.join(ROOT, "results", "tables", "gmlp_genus_stats.tsv"),
                        sep="\t", index_col=0)
    return relab.loc[meta["Sample-id"]], meta, stats


def clean_axes(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(AXIS)
    ax.spines["bottom"].set_color(AXIS)
    ax.grid(True, axis=grid_axis, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)


def fig1a(relab, meta, stats, genera):
    fig, axes = plt.subplots(3, 3, figsize=(9.2, 7.6), sharex=True)
    for ax, g in zip(axes.ravel(), genera):
        data = [relab.loc[(meta["Group"] == grp).values, g].values * 100
                for grp in AGE_ORDER]
        bp = ax.boxplot(
            [np.log10(np.clip(d, 1e-4, None)) for d in data],
            patch_artist=True, widths=0.6, showfliers=False,
            medianprops=dict(color=SURFACE, lw=1.6),
            whiskerprops=dict(color=AXIS, lw=0.9),
            capprops=dict(color=AXIS, lw=0.9),
            boxprops=dict(lw=0.8),
        )
        for patch, c in zip(bp["boxes"], ORDINAL):
            patch.set_facecolor(c)
            patch.set_edgecolor(SURFACE)
            patch.set_linewidth(1.0)
        # 中位数点: 每个年龄组的中位相对丰度 (直接标注在轴上方)
        ax.set_title(g, fontsize=9, color=INK, pad=4, style="italic")
        ax.set_ylim(-4, 1.6)
        ax.set_yticks([-4, -3, -2, -1, 0, 1])
        ax.set_yticklabels(["$10^{-4}$", "$10^{-3}$", "$10^{-2}$", "$10^{-1}$",
                            "$10^{0}$", "$10^{1}$"], fontsize=7.5)
        clean_axes(ax)
        for k, d in enumerate(data):
            med = np.median(d[d > 0]) if (d > 0).any() else np.nan
            if np.isfinite(med):
                ax.text(k + 1, 1.35, f"{med:.2f}", ha="center", va="bottom",
                        fontsize=6.2, color=INK2)
    axes[0, 0].set_ylabel("相对丰度 (%)", fontsize=8.5, color=INK2)
    for ax in axes[-1]:
        ax.set_xticks(range(1, 6))
        ax.set_xticklabels(["20-44", "45-65", "66-85", "90-99", "100-117"],
                           fontsize=7.5, rotation=45, ha="right")
    fig.text(0.5, 0.015, "年龄组 (岁)", ha="center", fontsize=8.5, color=INK2)
    handles = [Line2D([0], [0], marker="s", ls="", ms=8, mfc=c, mec=SURFACE, label=l)
               for c, l in zip(ORDINAL, AGE_ORDER)]
    fig.legend(handles=handles, loc="upper right", bbox_to_anchor=(0.995, 0.995),
               ncol=1, fontsize=7.5, labelcolor=INK2, title="年龄组",
               title_fontsize=7.5)
    fig.suptitle("广西长寿队列中“年轻态保留”菌属随年龄的丰度变化",
                 x=0.02, ha="left", fontsize=10.5, color=INK, y=0.995)
    fig.tight_layout(rect=[0, 0.03, 1, 0.965])
    out = os.path.join(FIG, "Fig1A_youth_retained_genera_boxplot.png")
    fig.savefig(out, dpi=300, facecolor=SURFACE)
    fig.savefig(out.replace(".png", ".pdf"), facecolor=SURFACE)
    plt.close(fig)
    print("wrote", out)


def fig1b(stats):
    x = stats["diff_clr_100-117_vs_66-85"]
    y = stats["diff_clr_20-44_vs_66-85"]
    sig1 = stats["fdr_100-117_vs_66-85"] < 0.05
    sig2 = stats["fdr_20-44_vs_66-85"] < 0.05
    colors = {k: [] for k in range(3)}
    classes = []
    for i in stats.index:
        a, b = sig1[i], sig2[i]
        cls = 0 if not a else (2 if b else 1)
        classes.append(cls)
    classes = np.array(classes)
    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    ax.axhline(0, color=AXIS, lw=0.9, zorder=1)
    ax.axvline(0, color=AXIS, lw=0.9, zorder=1)
    labels_map = {
        0: ("无显著差异 (FDR≥0.05)", CAT[2]),
        1: ("仅百岁特异 (百岁 vs 老人)", CAT[0]),
        2: ("百岁与青年同向 (年轻态)", CAT[1]),
    }
    for k in (0, 1, 2):
        m = classes == k
        ax.scatter(x[m], y[m], s=34, c=labels_map[k][1], alpha=0.85 if k else 0.35,
                   edgecolors=SURFACE, linewidths=1.0, zorder=3,
                   label=f"{labels_map[k][0]}  (n={int(m.sum())})")
    # 直接标注最具代表性的菌属 (贪心避让, 避免标签重叠)
    lab = pd.DataFrame({"genus": stats.index, "x": x.values, "y": y.values})
    lab["imp"] = np.abs(lab.x) * 1.0 + np.abs(lab.y) * 0.6
    offset_pool = [(6, 5), (6, -11), (-6, 5), (-6, -11), (6, 14), (6, -20),
                   (-6, 14), (-6, -20)]
    placed = []
    span = max(np.nanmax(np.abs(x.values)), np.nanmax(np.abs(y.values)))
    thr_x, thr_y = span * 0.30, span * 0.085
    for _, r in lab.nlargest(16, "imp").iterrows():
        for dx, dy in offset_pool:
            pick = (dx, dy)
            if not any(abs(r.x - px) < thr_x and abs(r.y - py) < thr_y
                       for px, py in placed):
                break
        placed.append((r.x, r.y))
        ha = "left" if pick[0] > 0 else "right"
        ax.annotate(r.genus, (r.x, r.y), textcoords="offset points", xytext=pick,
                    fontsize=6.8, color=INK2, style="italic", ha=ha)
    lim = np.nanmax(np.abs(np.concatenate([x.values, y.values]))) * 1.15
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("效应量  ΔCLR  (100-117 岁 vs 66-85 岁)", fontsize=8.5)
    ax.set_ylabel("效应量  ΔCLR  (20-44 岁 vs 66-85 岁)", fontsize=8.5)
    ax.set_title("长寿富集菌的两个维度：百岁特异 vs 年轻态保留",
                 fontsize=10, color=INK, loc="left")
    clean_axes(ax, "both")
    ax.legend(loc="lower right", fontsize=7.4, labelcolor=INK2)
    fig.tight_layout()
    out = os.path.join(FIG, "Fig1B_effect_quadrant.png")
    fig.savefig(out, dpi=300, facecolor=SURFACE)
    fig.savefig(out.replace(".png", ".pdf"), facecolor=SURFACE)
    plt.close(fig)
    print("wrote", out)


def fig1c(relab, meta, genera):
    fig, axes = plt.subplots(1, len(genera), figsize=(3.1 * len(genera), 3.2), sharey=True)
    ages = pd.to_numeric(meta["age"], errors="coerce").values
    for ax, g in zip(np.atleast_1d(axes), genera):
        v = relab[g].values * 100
        vv = np.log10(np.clip(v, 1e-4, None))
        ax.scatter(ages, vv, s=6, c=CAT[0], alpha=0.10, edgecolors="none", zorder=2)
        # 分箱中位数 + 平滑
        bins = np.arange(20, 121, 10)
        idx = np.digitize(ages, bins) - 1
        xs, ys = [], []
        for b in range(len(bins) - 1):
            m = idx == b
            if m.sum() >= 8:
                xs.append(np.median(ages[m]))
                ys.append(np.median(vv[m]))
        ax.plot(xs, ys, color=CAT[1], lw=2.0, marker="o", ms=5,
                mec=SURFACE, mew=1.0, zorder=4)
        ax.set_title(g, fontsize=9, style="italic", color=INK)
        clean_axes(ax)
        ax.set_ylim(-4, 1.6)
        ax.set_xticks([20, 60, 100])
        for t in ax.get_xticklabels():
            t.set_fontsize(7.5)
        for t in ax.get_yticklabels():
            t.set_fontsize(7.5)
    np.atleast_1d(axes)[0].set_ylabel("相对丰度 (%)  [log10]", fontsize=8.5)
    np.atleast_1d(axes)[0].set_yticklabels(
        ["$10^{-4}$", "$10^{-3}$", "$10^{-2}$", "$10^{-1}$", "$10^{0}$", "$10^{1}$"],
        fontsize=7.5)
    fig.text(0.5, 0.01, "年龄 (岁)", ha="center", fontsize=8.5, color=INK2)
    fig.suptitle("年龄轨迹：非单调回升（散点=个体，折线=十分位中位数）",
                 x=0.02, ha="left", fontsize=10.5, color=INK)
    fig.tight_layout(rect=[0, 0.04, 1, 0.93])
    out = os.path.join(FIG, "Fig1C_age_trajectory.png")
    fig.savefig(out, dpi=300, facecolor=SURFACE)
    fig.savefig(out.replace(".png", ".pdf"), facecolor=SURFACE)
    plt.close(fig)
    print("wrote", out)


def main():
    os.makedirs(FIG, exist_ok=True)
    relab, meta, stats = load()
    retained = stats[stats["signature"].str.contains("retained")].sort_values(
        "diff_clr_100-117_vs_66-85", ascending=False).head(9).index.tolist()
    fig1a(relab, meta, stats, retained)
    fig1b(stats)
    fig1c(relab, meta, ["Sutterella", "Bilophila", "Odoribacter", "Faecalibacterium"])
    pd.Series(retained, name="genus").to_csv(
        os.path.join(ROOT, "results", "tables", "gmlp_top_retained_genera.tsv"),
        sep="\t", index=False)


if __name__ == "__main__":
    sys.exit(main())