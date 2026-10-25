"""
40_figures.py — 生成全部图件 (Phase 1/3/6)。

图件清单:
  fig1_gmlp_signature.png     长寿端 signature 分类 + top 效应量
  fig2_age_trajectory.png     候选菌年龄轨迹 (关键: 非单调"85 岁后回升")
  fig3_ad_volcano.png         各 AD 队列属水平火山图
  fig4_ad_forest.png          候选菌跨队列森林图 (meta 合并)
  fig5_quadrant.png           四象限: 长寿效应量 x AD 效应量
  fig6_meta_heterogeneity.png I² 与跨队列方向一致性
  fig7_mr_forest.png          MR 结果森林图 (若已跑 30_mr.py)

用法: python -I scripts/python/40_figures.py
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")
FIG = os.path.join(ROOT, "results", "figures")
MRDIR = os.path.join(ROOT, "results", "mr")

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
os.makedirs(FIG, exist_ok=True)

for cand in ("Microsoft YaHei", "SimHei", "Noto Sans CJK SC"):
    try:
        font_manager.findfont(cand, fallback_to_default=False)
        plt.rcParams["font.sans-serif"] = [cand]
        break
    except Exception:
        continue
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 150
plt.rcParams["savefig.bbox"] = "tight"

AD_C, PROT_C, GRAY = "#c0392b", "#2471a3", "#bdc3c7"
C1 = "diff_clr_100-117_vs_66-85"
F1 = "fdr_100-117_vs_66-85"
SIG_LABEL = {"youth-associated retained": "#1e8449",
             "centenarian-enriched": "#7dcea0",
             "aging-like depletion": "#c0392b",
             "centenarian-depleted": "#e59866",
             "not significant": "#bdc3c7"}


def gstats_path():
    p = os.path.join(TAB, "gmlp_genus_stats_harmonized.tsv")
    return p if os.path.exists(p) else os.path.join(TAB, "gmlp_genus_stats.tsv")


def save(fig, name):
    fig.savefig(os.path.join(FIG, name), dpi=200)
    plt.close(fig)
    print(f"  -> {name}")


# ---------------------------------------------------------------- fig1
def fig1_signature():
    sp = os.path.join(TAB, "gmlp_signature_summary_harmonized.tsv")
    if not os.path.exists(sp):
        sp = os.path.join(TAB, "gmlp_signature_summary.tsv")
    if not os.path.exists(sp):
        print("[skip] fig1"); return
    s = pd.read_csv(sp, sep="\t")
    g = pd.read_csv(gstats_path(), sep="\t", index_col=0)

    fig, ax = plt.subplots(1, 2, figsize=(14, 5.6),
                           gridspec_kw={"width_ratios": [1, 1.4]})
    ax[0].barh(range(len(s)), s["n_genera"],
               color=[SIG_LABEL.get(l.split(" (")[0], "#95a5a6") for l in s["signature"]])
    ax[0].set_yticks(range(len(s)))
    ax[0].set_yticklabels([l.split(" (")[0] for l in s["signature"]], fontsize=9)
    ax[0].invert_yaxis()
    ax[0].set_xlabel("属数量")
    ax[0].set_title("A · GMLP 广西长寿队列 signature 分类", fontsize=11)
    for i, v in enumerate(s["n_genera"]):
        ax[0].text(v + 0.6, i, str(v), va="center", fontsize=9)

    sig = g[g[F1] < 0.05]
    if len(sig) >= 6:
        top = pd.concat([sig.nlargest(12, C1), sig.nsmallest(12, C1)])
        ax[1].barh(range(len(top)), top[C1],
                   color=[PROT_C if v > 0 else AD_C for v in top[C1]])
        ax[1].set_yticks(range(len(top)))
        ax[1].set_yticklabels(top.index, fontsize=8)
        ax[1].axvline(0, color="k", lw=.8)
        ax[1].invert_yaxis()
        ax[1].set_xlabel("ΔCLR (100–117 岁 vs 66–85 岁)")
        ax[1].set_title("B · 百岁老人效应最强的 24 个属 (FDR<0.05)", fontsize=11)
    fig.suptitle("图 1 · 广西长寿队列 (GMLP) 属水平差异与长寿 signature", fontsize=12.5)
    save(fig, "fig1_gmlp_signature.png")


# ---------------------------------------------------------------- fig2
def fig2_age_trajectory():
    rp = os.path.join(ROOT, "data", "gmlp", "gmlp_genus_relab_harmonized.tsv")
    if not os.path.exists(rp):
        print("[skip] fig2: 缺 harmonized relab"); return
    relab = pd.read_csv(rp, sep="\t", index_col=0)
    meta = pd.read_csv(os.path.join(ROOT, "metadata", "gmlp_metadata.tsv"), sep="\t")
    meta = meta[meta["Sample-id"].isin(relab.index)].reset_index(drop=True)
    relab = relab.loc[meta["Sample-id"]]
    st = pd.read_csv(gstats_path(), sep="\t", index_col=0)

    sig = st[st[F1] < 0.05]
    pick = list(pd.concat([sig.nlargest(5, C1), sig.nsmallest(5, C1)]).index)

    age = pd.to_numeric(meta["age"], errors="coerce").values
    labs = ["20–44", "45–65", "66–85", "86–99", "100+"]
    bidx = np.digitize(age, [45, 66, 86, 100])

    fig, axes = plt.subplots(2, 5, figsize=(20, 7.2), sharex=True)
    for k, gn in enumerate(pick):
        ax = axes.flat[k]
        if gn not in relab.columns:
            ax.axis("off"); continue
        v = np.log10(relab[gn].values + 1e-6)
        means, sems = [], []
        for b in range(len(labs)):
            m = bidx == b
            means.append(np.mean(v[m]) if m.sum() else np.nan)
            sems.append(np.std(v[m], ddof=1) / np.sqrt(m.sum()) if m.sum() > 1 else 0)
        col = PROT_C if st.loc[gn, C1] > 0 else AD_C
        ax.errorbar(range(len(labs)), means, yerr=sems, marker="o", color=col,
                    capsize=3, lw=1.8, ms=4)
        ax.set_xticks(range(len(labs)))
        ax.set_xticklabels(labs, rotation=40, ha="right", fontsize=8)
        ax.set_title(gn[:36], fontsize=9)
        ax.grid(alpha=.25)
        ax.text(.02, .96, st.loc[gn, "signature"].split(" (")[0], transform=ax.transAxes,
                fontsize=6.5, va="top", color="gray")
        ax.text(.98, .04, f"FDR={st.loc[gn, F1]:.1e}", transform=ax.transAxes,
                fontsize=6.5, ha="right", color="gray")
    for ax in axes[:, 0]:
        ax.set_ylabel("log10(相对丰度)", fontsize=9)
    fig.suptitle("图 2 · 候选菌年龄轨迹 (GMLP, 各年龄组均值 ± SEM) — 关注 100+ 端的回升",
                 fontsize=12.5)
    save(fig, "fig2_age_trajectory.png")


# ---------------------------------------------------------------- fig3
def fig3_ad_volcano():
    files = sorted(f for f in os.listdir(TAB)
                   if f.startswith("ad_PRJ") and f.endswith("_genus_stats.tsv"))
    if not files:
        print("[skip] fig3"); return
    n = len(files)
    cols = min(2, n)
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(7 * cols, 5.2 * rows), squeeze=False)
    for k, f in enumerate(files):
        ax = axes.flat[k]
        d = pd.read_csv(os.path.join(TAB, f), sep="\t")
        if "contrast" in d.columns:
            d = d[d["contrast"] == "AD_vs_CTRL"]
        acc = f.replace("ad_", "").replace("_genus_stats.tsv", "")
        x = d["diff_clr"].values
        y = -np.log10(np.clip(d["fdr"].values, 1e-300, None))
        s = d["fdr"].values < 0.05
        ax.scatter(x[~s], y[~s], s=13, c=GRAY, alpha=.75)
        ax.scatter(x[s], y[s], s=22,
                   c=[AD_C if v > 0 else PROT_C for v in x[s]], alpha=.85)
        ax.axvline(0, color="k", lw=.7, ls="--")
        ax.axhline(-np.log10(.05), color="gray", lw=.7, ls=":")
        ax.set_title(f"{acc}  ({int(s.sum())} 个 FDR<0.05 / {len(d)} 属)", fontsize=10)
        ax.set_xlabel("ΔCLR (AD − CTRL)"); ax.set_ylabel("−log10(FDR)")
        ax.grid(alpha=.2)
    for k in range(n, rows * cols):
        axes.flat[k].axis("off")
    fig.suptitle("图 3 · 各 AD 队列属水平火山图 (红=AD 富集, 蓝=AD 耗竭)", fontsize=12.5)
    fig.tight_layout()
    save(fig, "fig3_ad_volcano.png")


# ---------------------------------------------------------------- fig4
def fig4_ad_forest():
    p = os.path.join(TAB, "ad_meta_genus.tsv")
    if not os.path.exists(p):
        print("[skip] fig4"); return
    m = pd.read_csv(p, sep="\t")
    picks = []
    for fn in ("candidates_protective.tsv", "candidates_risk.tsv"):
        fp = os.path.join(TAB, fn)
        if os.path.exists(fp):
            picks += list(pd.read_csv(fp, sep="\t")["genus"].head(10))
    if not picks:
        picks = list(m.nsmallest(14, "p")["genus"])
    m = m[m["genus"].isin(picks)].drop_duplicates("genus").sort_values("pooled_g")
    if m.empty:
        print("[skip] fig4: 候选属不在 meta 表内"); return

    cohorts = sorted({c for s in m["cohorts"] for c in s.split(",")})
    cmap = {c: plt.cm.tab10(i) for i, c in enumerate(cohorts)}
    h = 0.26 * (len(cohorts) + 1)
    fig, ax = plt.subplots(figsize=(11, max(5, 0.55 * len(m) + 2)))

    for i, (_, r) in enumerate(m.iterrows()):
        y0 = i * h
        ax.errorbar(r["pooled_g"], y0, xerr=1.96 * r["se_pooled"],
                    fmt="D", color="k", ms=7, capsize=3, lw=2,
                    markeredgecolor="white", zorder=5)
        detail = dict(kv.split("=") for kv in r["per_cohort_g"].split(";"))
        for j, (acc, gv) in enumerate(detail.items()):
            try:
                gv = float(gv)
            except ValueError:
                continue
            ax.scatter(gv, y0 + (j + 1) * 0.26, s=46, color=cmap.get(acc, "gray"),
                       edgecolor="white", lw=.6, zorder=4)
    ax.axvline(0, color="k", lw=.9, ls="--")
    ax.set_yticks([i * h for i in range(len(m))])
    ax.set_yticklabels([f"{g}  (k={k}, I²={i:.0f}%)"
                        for g, k, i in zip(m["genus"], m["k_cohorts"], m["I2_pct"])],
                       fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Hedges' g (AD − CTRL)  ·  黑色菱形 = 随机效应合并估计")
    handles = [plt.Line2D([], [], marker="o", ls="", color=cmap[c], label=c)
               for c in cohorts]
    ax.legend(handles=handles, fontsize=7.5, loc="lower right", ncol=2)
    ax.grid(axis="x", alpha=.25)
    ax.set_title("图 4 · 候选菌在 4 个 AD 队列中的效应与随机效应合并", fontsize=12)
    save(fig, "fig4_ad_forest.png")


# ---------------------------------------------------------------- fig5
def fig5_quadrant():
    p = os.path.join(TAB, "intersect_quadrant.tsv")
    if not os.path.exists(p):
        print("[skip] fig5: 需先跑 25_intersect_candidates.py"); return
    q = pd.read_csv(p, sep="\t")
    fig, ax = plt.subplots(figsize=(9.5, 8))
    kinds = [("neither", q[~(q.protective_concordant | q.risk_concordant)], GRAY, 14, .5),
             ("protective", q[q.protective_concordant], PROT_C, 42, .9),
             ("risk", q[q.risk_concordant], AD_C, 42, .9)]
    for _, d, c, s, a in kinds:
        ax.scatter(d["gmlp_effect"], d["ad_effect"], s=s, c=c, alpha=a,
                   edgecolor="white", lw=.4)
    ax.axhline(0, color="k", lw=.9)
    ax.axvline(0, color="k", lw=.9)
    for _, r in q[q.protective_concordant | q.risk_concordant].head(18).iterrows():
        ax.annotate(r["genus"][:26], (r["gmlp_effect"], r["ad_effect"]),
                    fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("长寿效应量 ΔCLR (百岁 − 老年, GMLP)")
    ax.set_ylabel("AD 效应量 Hedges' g (AD − 对照, meta 合并)")
    ax.text(.02, .97, "← AD 耗竭", transform=ax.transAxes, fontsize=9, va="top")
    ax.text(.98, .97, "AD 富集 →", transform=ax.transAxes, fontsize=9, va="top", ha="right")
    ax.text(.02, .03, "左下限: 长寿耗竭 + AD 耗竭", transform=ax.transAxes,
            fontsize=8, color="gray")
    ax.grid(alpha=.2)
    ax.set_title("图 5 · 四象限: 广西长寿效应 × AD 效应\n"
                 "(左上 = 候选保护菌: 长寿富集 & AD 耗竭; 右下 = 候选风险菌)", fontsize=11.5)
    save(fig, "fig5_quadrant.png")


# ---------------------------------------------------------------- fig6
def fig6_heterogeneity():
    p = os.path.join(TAB, "ad_meta_genus.tsv")
    if not os.path.exists(p):
        print("[skip] fig6"); return
    m = pd.read_csv(p, sep="\t")
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    ax[0].hist(m["I2_pct"], bins=30, color="#5dade2", edgecolor="white")
    ax[0].axvline(m["I2_pct"].median(), color=AD_C, ls="--",
                  label=f"中位 {m['I2_pct'].median():.0f}%")
    ax[0].set_xlabel("I² (%)"); ax[0].set_ylabel("属数量")
    ax[0].set_title("A · 跨队列异质性分布", fontsize=11)
    ax[0].legend(fontsize=9)
    sig = m[m["fdr"] < .05]
    vc = sig["n_cohorts_positive"].value_counts().sort_index()
    tot = m["k_cohorts"].value_counts().sort_index()
    w = .38
    idx = np.arange(1, max(len(tot), 1) + 1)
    ax[1].bar(idx - w / 2, [tot.get(i, 0) for i in idx], w, label="全部属", color=GRAY)
    ax[1].bar(idx + w / 2, [vc.get(i, 0) for i in idx], w,
              label="FDR<0.05", color=AD_C)
    ax[1].set_xlabel("在几个队列中 AD 富集 (其余为耗竭)")
    ax[1].set_ylabel("属数量")
    ax[1].set_title("B · 方向一致性与显著性", fontsize=11)
    ax[1].legend(fontsize=9)
    fig.suptitle("图 6 · 跨队列 meta 分析的稳健性", fontsize=12.5)
    save(fig, "fig6_meta_heterogeneity.png")


# ---------------------------------------------------------------- fig7
def fig7_mr():
    p = os.path.join(MRDIR, "mr_all_taxa.tsv")
    if not os.path.exists(p):
        print("[skip] fig7: 需先跑 30_mr.py"); return
    m = pd.read_csv(p, sep="\t")
    cand = m[m["fdr_ivw"] < .05]
    if len(cand) < 3:
        cand = m.nsmallest(20, "ivw_p")
    cand = cand.sort_values("ivw_beta")
    fig, ax = plt.subplots(figsize=(10, max(4.5, .42 * len(cand) + 1.8)))
    y = np.arange(len(cand))
    ax.errorbar(cand["ivw_beta"], y, xerr=1.96 * cand["ivw_se_re"], fmt="o",
                color="#34495e", capsize=3, ms=6, lw=1.6, label="IVW (随机效应)")
    if "egger_beta" in cand:
        ax.scatter(cand["egger_beta"], y + .2, marker="s", s=26, color=AD_C,
                   alpha=.8, label="MR-Egger")
    if "wmedian_beta" in cand:
        ax.scatter(cand["wmedian_beta"], y - .2, marker="^", s=30, color="#1e8449",
                   alpha=.8, label="加权中位数")
    ax.axvline(0, color="k", lw=.9, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{t} (n={n})" for t, n in zip(cand["taxon"], cand["n_snp"])],
                       fontsize=8)
    ax.set_xlabel("因果效应估计 (每 1-SD 菌群丰度 → AD log-odds)")
    ax.legend(fontsize=8.5)
    ax.grid(axis="x", alpha=.25)
    ax.set_title("图 7 · 孟德尔随机化: 菌群属 → AD (MiBioGen → Bellenguez 2022)", fontsize=12)
    save(fig, "fig7_mr_forest.png")


def main():
    print(f"图件输出目录: {FIG}")
    for f in (fig1_signature, fig2_age_trajectory, fig3_ad_volcano, fig4_ad_forest,
              fig5_quadrant, fig6_heterogeneity, fig7_mr):
        try:
            f()
        except Exception as e:
            print(f"[error] {f.__name__}: {type(e).__name__}: {e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())