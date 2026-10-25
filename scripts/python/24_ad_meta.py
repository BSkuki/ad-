"""
24_ad_meta.py — Phase 2b: 跨队列随机效应 meta 分析 (AD vs CTRL)。

因为所有队列走的是**同一条 DADA2 + SILVA 138.1 流程**, 属标签天然一致,
可以直接按属名合并效应量, 无需跨分类体系对名。

效应量: Hedges' g (病例 - 对照), 随机效应模型 (DerSimonian-Laird 矩估计 + REML 迭代),
        输出 pooled g、95% CI、p、BH-FDR、I²、tau²、队列数、方向一致性。

另附: 每个属在几个队列中同向 (用于稳健性排序)。

**敏感性分析 (自动跑, 见 --cohorts / LOO)**
PRJEB86129 是全部队列里**唯一**的 V4 扩增子队列 (102 例, 占 meta 的 36%)。若结论由
高变区化学差异驱动而非疾病驱动, 它会同时污染 pooled 效应与方向。故每次运行都自动做
**留一敏感性 (leave-one-out)**: 逐个剔掉一个队列重算 meta, 统计"主分析里 FDR<0.05 的属
在 LOO 后是否仍同向、是否仍显著"。这样无需手工比对, V4 队列的影响直接写在输出表里。

也可用 `--cohorts` 手动指定子集 (如只跑中国队列), 输出加 `--tag` 后缀以免覆盖主结果。
注意: 单队列子集必须配 `--min-cohorts 1`, 否则 k<2 被全部丢弃、结果表为空。

输出: results/tables/ad_meta_genus.tsv        (+ _<tag>.tsv)
      results/tables/ad_meta_summary.tsv      (+ _<tag>.tsv)
      results/tables/ad_meta_loo.tsv          留一敏感性明细
      results/tables/ad_meta_loo_summary.tsv  留一敏感性汇总

用法: python -I scripts/python/24_ad_meta.py
      python -I scripts/python/24_ad_meta.py --cohorts PRJEB86129 --min-cohorts 1 --tag v4only
      python -I scripts/python/24_ad_meta.py --no-loo
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = r"D:\AD_brain_gut_project"
TAB = os.path.join(ROOT, "results", "tables")
ALPHA = 0.05
MIN_COHORTS = 2


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    if n == 0:
        return p
    order = np.argsort(p)
    r = p[order] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(r, 0, 1)
    return out


def dl_random_effects(y, se):
    """DerSimonian-Laird 随机效应合并; 返回 pooled, se, tau2, I2, Q, p_Q。"""
    y = np.asarray(y, float)
    se = np.asarray(se, float)
    ok = np.isfinite(y) & np.isfinite(se) & (se > 0)
    y, se = y[ok], se[ok]
    k = y.size
    if k < 2:
        return (np.nan,) * 6
    w = 1.0 / se ** 2
    y_fixed = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - y_fixed) ** 2))
    df = k - 1
    p_Q = float(stats.chi2.sf(Q, df)) if df > 0 else np.nan
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0
    wr = 1.0 / (se ** 2 + tau2)
    pooled = float(np.sum(wr * y) / np.sum(wr))
    se_pooled = float(np.sqrt(1.0 / np.sum(wr)))
    return pooled, se_pooled, tau2, I2, Q, p_Q


def load_cohorts(only=None):
    """读入各队列的 23_ad_differential.py 输出; only 为 accession 白名单。"""
    files = sorted(glob.glob(os.path.join(TAB, "ad_PRJ*_genus_stats.tsv")))
    if not files:
        print("[error] 没有找到 ad_<ACC>_genus_stats.tsv, 请先跑 23_ad_differential.py")
        return {}
    per_cohort = {}
    for f in files:
        acc = os.path.basename(f).replace("ad_", "").replace("_genus_stats.tsv", "")
        if only is not None and acc not in only:
            continue
        d = pd.read_csv(f, sep="\t", index_col=0)
        d = d[d["contrast"] == "AD_vs_CTRL"]
        if d.empty:
            print(f"[warn] {acc}: 无 AD_vs_CTRL 行, 跳过")
            continue
        per_cohort[acc] = d
        print(f"{acc}: {len(d)} 属, n_case={d['n_case'].iloc[0]}, n_ctrl={d['n_ctrl'].iloc[0]}")
    if only is not None:
        missing = sorted(set(only) - set(per_cohort))
        if missing:
            print(f"[warn] 指定的队列无可用结果: {missing}")
    return per_cohort


def run_meta(per_cohort, min_cohorts=MIN_COHORTS):
    """跨队列随机效应 meta。返回 (detail_df, sig_df)。"""
    genera = sorted(set().union(*[set(d.index) for d in per_cohort.values()]))
    rows = []
    for g in genera:
        ys, ses, cohorts = [], [], []
        for acc, d in per_cohort.items():
            if g in d.index:
                yv, sv = d.loc[g, "hedges_g"], d.loc[g, "se_g"]
                if np.isfinite(yv) and np.isfinite(sv) and sv > 0:
                    ys.append(float(yv)); ses.append(float(sv)); cohorts.append(acc)
        if len(ys) < min_cohorts:
            continue
        pooled, se_p, tau2, I2, Q, p_Q = dl_random_effects(ys, ses)
        if not np.isfinite(pooled):
            continue
        z = pooled / se_p
        p = 2 * stats.norm.sf(abs(z))
        n_pos = int(np.sum(np.array(ys) > 0))
        rows.append({
            "genus": g,
            "k_cohorts": len(ys),
            "cohorts": ",".join(cohorts),
            "pooled_g": pooled,
            "se_pooled": se_p,
            "ci_lo": pooled - 1.96 * se_p,
            "ci_hi": pooled + 1.96 * se_p,
            "z": z, "p": p,
            "tau2": tau2, "I2_pct": I2, "Q": Q, "p_Q": p_Q,
            "n_cohorts_positive": n_pos,
            "n_cohorts_negative": len(ys) - n_pos,
            "consistent": abs(n_pos - (len(ys) - n_pos)) == len(ys),   # 全部同向
            "per_cohort_g": ";".join(f"{a}={v:.3f}" for a, v in zip(cohorts, ys)),
        })

    df = pd.DataFrame(rows)
    if df.empty:
        return df, df
    df["fdr"] = bh(df["p"].values)
    df["direction"] = np.where(df["pooled_g"] > 0, "AD_enriched", "AD_depleted")
    df = df.sort_values("pooled_g", ascending=False)
    return df, df[df["fdr"] < ALPHA]


def leave_one_out(per_cohort, full_df, full_sig, min_cohorts=MIN_COHORTS):
    """
    逐个剔除一个队列重算 meta, 看主结论是否被单个队列 (尤其是唯一的 V4 队列) 撑着。

    判据 (对主分析里 FDR<0.05 的每个属):
      still_sig  —— LOO 后仍 FDR<0.05
      same_dir   —— LOO 后 pooled_g 符号不变
    一个健康的结果应当是: 剔掉任何一个队列, 绝大多数显著属仍同向。
    """
    if len(per_cohort) < 3:
        print("\n[loo] 队列数 <3, 留一敏感性无意义 (剔一个就只剩单队列), 跳过")
        return None, None

    full = full_df.set_index("genus")
    sig_genes = list(full_sig["genus"])
    rows = []
    for drop in sorted(per_cohort):
        sub = {a: d for a, d in per_cohort.items() if a != drop}
        sub_df, _ = run_meta(sub, min_cohorts=min_cohorts)
        if sub_df.empty:
            continue
        sub_i = sub_df.set_index("genus")
        common = [g for g in sig_genes if g in sub_i.index]
        if not common:
            continue
        f_g = full.loc[common, "pooled_g"].values
        s_g = sub_i.loc[common, "pooled_g"].values
        same_dir = int(np.sum(np.sign(f_g) == np.sign(s_g)))
        still_sig = int((sub_i.loc[common, "fdr"] < ALPHA).sum())
        rows.append({
            "dropped_cohort": drop,
            "n_cohorts_left": len(sub),
            "n_sig_in_full": len(common),
            "n_same_direction": same_dir,
            "pct_same_direction": 100.0 * same_dir / len(common),
            "n_still_fdr_sig": still_sig,
            "pct_still_fdr_sig": 100.0 * still_sig / len(common),
            "max_abs_delta_pooled_g": float(np.max(np.abs(f_g - s_g))),
            "median_abs_delta_pooled_g": float(np.median(np.abs(f_g - s_g))),
        })
        # 逐属明细 (只看主分析显著的属), 供图件与个案核查
        detail = pd.DataFrame({
            "dropped_cohort": drop,
            "genus": common,
            "full_pooled_g": f_g,
            "loo_pooled_g": s_g,
            "delta": s_g - f_g,
            "full_fdr": full.loc[common, "fdr"].values,
            "loo_fdr": sub_i.loc[common, "fdr"].values,
            "same_direction": np.sign(f_g) == np.sign(s_g),
        })
        rows[-1]["_detail"] = detail

    if not rows:
        return None, None
    detail_all = pd.concat([r.pop("_detail") for r in rows], ignore_index=True)
    summ = pd.DataFrame(rows)

    print("\n=== 留一敏感性 (LOO): 逐个剔除队列后主结论的存续情况 ===")
    print(summ[["dropped_cohort", "n_sig_in_full", "pct_same_direction",
                "pct_still_fdr_sig", "max_abs_delta_pooled_g"]].to_string(index=False))
    worst = summ.loc[summ["pct_same_direction"].idxmin()]
    print(f"  最脆弱的剔除对象: {worst['dropped_cohort']} "
          f"(同向率 {worst['pct_same_direction']:.1f}%)")
    if "PRJEB86129" in set(summ["dropped_cohort"]):
        r = summ[summ["dropped_cohort"] == "PRJEB86129"].iloc[0]
        print(f"  **剔除唯一 V4 队列 PRJEB86129 后: 同向率 {r['pct_same_direction']:.1f}%, "
              f"仍显著 {r['pct_still_fdr_sig']:.1f}%**")
        if r["pct_same_direction"] < 80:
            print("  -> 警告: 剔除 V4 队列后方向一致性明显下降, 结论可能被扩增子化学差异驱动")
        else:
            print("  -> 方向一致性良好, 说明结论不是 V4 队列独有")
    return detail_all, summ


def main():
    ap = argparse.ArgumentParser(description="跨队列随机效应 meta 分析 (AD vs CTRL)")
    ap.add_argument("--cohorts", default=None,
                    help="只纳入这些 accession, 逗号分隔 (如 PRJEB86129,PRJNA1471705)")
    ap.add_argument("--min-cohorts", type=int, default=MIN_COHORTS,
                    help=f"一个属至少要在几个队列里出现才纳入 (默认 {MIN_COHORTS}; "
                         f"单队列子集请设 1)")
    ap.add_argument("--tag", default=None,
                    help="输出文件名后缀, 避免覆盖主结果 (如 v4only)")
    ap.add_argument("--no-loo", action="store_true", help="跳过留一敏感性分析")
    a = ap.parse_args()

    only = None
    if a.cohorts:
        only = {c.strip() for c in a.cohorts.split(",") if c.strip()}
        print(f"限定队列: {sorted(only)}")

    per_cohort = load_cohorts(only)
    if not per_cohort:
        print("[error] 无可用队列")
        return 1
    if only is not None and len(per_cohort) < 2 and a.min_cohorts < 2:
        print(f"[note] 只有 {len(per_cohort)} 个队列: 这是**单队列**结果, "
              f"不是 meta 合并, pooled_g 即该队列的 Hedges' g, 解释时不可称 'meta 分析'")

    print(f"\n跨队列属并集: "
          f"{len(sorted(set().union(*[set(d.index) for d in per_cohort.values()])))}")

    df, sig = run_meta(per_cohort, min_cohorts=a.min_cohorts)
    if df.empty:
        print(f"[error] meta 分析无结果 (min_cohorts={a.min_cohorts} 偏高?)")
        return 1

    sfx = f"_{a.tag}" if a.tag else ""
    out = os.path.join(TAB, f"ad_meta_genus{sfx}.tsv")
    df.to_csv(out, sep="\t", index=False, float_format="%.6g")

    consistent_sig = sig[sig["consistent"]]
    print(f"\n纳入 meta 的属: {len(df)}")
    print(f"FDR<0.05: {len(sig)}  (其中全队列同向: {len(consistent_sig)})")
    print(f"  AD 富集: {int((sig.direction=='AD_enriched').sum())}")
    print(f"  AD 耗竭: {int((sig.direction=='AD_depleted').sum())}")
    print(f"中位 I²: {df['I2_pct'].median():.1f}%")

    print("\n=== AD 富集 top 15 (跨队列一致) ===")
    cols = ["pooled_g", "fdr", "k_cohorts", "I2_pct", "n_cohorts_positive"]
    print(sig[sig.direction == "AD_enriched"].head(15)[cols].to_string())
    print("\n=== AD 耗竭 top 15 (跨队列一致) ===")
    print(sig[sig.direction == "AD_depleted"].tail(15)[cols].to_string())

    summary = pd.DataFrame([
        {"metric": "n_cohorts", "value": len(per_cohort)},
        {"metric": "cohorts", "value": ",".join(sorted(per_cohort))},
        {"metric": "subset_tag", "value": a.tag or "full"},
        {"metric": "min_cohorts", "value": a.min_cohorts},
        {"metric": "n_genera_meta", "value": len(df)},
        {"metric": "n_fdr_sig", "value": len(sig)},
        {"metric": "n_fdr_sig_consistent", "value": len(consistent_sig)},
        {"metric": "n_AD_enriched", "value": int((sig.direction == 'AD_enriched').sum())},
        {"metric": "n_AD_depleted", "value": int((sig.direction == 'AD_depleted').sum())},
        {"metric": "median_I2", "value": float(df['I2_pct'].median())},
    ])
    summary.to_csv(os.path.join(TAB, f"ad_meta_summary{sfx}.tsv"), sep="\t", index=False)
    print(f"\n-> {out}")

    # ---- 留一敏感性: 只在全队列 (未限定子集) 且队列数够时跑 ----
    if not a.no_loo and only is None:
        det, summ = leave_one_out(per_cohort, df, sig, min_cohorts=a.min_cohorts)
        if det is not None:
            p1 = os.path.join(TAB, "ad_meta_loo.tsv")
            p2 = os.path.join(TAB, "ad_meta_loo_summary.tsv")
            det.to_csv(p1, sep="\t", index=False, float_format="%.6g")
            summ.to_csv(p2, sep="\t", index=False, float_format="%.6g")
            print(f"-> {p1}\n-> {p2}")
    elif only is not None:
        print("\n[loo] 已限定队列子集, 跳过留一敏感性 (用完整队列跑一次即可)")
    return 0


if __name__ == "__main__":
    sys.exit(main())