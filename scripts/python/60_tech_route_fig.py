# -*- coding: utf-8 -*-
"""生成申报书用的"技术路线"流程图（四阶段）。

为什么要自己画而不是用模板样例里的图：样例那两张是癫痫项目的示意图，
原样留下就是文不对题；而申报书里"技术路线"一栏按惯例要有图。

图里的每一段文字都对应项目里**已经存在**的步骤或结果表，不写没有的东西。

用法: python -I 60_tech_route_fig.py [out_png=results/figures/fig0_technical_route.png]
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

# 与 40_figures.py 保持一致的中文字体选择逻辑
for cand in ("Microsoft YaHei", "SimHei", "Noto Sans CJK SC"):
    try:
        font_manager.findfont(cand, fallback_to_default=False)
        plt.rcParams["font.sans-serif"] = [cand]
        break
    except Exception:
        continue
plt.rcParams["axes.unicode_minus"] = False

STAGES = [
    dict(
        no="①",
        title="数据获取与核验",
        color="#DCE9F7",
        edge="#2F6FB5",
        body=(
            "长寿端：GMLP 广西长寿队列（1575 人 / 297 位百岁老人）\n"
            "        属水平 736 属、种水平 1576 种 + 年龄/性别/BMI/血压等元数据\n"
            "疾病端：ENA/SRA 全库检索 → 3 个 AD 16S 队列原始 fastq（215 例）\n"
            "前提核验：Europe PMC 全库检索确认「公共库无广西 AD 菌群队列」"
        ),
    ),
    dict(
        no="②",
        title="统一重处理（可比性）",
        color="#E4F1E4",
        edge="#3E8E41",
        body=(
            "DADA2 去噪（固定 set.seed(42)，实测单/多线程确定性）\n"
            "SILVA 138.1 分类注释（压缩参考库 + 6 线程 + 内存看门狗）\n"
            "质控：reads 追踪、高变区判别（V4 检出 0.98 / V3–V4 检出 0.65–0.98）\n"
            "输出：3 队列 ASV 表与属/种丰度表（属注释率 100%）"
        ),
    ),
    dict(
        no="③",
        title="统计合并与两端交集",
        color="#FDF0DC",
        edge="#C88A2E",
        body=(
            "队列内：CLR 变换 → Hedges' g 效应量\n"
            "跨队列：随机效应 meta（I² 异质性、Benjamini–Hochberg FDR）\n"
            "长寿端：百岁 vs 老年 / 百岁 vs 青年 → 四类签名（148 属）\n"
            "交集：86 属两端匹配 → 候选保护菌 12 + 候选风险菌 12"
        ),
    ),
    dict(
        no="④",
        title="因果验证与扩展",
        color="#F3E4F5",
        edge="#8E44AD",
        body=(
            "两样本孟德尔随机化：MiBioGen（211 taxon）→ Bellenguez 2022 AD GWAS\n"
            "        IVW 主分析 + MR-Egger / 加权中位数 / 加权众数；F 统计量标注强度\n"
            "种水平扩展：跨库种名对齐（156 × 152 → 69 对齐，真双名 17）\n"
            "地域存在性核查：广西 WGS（PRJDB41743）、海南百岁 WGS（PRJNA904419）"
        ),
    ),
]


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        "results", "figures", "fig0_technical_route.png")

    fig, ax = plt.subplots(figsize=(9.2, 6.4))
    ax.set_xlim(0, 10)
    # 纵向范围按内容算, 不写死 0~10 —— 写死会在底部留一大片空白
    box_h = 1.72
    gap = 0.28
    top = 9.15
    x0, x1 = 0.55, 9.45
    y_bottom = top - (len(STAGES) - 1) * (box_h + gap) - box_h
    ax.set_ylim(y_bottom - 0.22, 10)
    ax.axis("off")

    ax.text(5, 9.72, "技术路线：广西长寿—阿尔茨海默病菌群双端交集与因果验证",
            ha="center", va="center", fontsize=13, fontweight="bold")

    for i, s in enumerate(STAGES):
        y_hi = top - i * (box_h + gap)
        y_lo = y_hi - box_h
        # 圆角框
        box = FancyBboxPatch(
            (x0, y_lo), x1 - x0, box_h,
            boxstyle="round,pad=0.02,rounding_size=0.12",
            linewidth=1.4, edgecolor=s["edge"], facecolor=s["color"], zorder=2,
        )
        ax.add_patch(box)
        # 阶段标签条
        ax.text(x0 + 0.22, y_hi - 0.26, f"{s['no']} {s['title']}",
                ha="left", va="center", fontsize=11, fontweight="bold",
                color=s["edge"], zorder=3)
        # 正文用 va="top" 顶到标题下方, 行数变了也不会错位
        ax.text(x0 + 0.32, y_hi - 0.62, s["body"],
                ha="left", va="top", fontsize=8.4, color="#1a1a1a",
                linespacing=1.55, zorder=3)

        if i < len(STAGES) - 1:
            ax.add_patch(FancyArrowPatch(
                (5, y_lo - 0.03), (5, y_lo - gap + 0.03),
                arrowstyle="-|>", mutation_scale=16,
                linewidth=1.6, color="#666666", zorder=4,
            ))

    fig.tight_layout()
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    print(f"wrote {out}")
    png_noext = os.path.splitext(out)[0]
    fig.savefig(png_noext + ".pdf", bbox_inches="tight", facecolor="white")
    print(f"wrote {png_noext}.pdf")


if __name__ == "__main__":
    main()