#!/usr/bin/env python3
"""Vector figures generated exclusively from the verified result files."""
import csv
import json
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

R = Path(sys.argv[1])          # results directory
FIG = Path(sys.argv[2])
FIG.mkdir(parents=True, exist_ok=True)
which = sys.argv[3].split(",") if len(sys.argv) > 3 else ["bounds", "census", "pareto"]

BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
SEQ = LinearSegmentedColormap.from_list("seq", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])

from matplotlib import font_manager  # noqa: E402
for _f in Path("/usr/share/fonts/truetype/liberation").glob("LiberationSerif-*.ttf"):
    font_manager.fontManager.addfont(str(_f))   # metric-compatible with Times; TrueType embeds cleanly
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 7.5, "axes.labelsize": 7.5, "axes.titlesize": 7.5, "legend.fontsize": 6.8,
    "xtick.labelsize": 6.8, "ytick.labelsize": 6.8, "axes.edgecolor": INK2, "axes.linewidth": 0.6,
    "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "text.color": INK,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "pdf.fonttype": 42, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})


def style(ax, grid_axis="y"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)


if "bounds" in which:
    rows = json.load(open(R / "field_table.json"))
    fig, ax = plt.subplots(figsize=(7.16, 2.05))
    xs = list(range(len(rows)))
    cols = [BLUE if r["wt"] == "5" else ORANGE for r in rows]
    ax.bar(xs, [int(r["smin"]) for r in rows], width=0.62, color=cols, zorder=2)
    for x, r in zip(xs, rows):
        ax.text(x, int(r["smin"]) + 0.25, r["smin"], ha="center", va="bottom", fontsize=6, color=INK2)
        if int(r["L"]) < int(r["smin"]):
            ax.plot([x - 0.36, x + 0.36], [int(r["L"])] * 2, color=INK, linewidth=1.2, zorder=3)
    ax.set_xticks(xs)
    ax.set_xticklabels([r["poly"].replace("0x", "") for r in rows], rotation=90)
    ax.set_xlim(-0.6, len(rows) - 0.4)
    ax.set_ylim(0, 16.5)
    ax.set_yticks([0, 4, 8, 12, 16])
    ax.set_ylabel(r"Coefficient-cost sum $\Sigma_f$")
    ax.set_xlabel("Irreducible polynomial $f$ (hexadecimal)")
    style(ax)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ax.legend(handles=[Patch(color=BLUE, label=r"pentanomial $f$: exact minimum $=L^\star_f=c_{2,f}$"),
                       Patch(color=ORANGE, label=r"heptanomial $f$: exact minimum $=L^\star_f=c_{2,f}$"),
                       Line2D([], [], color=INK, linewidth=1.2, label=r"original bound $L_f$ where $L_f<\Sigma_{\min}$")],
              loc="upper left", ncol=3, frameon=False, bbox_to_anchor=(0, 1.13))
    fig.savefig(FIG / "fig_bounds.pdf")
    plt.close(fig)

if "census" in which:
    data = list(csv.DictReader(open(R / "slp" / "paar" / "census_slp.csv")))
    cnt = Counter((int(d["direct_xor"]), int(d["paar_det"])) for d in data)
    xs = sorted({k[0] for k in cnt})
    ys = sorted({k[1] for k in cnt})
    fig, ax = plt.subplots(figsize=(3.45, 2.6))
    import math
    mx = max(cnt.values())
    for (x, y), c in cnt.items():
        ax.scatter([x], [y], s=4 + 46 * math.sqrt(c / mx), color=SEQ(0.25 + 0.75 * math.log1p(c) / math.log1p(mx)),
                   edgecolor="white", linewidth=0.4, zorder=3)
    ax.axvline(152, color=MUTED, linestyle=(0, (3, 2)), linewidth=0.7, zorder=1)
    ax.axhline(108, color=MUTED, linestyle=(0, (3, 2)), linewidth=0.7, zorder=1)
    ax.text(152.5, 99.2, "AES $X_d$ = 152", fontsize=6, color=INK2, va="bottom", rotation=90)
    ax.text(126.6, 108.5, "AES greedy = 108", fontsize=6, color=INK2)
    marks = {"YM-C4": ((148, 101), (139.5, 100.2)), "LS16, YM-C4d": ((128, 116), (129.5, 121.5)),
             "YM-C4s": ((156, 102), (157.2, 98.6))}
    for name, ((x, y), (tx, ty)) in marks.items():
        ax.annotate(name, (x, y), xytext=(tx, ty), fontsize=6, color=INK,
                    arrowprops=dict(arrowstyle="-", color=INK2, linewidth=0.5, shrinkA=0, shrinkB=2))
    ax.set_xlabel(r"Direct XOR count $X_d$")
    ax.set_ylabel("Deterministic greedy SLP XOR count")
    ax.set_xticks(xs)
    ax.set_xlim(126, 162)
    style(ax, "both")
    for c_ in (1, 10, mx):
        ax.scatter([], [], s=4 + 46 * math.sqrt(c_ / mx), color=SEQ(0.25 + 0.75 * math.log1p(c_) / math.log1p(mx)),
                   label=f"{c_} matri{'x' if c_ == 1 else 'ces'}")
    ax.set_ylim(97, 136)
    ax.legend(loc="upper left", frameon=False, handletextpad=0.2, borderpad=0.2, labelspacing=0.35,
              title="points per cell", title_fontsize=6.2, bbox_to_anchor=(0.0, 1.0))
    fig.savefig(FIG / "fig_census.pdf")
    plt.close(fig)

if "pareto" in which:
    pts = json.load(open(R / "slp" / "pareto_points.json"))
    names = ["AES", "YM-C4", "YM-C4d", "LS16", "YM-C4s", "HAD-I"]
    fig, axes = plt.subplots(2, 3, figsize=(7.16, 3.0), sharex=False, sharey=True)
    spec = {"Paar (greedy)": (BLUE, "o"), "Boyar--Peralta": (ORANGE, "s"), "Xiang et al. tool": (AQUA, "^"),
            "published SLP": (MUTED, "D")}
    for ax, n in zip(axes.flat, names):
        P = pts[n]
        for alg, (c, m) in spec.items():
            q = sorted(set(map(tuple, P.get(alg, []))))
            if not q:
                continue
            ax.scatter([a for a, _ in q], [b for _, b in q], s=16, color=c if alg != "published SLP" else "white",
                       edgecolor=c, linewidth=0.9 if alg == "published SLP" else 0.4, marker=m, zorder=3, label=alg)
        ax.set_title(n, loc="left", fontsize=7, color=INK)
        style(ax, "both")
        ax.set_yticks(range(2, 14, 2))
    for ax in axes[1]:
        ax.set_xlabel("Two-input XOR gates")
    for ax in axes[:, 0]:
        ax.set_ylabel("Logic depth")
    h, l = [], []
    for ax in axes.flat:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh); l.append(ll)
    fig.legend(h, l, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.04))
    fig.tight_layout(h_pad=0.6, w_pad=0.8)
    fig.savefig(FIG / "fig_pareto.pdf")
    plt.close(fig)

