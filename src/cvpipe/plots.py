"""Matplotlib figures for the HTML report, returned as base64-encoded PNGs.

Colour use: callers and series take fixed categorical slots in order (never cycled);
magnitude uses one hue. Benchmark metrics are drawn as dot plots rather than bars because the
interesting range (0.9-1.0) needs a non-zero axis, which bars must never use.
"""

from __future__ import annotations

import base64
import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
INK = "#0b0b0b"
INK_2 = "#52514e"
GRID = "#e4e3df"
SURFACE = "#fcfcfb"
NEUTRAL = "#a3a29c"

plt.rcParams.update(
    {
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "axes.edgecolor": GRID,
        "axes.labelcolor": INK_2,
        "axes.titlecolor": INK,
        "axes.titlesize": 11,
        "axes.titleweight": "semibold",
        "axes.titlelocation": "left",
        "axes.labelsize": 9,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "xtick.color": INK_2,
        "ytick.color": INK_2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "font.family": "DejaVu Sans",
    }
)


def color_map(keys: list[str]) -> dict[str, str]:
    """Assign categorical colours to keys in a fixed, sorted order."""
    return {k: SERIES[i % len(SERIES)] for i, k in enumerate(sorted(keys))}


def to_base64(fig: plt.Figure) -> str:
    """Serialise a figure to a base64 PNG string and close it."""
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")


def benchmark_dots(headline: pd.DataFrame) -> str:
    """Dot plot of recall / precision / F1 per variant type, one colour per caller."""
    types = sorted(headline["type"].unique())
    callers = sorted(headline["caller"].unique())
    colors = color_map(callers)
    metrics = ["recall", "precision", "f1"]
    lo = max(0.0, min(0.9, float(headline[metrics].min().min()) - 0.02))
    fig, axes = plt.subplots(1, len(types), figsize=(4.2 * len(types), 2.6), sharey=True)
    axes = [axes] if len(types) == 1 else list(axes)
    for ax, vtype in zip(axes, types, strict=True):
        sub = headline[headline["type"] == vtype]
        for j, caller in enumerate(callers):
            row = sub[sub["caller"] == caller]
            if row.empty:
                continue
            ys = [i + (j - (len(callers) - 1) / 2) * 0.18 for i in range(len(metrics))]
            xs = [float(row.iloc[0][m]) for m in metrics]
            ax.scatter(xs, ys, s=46, color=colors[caller], edgecolor=SURFACE, linewidth=1.5,
                       label=caller, zorder=3)  # fmt: skip
        ax.set_yticks(range(len(metrics)), ["Recall", "Precision", "F1"])
        ax.set_xlim(lo, 1.0)
        ax.invert_yaxis()
        ax.set_title(vtype)
        ax.grid(axis="y", visible=False)
    axes[-1].legend(loc="lower left", bbox_to_anchor=(1.0, 0.0))
    fig.tight_layout()
    return to_base64(fig)


def strat_recall_dots(strat: pd.DataFrame, metric: str = "recall") -> str:
    """Per-stratification metric, one row per stratum, panels per type, colour per caller."""
    types = sorted(strat["type"].unique())
    callers = sorted(strat["caller"].unique())
    colors = color_map(callers)
    subsets = list(dict.fromkeys(strat.sort_values("subset")["subset"]))
    fig, axes = plt.subplots(1, len(types), figsize=(4.6 * len(types), 0.36 * len(subsets) + 1.2),
                             sharey=True)  # fmt: skip
    axes = [axes] if len(types) == 1 else list(axes)
    for ax, vtype in zip(axes, types, strict=True):
        sub = strat[strat["type"] == vtype]
        for j, caller in enumerate(callers):
            c = sub[sub["caller"] == caller].set_index("subset")
            ys, xs = [], []
            for i, s in enumerate(subsets):
                if s in c.index and pd.notna(c.loc[s, metric]):
                    ys.append(i + (j - (len(callers) - 1) / 2) * 0.22)
                    xs.append(float(c.loc[s, metric]))
            ax.scatter(xs, ys, s=34, color=colors[caller], edgecolor=SURFACE, linewidth=1.2,
                       label=caller, zorder=3)  # fmt: skip
        ax.set_yticks(range(len(subsets)), subsets)
        ax.invert_yaxis()
        ax.set_title(f"{vtype} {metric}")
        ax.grid(axis="y", visible=False)
    axes[-1].legend(loc="lower left", bbox_to_anchor=(1.0, 0.0))
    fig.tight_layout()
    return to_base64(fig)


def coverage_curve(dist: pd.DataFrame, max_depth: int = 40) -> str:
    """Cumulative coverage: fraction of bases covered at >= depth."""
    d = dist[dist["depth"] <= max_depth]
    fig, ax = plt.subplots(figsize=(5.2, 2.8))
    ax.plot(d["depth"], d["fraction"], color=SERIES[0], linewidth=2)
    ax.set_xlabel("Depth (x)")
    ax.set_ylabel("Fraction of bases ≥ depth")
    ax.set_ylim(0, 1.02)
    ax.set_title("Cumulative coverage")
    return to_base64(fig)


def insert_size_curve(isz: pd.DataFrame, max_size: int = 1000) -> str:
    """Insert-size histogram as a line."""
    d = isz[isz["insert_size"] <= max_size]
    fig, ax = plt.subplots(figsize=(5.2, 2.8))
    ax.plot(d["insert_size"], d["pairs"], color=SERIES[0], linewidth=2)
    ax.set_xlabel("Insert size (bp)")
    ax.set_ylabel("Read pairs")
    ax.set_ylim(bottom=0)
    ax.set_title("Insert size distribution")
    return to_base64(fig)


def type_counts_bars(counts: pd.DataFrame) -> str:
    """Horizontal grouped bars: PASS variant counts by type for each caller."""
    callers = sorted(counts["caller"].unique())
    colors = color_map(callers)
    vtypes = list(counts.groupby("vtype")["n"].sum().sort_values(ascending=False).index)
    h = 0.8 / len(callers)
    fig, ax = plt.subplots(figsize=(6, 0.5 * len(vtypes) + 1.0))
    for j, caller in enumerate(callers):
        c = counts[counts["caller"] == caller].set_index("vtype")["n"]
        ys = [i + (j - (len(callers) - 1) / 2) * h for i in range(len(vtypes))]
        xs = [int(c.get(v, 0)) for v in vtypes]
        ax.barh(ys, xs, height=h - 0.04, color=colors[caller], label=caller)
    ax.set_yticks(range(len(vtypes)), vtypes)
    ax.invert_yaxis()
    ax.set_xlabel("PASS variants")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower right")
    ax.set_title("Variant types called")
    return to_base64(fig)


def indel_size_bars(lengths: pd.Series, limit: int = 20) -> str:
    """Bars of indel length change (negative = deletion), clipped to +/- ``limit``."""
    clipped = lengths.clip(-limit, limit)
    counts = clipped.value_counts().sort_index()
    fig, ax = plt.subplots(figsize=(6, 2.8))
    ax.bar(counts.index, counts.values, width=0.8, color=SERIES[0])
    ax.set_xlabel(f"Length change (bp, clipped at ±{limit})")
    ax.set_ylabel("Indels")
    ax.grid(axis="x", visible=False)
    ax.set_title("Indel size distribution (primary caller)")
    return to_base64(fig)


def enrichment_dots(by_stratum: pd.DataFrame) -> str:
    """Fraction of FP and FN falling in each stratum vs that stratum's share of the region."""
    strata = list(dict.fromkeys(by_stratum["stratum"]))
    fig, ax = plt.subplots(figsize=(6.4, 0.42 * len(strata) + 1.2))
    base = by_stratum.drop_duplicates("stratum").set_index("stratum")["baseline_fraction"]
    ax.scatter([base[s] for s in strata], range(len(strata)), marker="|", s=220, color=NEUTRAL,
               linewidth=2.5, label="share of confident region", zorder=2)  # fmt: skip
    for color, decision in ((SERIES[0], "FN"), (SERIES[1], "FP")):
        sub = by_stratum[by_stratum["decision"] == decision].set_index("stratum")
        xs = [sub.loc[s, "fraction"] if s in sub.index else float("nan") for s in strata]
        ax.scatter(xs, range(len(strata)), s=44, color=color, edgecolor=SURFACE, linewidth=1.3,
                   label=f"share of {decision}", zorder=3)  # fmt: skip
    ax.set_yticks(range(len(strata)), strata)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("Fraction")
    ax.grid(axis="y", visible=False)
    ax.legend(loc="lower left", bbox_to_anchor=(1.0, 0.0))
    ax.set_title("Where errors fall vs. where the genome is")
    return to_base64(fig)
