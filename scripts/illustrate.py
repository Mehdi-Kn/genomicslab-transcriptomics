"""Render one two-panel teaching figure per lesson from regenerated TSVs."""
import csv
import math
from pathlib import Path
from statistics import mean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1] / "results"
INK, TEAL, RED, GOLD = "#18344a", "#08756f", "#b34224", "#ba8217"
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False, "axes.edgecolor": "#95a6af"})


def read(name):
    with (ROOT / f"tables/{name}.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def col(key):
    return [float(r[key]) if r[key] != "NA" else float("nan") for r in rows]


def panel(n, title):
    global fig, a, b
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.25), layout="constrained")
    fig.suptitle(f"{n:02}    /    {title}     ·     Synthetic example", fontsize=15, weight="bold")
    for ax in (a, b):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dce6eb")
        ax.tick_params(length=0, pad=6)


def bars(ax, labels, values, ylabel, heading, colors=TEAL, fmt=".2f"):
    ax.set_title(("A   " if ax is a else "B   ") + heading, loc="left", weight="bold", pad=12)
    ax.set_ylabel(ylabel)
    rects = ax.bar(range(len(labels)), values, color=colors, width=.64)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_xlim(-0.55, len(labels)-0.45)
    ax.margins(y=.22)
    ax.bar_label(rects, labels=[format(v, fmt) for v in values], padding=4, fontsize=9)


def finish(n):
    (ROOT / "figures").mkdir(exist_ok=True)
    fig.savefig(ROOT / f"figures/lesson{n:02}.png", dpi=170, facecolor="white")
    plt.close(fig)


rows = read("rna")
panel(8, "Depth and relative RNA abundance")
for ax, assay in [(a,"bulk"), (b,"small")]:
    vals = [float(r["cpm"])/1000 for r in rows if r["assay"] == assay]
    bars(ax, ["A1","A2","B1","B2"], vals, "Thousands of counts per million",
         assay.title()+" RNA", [INK,INK,TEAL,TEAL], ".0f")
finish(8)

def concept(title, height=3.5):
    canvas, ax = plt.subplots(figsize=(10, height), layout="constrained")
    ax.axis("off")
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4)
    ax.set_title(title + "   ·   Synthetic example", loc="left", weight="bold", fontsize=14)
    return canvas, ax


def export(canvas, n):
    canvas.savefig(ROOT / f"figures/concept{n:02}.png", dpi=155, facecolor="white")
    plt.close(canvas)


canvas, ax = concept("08    /    The denominator behind each fold change")
for x, title in zip([1.1, 3.7, 6.4, 8.9], ["Comparison", "Feature ratio", "Total ratio", "Share ratio"]):
    ax.text(x, 3.3, title, ha="center", weight="bold")
rows = read("rna")
for y, i in [(2.25, 0), (1.05, 4)]:
    first, second = rows[i], rows[i+2]
    ax.text(1.1, y, first["assay"].title()+"  B1 / A1", ha="center", va="center")
    for x, key in zip([3.7, 6.4, 8.9], ["feature_count", "library_total", "cpm"]):
        v, u = float(second[key]), float(first[key])
        ax.text(x, y, f"{v:,.0f} / {u:,.0f} = {v/u:g}×", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=.65", fc="#e0f0ed" if key=="cpm" else "#e9eff4", ec="none"))
    ax.text(5.05,y,"÷",ha="center",va="center",fontsize=19)
    ax.text(7.71,y,"=",ha="center",va="center",fontsize=18)
export(canvas, 8)
