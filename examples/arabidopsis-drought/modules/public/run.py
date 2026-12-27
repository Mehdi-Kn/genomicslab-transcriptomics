"""Rebuild public study 08 from verified inputs."""

import csv
import subprocess
from statistics import mean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from extract import BASE, DATA, r_data, verify

RESULTS = BASE.parents[1] / "results"
TABLES = RESULTS / "tables"
FIGURES = RESULTS / "figures"


def read(raw):
    return list(csv.DictReader(raw.decode().splitlines(), delimiter="\t"))


def data(key):
    return read((DATA / f"{key}.tsv").read_bytes())


def report(number, fields, rows, metric, axis, *, labels=None, log=False):
    with (TABLES / f"public{number:02}.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)
    values = [float(r[metric]) for r in rows]
    labels = labels or [str(r[0]) for r in rows]
    fig, ax = plt.subplots(
        figsize=(8, max(2.7, 0.35 * len(rows) + 1.35)), layout="constrained"
    )
    if log:
        ax.set_xscale("log")
        ax.scatter(values, labels, color="#146965", s=65)
        ax.set_xlim(min(values) / 2, max(values) * 6)
    else:
        ax.barh(
            labels, values, color=["#146965" if v >= 0 else "#af4726" for v in values]
        )
        ax.axvline(0, color="#253b52", lw=0.8)
        ax.margins(x=0.22)
    for i, value in enumerate(values):
        ax.annotate(
            f"{value:,.9g}",
            (value, i),
            xytext=(5 if value >= 0 else -5, 0),
            textcoords="offset points",
            va="center",
            ha="left" if value >= 0 else "right",
        )
    ax.invert_yaxis()
    ax.set_xlabel(axis, labelpad=9)
    ax.grid(axis="x", alpha=0.2)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    fig.savefig(FIGURES / f"public{number:02}.png", dpi=180)
    plt.close(fig)


def drought(records):
    pairs = {(r["target_id"], int(r["day"])) for r in records}
    if len(pairs) != len(records):
        raise ValueError("Duplicate target and day")
    rows = []
    for cutoff in (0.01, 0.05):
        selected = [
            (r["target_id"], int(r["day"]))
            for r in records
            if float(r["adjusted_p"]) < cutoff and abs(float(r["log2fc"])) >= 1
        ]
        for day in (6, 9, 12, 15, None):
            ids = [g for g, d in selected if day is None or day == d]
            rows.append([cutoff, day or "any", len(ids), len(set(ids))])
    return rows



def main():
    verify()
    TABLES.mkdir(exist_ok=True, parents=True)
    FIGURES.mkdir(exist_ok=True, parents=True)
    rows = drought(data("t3"))
    report(
        8,
        "adjusted_p_below day records distinct_targets",
        rows,
        3,
        "Distinct targets passing both filters",
        labels=[
            (
                f"adj. P < {p}   ·   {d} day"
                if d == "any"
                else f"adj. P < {p}   ·   day {d}"
            )
            for p, d, *_ in rows
        ],
    )


if __name__ == "__main__":
    main()
