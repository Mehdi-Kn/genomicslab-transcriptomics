"""Sensitivity analysis restricted to Xu et al. Supplementary Table 3."""

import csv
import json
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "results/tables/drought_sensitivity.tsv"
FIELDS = "p_below min_abs_log2fc comparisons genes one_day repeated both_signs".split()


def parse(records):
    seen = set()
    for r in records:
        key = r["target_id"], int(r["day"])
        p, effect = float(r["adjusted_p"]), float(r["log2fc"])
        if key in seen or not key[0] or key[1] not in (6, 9, 12, 15):
            raise ValueError(f"Invalid or duplicate target-day pair {key}")
        if not 0 <= p <= 1 or not math.isfinite(effect):
            raise ValueError(f"Invalid statistic for {key}")
        seen.add(key)
        yield key[0], p, effect


def summarize(values, cutoff, minimum):
    hits = defaultdict(list)
    for target, p, effect in values:
        if p < cutoff and abs(effect) >= minimum:
            hits[target].append(effect)
    single = sum(len(v) == 1 for v in hits.values())
    both = sum(min(v) < 0 < max(v) for v in hits.values())
    return dict(
        zip(
            FIELDS,
            [
                cutoff,
                minimum,
                sum(map(len, hits.values())),
                len(hits),
                single,
                len(hits) - single,
                both,
            ],
            strict=True,
        )
    )


def grid():
    with (ROOT / "modules/public/data/t3.tsv").open() as stream:
        values = list(parse(csv.DictReader(stream, delimiter="\t")))
    return [
        summarize(values, p, effect)
        for p in (0.001, 0.005, 0.01, 0.025, 0.05)
        for effect in (1, 1.5, 2, 3)
    ]


def embed(rows):
    return (
        '<script type="application/json" id="drought-counts">'
        + json.dumps(rows)
        + "</script>\n"
    )


if __name__ == "__main__":
    rows = grid()
    with TABLE.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    (ROOT / "website/assets/drought-counts.html").write_text(embed(rows))
