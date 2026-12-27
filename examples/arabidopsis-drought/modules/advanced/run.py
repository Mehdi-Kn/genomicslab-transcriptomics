"""Deterministic exercises on invented summaries. Run with 08 through 14 or all."""
import argparse
import csv
import hashlib
import itertools
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results/tables"


def save(name, columns, rows):
    TABLES.mkdir(parents=True, exist_ok=True)
    with (TABLES / f"{name}.tsv").open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def rna():
    rows = []
    for assay, counts, totals in [
        ("bulk", [20, 60, 80, 180], [10000, 20000, 20000, 30000]),
        ("small", [10, 30, 20, 60], [1000, 2000, 2000, 4000]),
    ]:
        rates = [1_000_000 * x / n for x, n in zip(counts, totals)]
        for i, (x, n, rate) in enumerate(zip(counts, totals, rates)):
            rows.append((assay, ["A1", "A2", "B1", "B2"][i], x, n, rate))
        print(assay, "log2 ratio of mean CPM", math.log2(mean(rates[2:]) / mean(rates[:2])))
    save("rna", "assay sample feature_count library_total cpm", rows)


def cells():
    rows = []
    for group, pairs in [("A", [(10, 8), (90, 18)]), ("B", [(90, 54), (10, 1)])]:
        for i, (n, positive) in enumerate(pairs, 1):
            rows.append((group + str(i), n, positive, 100 * positive / n))
        pooled = sum(p for n, p in pairs) / sum(n for n, p in pairs)
        print(group, "pooled %", round(100 * pooled, 6), "mean donor %", mean(r[3] for r in rows[-2:]))
    save("cells", "donor cells positive percent", rows)


def community():
    rows = []
    for sample, a, b, c in [("S1", 40, 40, 20), ("S2", 40, 120, 40), ("S3", 20, 60, 20)]:
        total = a + b + c
        diversity = -sum(x / total * math.log(x / total) for x in (a, b, c))
        rows.append((sample, a, b, c, total, 100 * a / total, round(diversity, 6)))
    save("community", "sample X Y Z total X_pct shannon_nats", rows)


def structure():
    # Already superposed fictional models. Coordinates are schematic point locations.
    points = [(0, 0, 0), (4, 0, 0), (4, 4, 0), (0, 4, 0), (0, 8, 0), (0, 12, 0)]
    offsets = [0, 1, 1, 0, 3, 6]
    rows = []
    for i, (a, offset) in enumerate(zip(points, offsets), 1):
        b = (*a[:2], offset)
        rows.append((i, "core" if i <= 4 else "end", *a, *b, math.dist(a, b)))
    for n in [4, 6]:
        print(n, "points, fixed-frame RMS displacement", math.sqrt(mean(r[-1]**2 for r in rows[:n])))
    save("structure", "point segment ax ay az bx by bz displacement_A", rows)


def schedule(durations, workers):
    if workers < 1 or any(t <= 0 for t in durations):
        raise ValueError("Require positive durations and worker count")
    free = [0] * workers
    starts = []
    for duration in durations:
        worker = free.index(min(free))
        starts.append(free[worker])
        free[worker] += duration
    return starts, max(free)


def workflow():
    # Rebuild in independent directories. Times below are invented, never measured.
    jobs = [("05", ["coverage"]), ("06", ["site_evidence"]), ("07", ["events", "benchmark"])]
    hashes = []
    for _ in range(2):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            script = root / "modules/genomics/run.py"
            script.parent.mkdir(parents=True)
            shutil.copy2(ROOT / "modules/genomics/run.py", script)
            run = {}
            for number, files in jobs:
                subprocess.run([sys.executable, script, number], cwd=root, check=True,
                               stdout=subprocess.DEVNULL)
                for name in files:
                    path = root / f"results/tables/{name}.tsv"
                    run[name] = hashlib.sha256(path.read_bytes()).hexdigest()
            hashes.append(run)
    if hashes[0] != hashes[1]:
        raise ValueError("Independent builds differ")
    save("audit", "artifact first_sha256 second_sha256",
         [(name, digest, hashes[1][name]) for name, digest in hashes[0].items()])
    durations = [6, 4, 3]
    rows = []
    for workers in [1, 2, 3]:
        starts, ready = schedule(durations, workers)
        rows.append((workers, *starts, ready, ready + 2))
    save("schedule", "workers start05 start06 start07 join_start finish", rows)


def population():
    rows = []
    for locus, a, b in [("L1", (3, 2, 0), (0, 2, 3)),
                        ("L2", (1, 2, 1), (0, 4, 0)), ("L3", (4, 0, 0), (0, 0, 4))]:
        frequencies = []
        for group, (xx, xy, yy) in zip("AB", (a, b)):
            n = xx + xy + yy
            p = (xy + 2 * yy) / (2 * n)
            frequencies.append(p)
            rows.append((locus, group, xx, xy, yy, n, p, xy / n, round(2*p*(1-p), 6)))
        pbar = mean(frequencies)
        ht = 2 * pbar * (1 - pbar)
        hs = mean(2*p*(1-p) for p in frequencies)
        print(locus, "relative diversity difference", round((ht-hs)/ht, 6) if ht else "NA")
    save("population", "locus group XX XY YY called freq_Y observed_H expected_H", rows)


def evolution():
    patterns = ["AB|CD"] * 4 + ["AC|BD"] * 2 + ["AD|BC"] + ["constant"]
    save("patterns", "column pattern", enumerate(patterns, 1))
    labels = list(dict.fromkeys(patterns))
    counts = [patterns.count(label) for label in labels]
    n = len(patterns)
    outcomes = [0, 0, 0, 0]
    # Sum the multiplicities of all ordered bootstrap samples via multinomial counts.
    for a, b, c in itertools.product(range(n+1), repeat=3):
        if a+b+c > n:
            continue
        k = [a, b, c, n-a-b-c]
        ways = math.factorial(n) // math.prod(math.factorial(i) for i in k)
        ways *= math.prod(x**i for x, i in zip(counts, k))
        votes = k[:3]
        winner = votes.index(max(votes)) if votes.count(max(votes)) == 1 else 3
        outcomes[winner] += ways
    save("support", "outcome draws fraction",
         [(label, ways, round(ways/n**n, 8)) for label, ways in zip(labels[:3]+["tie"], outcomes)])


LESSONS = dict(zip([f"{i:02}" for i in range(8, 15)],
                   [rna, cells, community, structure, workflow, population, evolution]))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("module", choices=[*LESSONS, "all"])
    selected = parser.parse_args().module
    for number, lesson in LESSONS.items():
        if selected in ("all", number):
            print("Module", number)
            lesson()
