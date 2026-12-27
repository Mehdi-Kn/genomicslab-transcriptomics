"""Follow-up exercises on fixed synthetic course tables. No network or raw reads."""
import argparse
import csv
import itertools
import math
from collections import Counter
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results/tables"


def read(name):
    with (TABLES / (name + ".tsv")).open(newline="", encoding="utf8") as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    if not records or any(None in r or None in r.values() for r in records):
        raise ValueError(f"Empty or ragged {name} table")
    return records


def grouped(rows, key):
    for label in dict.fromkeys(row[key] for row in rows):
        yield label, [row for row in rows if row[key] == label]


def totals():
    for group, records in grouped(read("linux_qc"), "group"):
        total = sum(int(r["total_reads"]) for r in records)
        kept = [r for r in records if r["qc_status"] == "PASS"]
        retained = sum(int(r["total_reads"]) for r in kept)
        yield group, 100*len(kept)/len(records), 100*retained/total


def spread():
    for group, records in grouped(read("python_qc"), "group"):
        values = [int(r["total_reads"])/1000 for r in records]
        # Here these values are the full descriptive set, then a hypothetical sample.
        ss = sum((v-mean(values))**2 for v in values)
        yield group, math.sqrt(ss/len(values)), stdev(values)


def boundaries():
    # These boundary cases deliberately include values just below each cutoff.
    for reads, q30 in [(999999, 90), (1000000, 89.9), (1000000, 90), (999999, 89.9)]:
        exact = reads >= 1_000_000 and q30 >= 90
        rounded = round(reads/1e6, 2) >= 1 and round(q30) >= 90
        yield f"{reads:,} / {q30:g}", int(exact), int(rounded)


def breadth():
    records = read("coverage")
    for k in range(1, 6):
        yield (f"At least {k}", *(100*sum(int(r[field]) >= k for r in records)/len(records)
                                  for field in ("all_observations", "clear")))


def plus_one():
    for r in read("site_evidence"):
        n, k = int(r["depth"]), int(r["alt_count"])
        if not 0 <= k <= n:
            raise ValueError("Observations must satisfy 0 <= ALT <= depth")
        yield "Site "+r["position"], 100*k/n if n else None, 100*k/(n+1)


def recall():
    records = read("benchmark")
    for kind in ["DEL", "INS", "Both"]:
        subset = [r for r in records if kind=="Both" or r["class"]==kind]
        counts = [(int(r["TP"]), int(r["TP"])+int(r["FN"])) for r in subset]
        if any(n == 0 for _, n in counts):
            raise ValueError("Equal-bin recall requires known events in each bin")
        yield kind, 100*sum(x for x, _ in counts)/sum(n for _, n in counts), 100*mean(x/n for x,n in counts)


def rates():
    for assay, records in grouped(read("rna"), "assay"):
        for group in ("A", "B"):
            rows = [r for r in records if r["sample"].startswith(group)]
            total = sum(int(r["library_total"]) for r in rows)
            pooled = 1e6 * sum(int(r["feature_count"]) for r in rows)/total
            yield f"{assay} {group}", mean(float(r["cpm"]) for r in rows), pooled


def donors():
    rows = read("cells")
    for omitted in [None]+[r["donor"] for r in rows]:
        values = []
        for group in "AB":
            subset = [r for r in rows if r["donor"] != omitted and r["donor"].startswith(group)]
            values.append(mean(float(r["percent"]) for r in subset))
        yield ("Omit "+omitted if omitted else "All four"), *values


def composition():
    for a,b in itertools.combinations(read("community"), 2):
        # Express each difference as a fraction of the combined amount.
        gap = sum(abs(int(a[k])-int(b[k])) for k in "XYZ")
        share = sum(abs(int(a[k])/int(a["total"])-int(b[k])/int(b["total"])) for k in "XYZ")
        yield a["sample"]+" vs "+b["sample"], 100*gap/(int(a["total"])+int(b["total"])), 50*share


def geometry():
    points = read("structure")
    for i,j in [(1,2),(1,4),(4,5),(5,6),(1,6)]:
        def distance(model):
            p, q = [[float(points[index-1][model+axis]) for axis in "xyz"] for index in (i,j)]
            return math.dist(p,q)
        yield f"{i} to {j}", distance("a"), distance("b")


def timing():
    for row in read("schedule"):
        workers, elapsed = int(row["workers"]), int(row["finish"])
        # Tasks take 6, 4 and 3 minutes. A final single-worker join takes 2.
        capacity = workers*elapsed
        busy = 6+4+3+2
        if capacity < busy:
            raise ValueError("Impossible worker capacity")
        yield row["workers"]+" worker"+("s" if workers>1 else ""), busy, capacity-busy


def diversity():
    for locus, rows in grouped(read("population"), "locus"):
        p = [float(r["freq_Y"]) for r in rows]
        if any(not 0 <= value <= 1 for value in p):
            raise ValueError("Frequencies must be in [0,1]")
        h = mean(2*x*(1-x) for x in p)
        total = 2*mean(p)*(1-mean(p))
        yield locus, h, total


def votes():
    observed = Counter(r["pattern"] for r in read("patterns"))
    for omitted in [None, *observed]:
        sample = observed.copy()
        if omitted:
            sample[omitted] -= 1
        n = sample.total()
        if n == sample["constant"]:
            raise ValueError("No informative columns")
        yield ("Drop "+omitted if omitted else "All columns"), 100*sample["AB|CD"]/n, 100*sample["AB|CD"]/(n-sample["constant"])


# Both columns always use the same unit. The row order is the figure order.
LABS = {
    "01": (totals, "libraries_pct", "reads_pct"),
    "02": (spread, "finite_sd_thousands", "sample_sd_thousands"),
    "03": (boundaries, "full_precision_pass", "round_first_pass"),
    "05": (breadth, "all_pct", "clear_pct"),
    "06": (plus_one, "observed_pct", "added_ref_pct"),
    "07": (recall, "event_weighted_pct", "equal_bin_pct"),
    "08": (rates, "mean_cpm", "pooled_cpm"),
    "09": (donors, "donor_mean_A_pct", "donor_mean_B_pct"),
    "10": (composition, "amount_distance_pct", "share_distance_pct"),
    "11": (geometry, "distance_A_angstrom", "distance_B_angstrom"),
    "12": (timing, "busy_worker_minutes", "idle_worker_minutes"),
    "13": (diversity, "within_expected", "pooled_expected"),
    "14": (votes, "all_columns_pct", "informative_pct"),
}


def render(number):
    calculate, left, right = LABS[number]
    rows = list(calculate())
    TABLES.mkdir(exist_ok=True, parents=True)
    path = TABLES / f"practice{number}.tsv"
    with path.open("w", newline="", encoding="utf8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["case",left,right])
        for label,x,y in rows:
            writer.writerow([label,*("NA" if v is None else f"{v:.6f}" for v in (x,y))])
    print(path.relative_to(ROOT))
    print(path.read_text(),end="")


if __name__=="__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("lesson", choices=[*LABS,"all"])
    lesson = cli.parse_args().lesson
    for code in LABS:
        if lesson in (code,"all"):
            render(code)
