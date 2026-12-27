"""Re-extract public observations in memory. Never overwrite course inputs."""

import argparse
import hashlib
import io
import json
import re
import subprocess
import urllib.request
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def r_data(key):
    return subprocess.check_output(
        ["Rscript", "--vanilla", str(BASE / "datasets.R"), key]
    )


def text(element):
    return " ".join("".join(element.itertext()).split())


def article(raw, key, doi):
    xml = ET.fromstring(raw)
    if xml.findtext('.//article-id[@pub-id-type="doi"]') != doi:
        raise ValueError("Unexpected article " + key)
    body = [text(p) for p in xml.findall("./body//p")]
    if key == "11096106":
        paragraph = next(p for p in body if "19,721" in p)
        counts = re.findall(r"\b\d{1,2},\d{3}\b", paragraph)
        yield ["class", "families"]
        for label, n in zip(
            ["total", "core", "softcore", "dispensable", "private"],
            counts[:5],
            strict=True,
        ):
            yield [label, n.replace(",", "")]
        return
    index = 1 if key in {"10326076", "9082682"} else 0
    table = xml.findall(".//table-wrap")[index]
    rows = [[text(c).replace(",", "") for c in row] for row in table.findall(".//tr")]
    if key == "10326076":
        lookup = {r[0]: r[1:] for r in rows}
        yield [
            "library",
            "cells",
            "reads_per_cell",
            "million_reads",
            "genes_median",
            "in_cells_pct",
        ]
        for name, cells, depth, total, genes, fraction in zip(
            rows[0][1:],
            lookup["Estimated nb of cells"],
            lookup["Mean nb of reads per cell"],
            lookup["Total nb of reads"],
            lookup["Median nb of genes per cell"],
            lookup["Fraction reads in cells"],
            strict=True,
        ):
            yield [
                name,
                cells,
                depth,
                total.removesuffix(" M"),
                genes,
                fraction.rstrip("%"),
            ]
    elif key == "9439720":
        yield ["class", "count"]
        for row in rows[2:]:
            yield row[:2]
    elif key == "9082682":
        yield ["group", "otus", "shannon", "sd"]
        for row in rows[1:]:
            yield [row[0], row[2], *row[3].split(" ± ")]
    elif key == "10890093":
        yield ["source", "sequences"]
        for row in rows[1:]:
            yield row[:2]
        total = re.search(r"total of ([\d,]+) valid sequences", " ".join(body))
        yield ["narrative", total[1].replace(",", "")]
    elif key == "4847172":
        yield ["group", "n", "observed", "expected"]
        for row in rows[1:]:
            yield [*row[:2], *(c.split()[0] for c in row[4:6])]
    else:
        raise ValueError(key)


def drought(raw):
    """Keep only four columns from the published list, with stable local target IDs."""
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        strings = [
            "".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet2.xml")).find("{*}sheetData")
    if [strings[int(c[0].text)] for c in sheet[0][:4]] != [
        "Target",
        "Contrast",
        "adj.pval",
        "log2FC",
    ]:
        raise ValueError("Unexpected workbook headers")
    yield ["target_id", "day", "adjusted_p", "log2fc"]
    ids = {}
    for row in sheet[1:]:
        if [c.get("r")[0] for c in row[:4]] != list("ABCD"):
            raise ValueError("Missing worksheet column")
        target, contrast, p, fc = [c.findtext("{*}v") for c in row[:4]]
        day = re.fullmatch(r"Col(6|9|12|15)D-Col0D", strings[int(contrast)])[1]
        yield [ids.setdefault(strings[int(target)], len(ids) + 1), day, p, fc]


def snapshot(key, source, raw):
    if key == "t3.xlsx":
        rows = drought(raw)
    elif key.isnumeric():
        rows = article(raw, key, source["doi"])
    else:
        record = json.loads(raw)
        info = record["rcsb_entry_info"]
        rows = [
            ["entry", "year", "angstrom", "atoms"],
            [
                record["rcsb_id"],
                record["rcsb_accession_info"]["initial_release_date"][:4],
                info["resolution_combined"][0],
                info["deposited_atom_count"],
            ],
        ]
    return "".join("\t".join(map(str, row)) + "\n" for row in rows).encode()


def verify(remote=False, cache=None):
    sources = json.loads((BASE / "sources.json").read_text())
    for key, source in sources.items():
        local = (
            r_data(key)
            if source["type"] == "R"
            else (DATA / source["file"]).read_bytes()
        )
        if digest(local) != source["sha256"]:
            raise ValueError(f"{key}: changed local input")
        if source["type"] != "R" and (remote or cache):
            if cache:
                raw = (cache / key).read_bytes()
            else:
                with urllib.request.urlopen(source["url"], timeout=90) as response:
                    raw = response.read()
            if snapshot(key, source, raw) != local:
                raise ValueError(f"{key}: extracted values differ")
            if digest(raw) != source["original_sha256"]:
                print(key, "upstream bytes changed, selected values identical")
        print(key, "verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--remote", action="store_true", help="compare with fresh downloads"
    )
    mode.add_argument(
        "--cache", type=Path, help="directory of downloads named by manifest key"
    )
    verify(**vars(parser.parse_args()))
