"""Regenerate tables and figures without consulting the stored results."""

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def build(root, commands):
    for item in ("scripts", "modules", "datasets", "website"):
        if (ROOT / item).exists():
            shutil.copytree(
                ROOT / item, root / item, ignore=shutil.ignore_patterns("__pycache__")
            )
    for folder in ("results/tables", "results/figures", "website/assets"):
        (root / folder).mkdir(parents=True, exist_ok=True)
    for command in commands:
        args = [sys.executable if x == "python" else x for x in command]
        print("+", *command, flush=True)
        subprocess.run(args, cwd=root, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace results only after validation"
    )
    args = parser.parse_args()
    spec = json.loads((ROOT / "study.json").read_text())
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        build(work, spec["commands"])
        expected = spec["tables"]
        actual = {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (work / "results/tables").glob("*.tsv")
        }
        if expected != actual:
            failed = [
                k
                for k in set(expected) | set(actual)
                if expected.get(k) != actual.get(k)
            ]
            raise SystemExit(f"Unexpected table contents or names: {failed}")
        from matplotlib.image import imread

        figures = sorted((work / "results/figures").glob("*.png"))
        if [p.name for p in figures] != spec["figures"]:
            raise SystemExit("Unexpected figure set")
        for path in figures:
            pixels = imread(path)
            if min(pixels.shape[:2]) < 200 or pixels[:, :, :3].std() < 0.015:
                raise SystemExit(f"Empty or undersized figure: {path.name}")
        if args.write:
            shutil.copytree(work / "results", ROOT / "results", dirs_exist_ok=True)
        for name, digest in expected.items():
            if (
                hashlib.sha256(
                    (ROOT / "results/tables" / name).read_bytes()
                ).hexdigest()
                != digest
            ):
                raise SystemExit(f"Stored table differs: {name}")
        print(
            f"Verified {len(actual)} exact tables and rendered {len(figures)} nonempty figures."
        )


if __name__ == "__main__":
    main()
