"""Build self-contained experiment pages from local analysis results."""

import json
from pathlib import Path
from html import escape

ROOT = Path(__file__).resolve().parents[1]
assets = ROOT / "website/assets"
target = ROOT / "results/experiments"
target.mkdir(exist_ok=True)
names = json.loads((assets / "studies.json").read_text())
style = (assets / "styles.css").read_text()
for key, title in names.items():
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{escape(title)}</title><style>{style}</style>
<main><a href="index.html">All experiments</a><h1>{escape(title)}</h1>
<img src="../figures/public{key}.png" alt="Public results for {escape(title)}">
<p><a href="../tables/public{key}.tsv">Result table</a></p>"""
    if (assets / "reasoning-data.html").exists():
        html += f'<div data-reasoning="{key}"></div>'
        for name in ["reasoning-data", "reasoning"]:
            html += (assets / (name + ".html")).read_text()
    if key == "08":
        html += "<h2>Change the drought thresholds</h2><p>Both directions is a subset of repeated genes. Each bar uses all selected genes as its denominator.</p>"
        for name in ["controls", "drought-counts", "drought"]:
            html += (assets / (name + ".html")).read_text()
    (target / f"{key}.html").write_text(html + "</main></html>")
links = "".join(
    f'<li><a href="{k}.html">{k} · {escape(v)}</a></li>' for k, v in names.items()
)
(target / "index.html").write_text(
    f'<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>GenomicsLab experiments</title><style>{style}</style><main><h1>GenomicsLab experiments</h1><ol>{links}</ol></main></html>'
)
