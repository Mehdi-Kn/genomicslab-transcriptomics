# 08 · Bulk and small RNA transcriptomics

## Colorectal cancer · Paired differential expression

Across 18 patients, 850 genes had higher RNA abundance and 1,817 had lower abundance in primary tumors than in matched normal colon at Benjamini–Hochberg FDR < 0.05 and absolute log₂ fold change ≥ 1. The full edgeR analysis starts with 36 public count libraries.

[Study walkthrough and reproduction instructions](medical/README.md) · [Data](medical/data/) · [Results](medical/results/tables/) · [All 2,667 DEGs](medical/results/tables/DEGs.tsv) · [Top ten](medical/results/tables/top10.tsv)

![Which genes changed?](medical/results/figures/volcano.png)

![What do the ten leading genes show?](medical/results/figures/top10_heatmap.png)

---

## Additional teaching material

[Interactive experiment](https://mehdi-kn.github.io/genomicslab/website/public/08-transcriptomics.html#reasoning) · [Full tutorial](https://mehdi-kn.github.io/genomicslab/website/modules/08-transcriptomics.html) · [Course](https://mehdi-kn.github.io/genomicslab/)

## Which threshold recovers the drought result?

Xu and colleagues compared Arabidopsis plants after 6, 9, 12 and 15 days without watering to day 0. Each row is a gene–day comparison. A positive log2 fold change of one means double the estimated expression. A value of −1 means half.

## Reproduce the calculation

Start with all 31,089 listed comparisons in Supplementary Table 3. Keep absolute log2 fold change ≥ 1. Test adjusted P below 0.01 and 0.05 separately. For each cutoff count distinct target IDs across days. Local integer IDs preserve repeated targets without copying annotations.

![The 0.01 cutoff in the methods and Figure 1C gives 28,454 rows and 12,523 genes, matching the reported gene count. The Results text’s 0.05 gives 13,250 genes, 727 more.](results/figures/public08.png)

**Reproduction** · The 0.01 cutoff in the methods and Figure 1C gives 28,454 rows and 12,523 genes, matching the reported gene count. The Results text’s 0.05 gives 13,250 genes, 727 more.

## Interpret the evidence

**Why is the any-day bar shorter than the sum of four days?**

A gene can respond on multiple days. The union counts it once even if its direction changes. More genes pass late in this time course, but duration and plant age also vary together. The supplement is preselected. We cannot estimate the full tested universe, recompute adjusted P values or infer drought tolerance from this list.

[Public results](results/tables/public08.tsv) · [Calculation](modules/public/run.py) · [Data provenance](modules/public/sources.json)

## Recreate the threshold experiment

Open `results/experiments/08.html` after downloading this project. At adjusted P below 0.01 the twofold threshold yields 12,523 genes. Requiring a fourfold change retains 6,991. The 20 settings are recorded in [the sensitivity table](results/tables/drought_sensitivity.tsv). These calculations operate on already selected comparisons. They cannot recover all tested targets or re-estimate adjusted P values.

![Synthetic total and relative RNA abundance](results/figures/concept08.png)

## Synthetic exercise

Did the RNA signal change, or did we simply count more reads?

![Each bar represents one fictional library. Bulk counts per million double on average from A to B. Small RNA rates repeat across groups. The two panels use different scales.](results/figures/lesson08.png)

Each bar represents one fictional library. Bulk counts per million double on average from A to B. Small RNA rates repeat across groups. The two panels use different scales.

These teaching observations are simulated. The public study uses processed public observations or summaries. No raw sequencing files are needed.

[All tables](results/tables) · [All figures](results/figures) · [Practice](https://mehdi-kn.github.io/genomicslab/website/practice/08-transcriptomics.html)

## Reproduce the results

Use Python 3.12 on Linux or macOS. From the repository root run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/reproduce.py
```

The script rebuilds in a temporary folder without copying any results. It checks each generated table against [the reference hashes](study.json) and checks figure dimensions and pixel variation. To save the regenerated outputs use `python scripts/reproduce.py --write`. Font rendering may differ by platform. The [GitHub workflow](.github/workflows/reproduce.yml) repeats this on Ubuntu.

The calculations use local inputs after installation. [Source snapshot](https://github.com/Mehdi-Kn/genomicslab/tree/de5f8d10df63724e44eca9c96df3f6c636b3d0f1) · [Code license](LICENSE) · [Content license](CONTENT-LICENSE.md). Third-party data retain their own terms.

## Public source

[Xu et al. (2023) · Supplementary Table 3 GSE202931 TAIR10 Araport11](https://pmc.ncbi.nlm.nih.gov/articles/PMC10387551/) · DOI 10.3389/fpls.2023.1220928 · [Input TSV](modules/public/data/t3.tsv) · CC BY

Use `python modules/public/extract.py` to verify local fingerprints. Add `--remote` for an optional online comparison with the selected fields in the source downloads.

## Related repositories

[GenomicsLab](https://github.com/Mehdi-Kn/genomicslab) · [Learning path](https://github.com/Mehdi-Kn/genomicslab-learning-path) · [Public experiments](https://github.com/Mehdi-Kn/genomicslab-public-experiments) · [Evidence](https://github.com/Mehdi-Kn/genomicslab-evidence)
