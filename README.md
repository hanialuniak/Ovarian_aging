# Redox genes and ovarian ageing: a donor-aware analysis of public data

Do pre-specified redox and antioxidant genes change with age in the human ovary, and do published
claims hold up when tested **donor by donor** rather than cell by cell? This repository holds the
notebooks, tests and results of a computational PhD project using only public data.

## Main findings so far

- **GTEx bulk ovary (180 donors):** a pre-specified 30-gene redox module shows no age effect beyond
  random gene sets (empirical p 0.39), is not enriched genome-wide, and predicts age worse than a
  typical random gene set. Apparent single-gene trends largely reflect death and collection factors,
  tissue composition and general (not ovarian) ageing. PRDX2 was the one gene with a consistent decline.
- **Single-cell replication** (Jin atlas GSE202601, GSE267315, primate atlas GSE130664): no
  pre-specified test passed. PRDX2 has zero counts in the Jin files and rises with age in the primate
  data, so the GTEx lead is not supported. GSR is lower with age in Jin granulosa cells and primate
  oocytes, as predicted, but neither result is significant (donor-level p 0.11 each).
- **Methods:** cell-level tests give far smaller p-values than donor-level tests on the same data
  (for example GSR in primate oocytes: 0.000005 vs 0.11), which is the core argument for donor-aware
  analysis.

Full numbers: `results/RESULTS_SUMMARY.md`. Predictions and decision rules, written before each test:
`PREREGISTRATION.md`.

## Repository layout

| Path | Contents |
| --- | --- |
| `notebooks/01_gtex_pilot.ipynb` | GTEx ovary samples by age; module vs random gene sets |
| `notebooks/02_gtex_confirm_explain_expand.ipynb` | Covariates, robustness, composition, other tissues, pathways, elastic-net benchmark |
| `notebooks/03_single_cell_jin_and_GSE267315.ipynb` | Whole-tissue and within-cell-type replication (run with outputs) |
| `notebooks/04_single_cell_PRDX2_donor_level_primate.ipynb` | Jin per-donor files, donor-level tests, primate oocytes (run with outputs) |
| `tests/` | Self-contained tests of all guide code on mock data (`python tests/test_all_pilots.py --quick`) |
| `results/single_cell/` | Result tables from the single-cell runs |
| `docs/` | Step-by-step guides and the thesis outline |

## How to run

The notebooks are written for Google Colab: open one, then choose *Runtime > Run all*. They download
public data themselves (GTEx v8 open access; GEO). Notebooks 03 and 04 use the authors' cell-type
labels, so scanpy is not needed; do not install it in Colab (it upgrades pandas and breaks the session).
Locally: `pip install -r requirements.txt`; notebook 03's R step needs R with the Matrix package.

## Data sources

| Dataset | Accession | Notes |
| --- | --- | --- |
| GTEx v8 | gtexportal.org | Bulk RNA-seq, 180 ovary donors, 10-year age brackets, post-mortem |
| Jin et al. human ovary atlas | GEO GSE202601 | 8 donors (23-29 vs 47-54), single-nucleus, authors' labels |
| Human ovary atlas | GEO GSE267315 | Own donors aged 12, 32, 34, 42; also re-uses the Jin donors |
| Wang et al. 2020, Cell (primate) | GEO GSE130664 | 4 young vs 4 old cynomolgus monkeys; plus granulosa cell-line RNA-seq |
| Postmenopausal atlas (preprint) | GEO GSE329417 | 28 donors aged 50-84; not yet analysed |
| Human ovary atlas | GEO GSE255690 | 9 donors (young, middle, old); not yet analysed |

Raw data are not stored here; the notebooks download them into `data/` (ignored by git).

## Status and caveats

Small donor numbers (4 vs 4 in most single-cell comparisons) limit every single-cell test: the
smallest possible donor-level p is 0.029. Unplanned results are reported as exploratory.
Code was drafted with an AI assistant and tested on mock data; it should be reviewed by a
bioinformatician before results are published.

## Licence

No licence has been chosen yet. Add one (for example MIT for the code) before making the repository public.
