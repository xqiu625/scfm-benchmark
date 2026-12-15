# scfm-benchmark

[![CI](https://github.com/xqiu625/scfm-benchmark/actions/workflows/ci.yml/badge.svg)](https://github.com/xqiu625/scfm-benchmark/actions/workflows/ci.yml)
[![Package Demo](https://github.com/xqiu625/scfm-benchmark/actions/workflows/package-demo.yml/badge.svg)](https://github.com/xqiu625/scfm-benchmark/actions/workflows/package-demo.yml)
[![Python >=3.10](https://img.shields.io/badge/python-%3E%3D3.10-2B6CB0.svg)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/License-MIT-15803D.svg)](LICENSE)

**Donor-aware, leakage-controlled evaluation of frozen single-cell foundation model (scFM) representations.**

`scfm-benchmark` turns single-cell embeddings into an auditable apples-to-apples comparison: it aligns representations by `cell_id`, keeps donors and dependency groups intact across folds, fits scaling/PCA/probes strictly inside each training fold, and reports held-out predictions at the donor level alongside full provenance hashes.

> **Scope:** This repository combines a portable, reproducible Python evaluation package (`src/scfm_benchmark/`) with archived research workflows and interactive reports from a single-cell foundation-model study. Historical rankings below reflect an archived pre-QC-rebuild study and are **not** claimed as current clinical or universal model rankings; see [docs/current-status.md](docs/current-status.md).

---

## Evaluation workflow

![Workflow: validate cell identities, split by dependency group, fit within training folds, and evaluate held-out donors](docs/assets/readme/workflow.svg)

Every representation is evaluated on the exact same cells and repeated stratified group folds. Scaling, optional PCA, and logistic probes are fitted on training cells only; held-out cell probabilities are aggregated per donor. The [portable implementation](src/scfm_benchmark/benchmark.py) exports predictions, fold assignments, donor-level metrics, input/output hashes, and environment metadata behind each HTML report.

### Engineering guarantees

- **Strict cell-identity alignment:** aligns every representation by `cell_id` and rejects missing, extra, or duplicated cells, non-finite values, and inconsistent donor labels.
- **Zero-leakage dependency splitting:** repeated stratified group folds over donor rows (`cv_group` binds multi-donor dependency blocks) shared identically across all compared models.
- **In-fold preprocessing & baselines:** fits scaling, optional PCA (`--pca`), logistic probes, and a training-prior baseline strictly inside each training fold.
- **Donor-level metrics & provenance:** computes donor-level pooled out-of-fold AUROC, average precision, and Brier score per repeat, exporting CSV predictions, an HTML report, input/output hashes, and package versions.

---

## Quickstart (30 seconds, CPU-only)

Requires Python 3.10+. No GPU, pretrained weights, external downloads, or patient records are needed after install:

```bash
git clone https://github.com/xqiu625/scfm-benchmark.git
cd scfm-benchmark
python -m pip install .
scfm-bench demo --out demo-output
```

Open `demo-output/results/report.html` in a browser. Each run writes to a fresh output directory and never overwrites existing results.

![Synthetic demo: donor-level evaluation](examples/benchmark/preview.svg)

*The bundled demo and preview above use synthetic feature matrices (`toy_signal`, `toy_noise`, `toy_expression_pca`) to demonstrate evaluation mechanics; their scores do not represent named foundation models or biological utility. See [examples/benchmark/README.md](examples/benchmark/README.md).*

---

## Evaluate your own embeddings (CLI & Python API)

Provide one `metadata.csv` (explicit binary `label`, globally unique `cell_id`, `donor_id`, and `cv_group`) and one or more embedding CSVs containing `cell_id` + numeric feature columns (row order may differ):

```csv
cell_id,donor_id,cv_group,label
sample-A:cell-1,donor-A,dependency-1,0
sample-A:cell-2,donor-A,dependency-1,0
sample-B:cell-1,donor-B,dependency-2,1
```

*If donors are independent, `cv_group` may equal `donor_id`; shared captures or other dependencies require an explicit grouping. Each donor must map to a single label and group, with enough groups in both classes for the requested folds.*

**CLI (with in-fold PCA expression baseline):**

```bash
scfm-bench benchmark \
  --metadata metadata.csv \
  --embedding model_a=model_a.csv \
  --embedding model_b=model_b.csv \
  --embedding expression=features.csv \
  --pca expression=20 \
  --out benchmark-output --folds 5 --seeds 42 43 44
```

*`--pca` expects a preprocessed numeric feature matrix; the portable package intentionally separates evaluation from raw count QC, normalization, or embedding extraction.*

**Python API:**

```python
from scfm_benchmark.benchmark import benchmark_from_csv

run = benchmark_from_csv(
    "metadata.csv",
    {"model_a": "model_a.csv"},
    "new-results",
    n_splits=5,
    seeds=(42, 43, 44),
)
assert run["status"] == "complete"
```

---

## Archived research case study: COVID-19 mortality (platelets vs. monocytes)

**[Open interactive HTML results report](https://htmlpreview.github.io/?https://github.com/xqiu625/scfm-benchmark/blob/main/reports/COVID_Platelet_vs_Monocyte_scFM_Results.html)** · [Source HTML](reports/COVID_Platelet_vs_Monocyte_scFM_Results.html) · [Platelet case notebook](examples/platelet/platelet_case_demo.ipynb)

Archived pre-QC-rebuild patient-level mortality benchmark in **240 COVID-19 patients** (platelets; 25 deaths) and **148 patients** (monocytes), evaluating frozen scFMs (**STATE, UCE, TranscriptFormer, Geneformer, scPRINT-2, STACK, scGPT**) against a **PCA-200** expression baseline:

| Question tested (archived study) | Recorded finding |
|---|---|
| Do platelets carry a patient-level mortality signal? | Yes: donor-level AUC **0.66–0.79** (top archived models: Geneformer **0.786**, STATE **0.778**). |
| Platelets vs. monocytes | Platelets outperformed monocytes for **5 of 6** evaluated methods (monocyte AUCs **0.65–0.70**). |
| Do frozen scFMs beat a simple PCA-200 baseline? | Best observed gain over PCA-200 (**+0.064**) was **not statistically significant** after selection adjustment (*P* = 0.18). |
| Clinical decision utility | **Not clinically actionable:** all five scFMs showed negative net benefit at a 20% risk threshold. |

![Five archived platelet scFM projections: STATE, UCE, TranscriptFormer, Geneformer and scPRINT-2, colored by cohort and recorded severity](examples/platelet/multimodel_umap.png)

*Gallery displays **43,798 shared cell IDs** across five archived scFM UMAP projections (each retaining its native coordinates and axis scales; STACK and scGPT appear in the historical tables without matching archived UMAP files). These snapshots predate the QC rebuild and include recorded severity labels (`fatal`, `recovered`); see [examples/platelet/README.md](examples/platelet/README.md) and [docs/current-status.md](docs/current-status.md).*

---

## Interpretation limits

- Training weights cells equally while reported metrics weight donors equally; donor aggregation cannot fix leakage introduced upstream (e.g., joint HVG selection, pooled preprocessing, or data overlap in pretraining/fine-tuning).
- Across-repeat SD reflects split variability, **not a confidence interval**.
- The training-prior baseline estimates class prevalence from training cells. This portable binary probe does not reproduce every historical manuscript analysis, provide external-cohort validation, or constitute a clinical decision tool.

## Repository layout

Development version: `1.2.0.dev0` (install directly from this checkout; see [docs/package-demo.md](docs/package-demo.md) and [DEVELOPMENT.md](DEVELOPMENT.md)).

| Path | Purpose |
|---|---|
| `src/scfm_benchmark/benchmark.py` | Portable donor-aware evaluation API, metrics, provenance & HTML report |
| `src/scfm_benchmark/demo.py` | Synthetic fixture and self-contained end-to-end CLI demo |
| `tests/test_portable_benchmark.py` | Automated cell-identity, leakage, output schema, and CLI tests |
| `examples/benchmark/` | Synthetic quickstart preview and sample report outputs |
| `examples/platelet/` | Archived platelet case notebook, UMAP gallery, and artifact guide |
| `scripts/`, `reports/`, `archive/` | Preserved research workflows, historical reports, and HPCC wrappers |
| `scripts/34_scfm_discovery_framework/` | Follow-up scPRINT-2 / discovery workflows (separate from portable demo) |

*Legacy `embed`, `evaluate`, `diagnose`, and `report` wrappers are checkout/HPCC-specific (including SLURM submission in `embed`) rather than portable package interfaces. The historical pre-demo README is preserved at [docs/history/README_pre_demo_20261113.md](docs/history/README_pre_demo_20261113.md).*

## License

MIT — see [LICENSE](LICENSE).
