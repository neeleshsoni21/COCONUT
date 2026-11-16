# COCONUT — manuscript support release (1.0.0)

**This repository separates reproduction of the original COCONUT manuscript results from more conservative, leakage-aware validation.** They are different scientific protocols and **their statistics must not be interchanged**.

This release uses the original COCONUT v2 archive supplied by the authors, plus a modernized standard-Python/scikit-learn interface. The original algorithm's 114-feature **saved matrix** reproduces the reported Random Forest cross-validation values. The deployable refitted model uses **related but not numerically identical** feature calculations. It is not a claim of exact legacy parity, especially for graph-based alignment.

## Setup — no COCONUT installation required

```bash
conda create -n ccnut python=3.11 -y
conda activate ccnut
conda install -c conda-forge numpy scipy scikit-learn joblib pytest -y
cd COCONUT
python run.py --help
```

The launcher imports from `src/coconut` automatically. Do **not** set `PYTHONPATH`, and do not install the wheel. Only the scientific Python dependencies are required.

## A. Reproduce the historical manuscript classifier table

```bash
python run.py reproduce-manuscript --out results/manuscript_reproduction
cat results/manuscript_reproduction/legacy_cv_report.json
```

This reproduces the 2-, 5-, and 10-fold random-forest outcomes from the **archived globally precomputed** 114-feature matrix (1149 examples; 252 parallel, 897 antiparallel). The reported mean fold MCC values are approximately 0.8721, 0.8901, and 0.8850. **This is historic numerical reproduction, not evidence of independent or leakage-free prediction.** Do not cite it as an external test.

Read [MANUSCRIPT_REPRODUCIBILITY.md](MANUSCRIPT_REPRODUCIBILITY.md) and the reference code under `reference/legacy_v2/source/`.

## B. Leakage-aware validation and retraining (recommended going forward)

```bash
python run.py train \
  --data data/ccplus_legacy \
  --out results/manuscript_safe_model \
  --groups sequence \
  --identity 0.70 --coverage 0.80 \
  --folds 5 --trees 100 --seed 1 --jobs 2
```

The program loads **untrimmed, label-neutral** CC+ records, forms sequence-overlap groups, and within each cross-validation fold fits residue-pair frequency tables, atomic-density KDEs, and a 100-tree entropy-based Random Forest **using that fold's training structures only**. A final deployment model is separately refitted on all 1149 dimers. CV predictions come from the fold-specific models, **not** the full-data fitted model.

A release test of the above workflow obtained **88.25%** sequence-cluster-grouped five-fold out-of-fold accuracy, **0.6711** MCC, and **0.9215** ROC-AUC; values can vary slightly with the scientific Python environment. The locally generated `cv_report.json` is the authoritative output for each run. Those are **not** a replacement for the original manuscript figures; the feature implementation, preprocessing, and evaluation protocol differ. See [SCIENTIFIC_VALIDATION.md](SCIENTIFIC_VALIDATION.md).

The grouping criterion is a heuristic 70% ungapped identity and 80% shorter-strand coverage. It limits close-sequence overlap, **not all homology**. Labeled structural heptad/register assignments remain supplied; this is not fully blind orientation-plus-register inference.

## C. Predict, scan and build

```bash
python run.py predict \
  --model results/manuscript_safe_model \
  --seq1 LLELLALLETFI --hep1 defgabcdefga \
  --seq2 LLELLALLETFI --hep2 defgabcdefga

python run.py scan \
  --model results/manuscript_safe_model \
  --pcoil1 examples/2zta_pcoils.out \
  --pcoil2 examples/2zta_pcoils.out \
  --window 18 --top 50 \
  --out results/2zta_scan.tsv

python run.py build \
  --sequence LQKDLNDKTEENNRL \
  --strands 3 \
  --parameters examples/standard_cc_trimer.par \
  --out results/trimer.pdb
```

`predict` requires known register and heptad strings. `scan` ranks both orientation hypotheses but uses a **new heuristic** for any optional chaining (`--chain`); it does **not** reproduce the original full graph traceback. `build` creates **idealized C-alpha-only parallel** helices, not an all-atom structure prediction. Predictions are orientation classifier scores, **not binding free energies**.

## Data formats and reusing your current work

- `data/ccplus_legacy/`: original eight CC+ dimer lists. Default loading in the release is label-neutral.
- `python run.py prepare --input data/ccplus_legacy --out data/ccplus_neutral.tsv`: prepare a reusable, label-neutral TSV.
- The previous-release files named `train_dimers.tsv` and `external_validation.tsv` were produced by a legacy-trimmed preprocessor and are intentionally not bundled here; **they are not the recommended source for new leakage-aware manuscript claims**. Keep them for comparison and previous analyses.
- Output artifacts: `coconut_model.joblib`, `cv_report.json`, `cv_out_of_fold.tsv`, `training_index.tsv`, `model_metadata.json`. They are generated in `results/` and are not committed to Git. Only load trusted `.joblib` files.
- For structure-overlap checks: `python run.py audit-similarity --help`.
- Optional `ablate` / `benchmark-bias` subcommands remain available as **research diagnostics** and are not used for manuscript reproduction or deployment.

## Tests

```bash
python -m pytest -q
```

## Licensing and provenance

The original software and archive include the GNU Lesser General Public License version 3 or later; see `COPYING.LESSER` and `COPYING`. The GitHub source tree keeps the historical v2 source, original 114-feature matrix, and SHA-256 provenance manifest under `reference/legacy_v2/`. Additional legacy saved estimators and score tables are available in the complete manuscript-release archive rather than committed as generated files. The new files preserve authorship attribution and are supplied for academic research; software readiness does not imply that every manuscript structural example has been independently reconstructed or checked.

## GitHub release / repository layout

The repository intentionally ignores generated `results/` and binary models. Keep the bundled `data/ccplus_legacy/` and `reference/legacy_v2/CC_dataset_dimers_RF_scores.txt` because the documented retraining and historical reproduction commands require them. See [GITHUB_RELEASE_GUIDE.md](GITHUB_RELEASE_GUIDE.md) for updating the existing repository while keeping the legacy tag and Git history.
