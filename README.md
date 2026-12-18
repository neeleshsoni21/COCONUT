# COCONUT

COCONUT predicts parallel or antiparallel orientation for coiled-coil dimers with annotated heptad registers, scans pairs of sequences for candidate alignments, and builds idealized parallel Cα structures. The bundled CC+ dataset contains 1,149 labeled dimers and is ready for training.

## [Documentation](https://neeleshsoni21.github.io/COCONUT/)

[Read the COCONUT documentation](https://neeleshsoni21.github.io/COCONUT/)

[Related publication:]([https://neeleshsoni21.github.io/COCONUT/](https://www.biorxiv.org/content/10.1101/2024.03.25.586698v2.full.pdf+html)


## Setup

Run these commands from the project directory. If you already have the `ccnut` environment, activate it and run the launcher.

```bash
conda env create -f environment.yml
conda activate ccnut
python run.py --help
```

Install Matplotlib in the active environment to generate figures.

```bash
conda install -c conda-forge matplotlib
```

## Run the bundled demo

```bash
bash examples/run_demo.sh
```

The demo trains a model in `results/demo/`, predicts an example, scans 2ZTA, and generates dimer and trimer Cα PDB files. It writes holdout metrics to `results/holdout/test_metrics.json` and individual feature importance to `results/importance.tsv`. With Matplotlib installed, it exports PDF, PNG, and SVG figures to `results/figures/`. Pass an output directory, for example `bash examples/run_demo.sh results/demo-check`, to keep runs separate.

### Reproduce the validation runs

Run the demo, software tests, and the three grouped cross-validation runs from the repository root.

```bash
conda activate ccnut
bash examples/run_demo.sh
python -m pytest -q

for folds in 2 5 10; do
  python run.py train --data data/ccplus_legacy \
    --out "results/validation/cv-$folds" --folds "$folds" --jobs 2
done
```

The table gives pooled metrics from all out-of-fold predictions on 1,149 dimers in 637 groups. The verified environment used Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, and scikit-learn 1.9.1. Each run used 100 trees and seed 1.

| Folds | Accuracy | Balanced accuracy | MCC | ROC-AUC |
| --- | ---: | ---: | ---: | ---: |
| 2 | 0.879025 | 0.845477 | 0.663580 | 0.918823 |
| 5 | 0.885117 | 0.843672 | 0.672536 | 0.926043 |
| 10 | 0.880766 | 0.848019 | 0.668462 | 0.923555 |

Each `cv_report.json` also reports the confusion matrix and metrics for each fold. The manuscript's mean fold metrics weight each fold equally. These estimates use structure-derived heptad assignments. See [cross-validation plots](#cross-validation-plots) to plot the saved predictions.

## Train or retrain a model

```bash
python run.py train --data data/ccplus_legacy --out results/demo --jobs 2
```

The defaults are five sequence-grouped folds, 100 trees, and seed 1. Grouping links records from the same PDB or with ungapped strand matches at 70% identity, 80% shorter-strand coverage, and at least 11 aligned residues. Each fold fits its own residue frequencies, density estimators, and classifier. Training then refits a model on the full input dataset.

The 122 inputs include core residue-pair frequencies, orientation scores, ADS packing contrasts, adjacent packing differences, and valid hex-pair counts.

| File in `results/demo/` | Contents |
| --- | --- |
| `coconut_model.joblib` | Model used by `predict`, `scan`, and `evaluate` |
| `cv_report.json`, `cv_out_of_fold.tsv` | Cross-validation metrics and per-dimer scores |
| `training_index.tsv`, `model_metadata.json` | Training IDs, settings, and software versions |

To train on an updated dataset, pass a directory containing the eight CC+ files or a labeled TSV.

```bash
python run.py train --data my_dimers.tsv --out results/my_model --jobs 2
```

The TSV uses tab-separated columns `id`, `seq1`, `hep1`, `seq2`, `hep2`, `label`, and optional `group`. Supply unique dimer IDs, equal-length N-to-C strands, one heptad letter `a`–`g` per residue, and labels `1` (parallel) or `-1` (antiparallel). Use `PDBID_segment` IDs for PDB-derived records and `group` to keep related records together.

## Predict an orientation and scan for alignments

```bash
python run.py predict --model results/demo \
  --seq1 LLELLALLETFI --hep1 defgabcdefga \
  --seq2 LLELLALLETFI --hep2 defgabcdefga

python run.py scan --model results/demo \
  --pcoil1 examples/2zta_pcoils.out --pcoil2 examples/2zta_pcoils.out \
  --out results/2zta_windows.tsv
```

`predict` prints JSON with orientation-class scores. `scan` accepts four-column annotations or the MPI PCOILS server's `ProbList` download and writes ranked candidate windows to a TSV. For files with all three PCOILS columns, `--pcoils-window` selects the 14-, 21-, or 28-residue predictor setting and defaults to 21. `--window` separately sets the length of the window COCONUT scores. The optional chaining heuristic selects nonoverlapping windows.


## Generate structures

```bash
python run.py build --sequence LQKDLNDKTEENNRL \
  --parameters examples/standard_cc_dimer.par --out results/dimer_ca.pdb

python run.py build --sequence LQKDLNDKTEENNRL \
  --parameters examples/standard_cc_trimer.par --out results/trimer_ca.pdb
```

The parameter file specifies geometry, strand count, and register. The output is an idealized parallel Cα PDB. Use `python run.py rmsd --help` to compare it with a reference structure.

## Evaluate a test dataset

For an existing labeled test TSV, audit it against the data used to train the model.

```bash
python run.py audit-similarity --train data/ccplus_legacy --test test_dimers.tsv \
  --out results/test_overlap.json
```

Use a test set with `holdout_dimers_linked_to_training` equal to `0` in the audit report.

```bash
python run.py evaluate --model results/demo --data test_dimers.tsv \
  --out results/test_metrics.json
```

If you trained on your own data, use that input and model directory in the two commands.

### Try evaluation with the bundled data

This example creates an internal holdout by setting aside about 20% of the PDB and sequence groups before training a separate model. All files are generated under `results/holdout/`.

```bash
python run.py prepare --input data/ccplus_legacy --out results/holdout/all_dimers.tsv
python run.py cluster --data results/holdout/all_dimers.tsv --out results/holdout/clusters.tsv
python scripts/make_ccnut_validation_split.py --input results/holdout/all_dimers.tsv \
  --clusters results/holdout/clusters.tsv --out-dir results/holdout
python run.py audit-similarity --train results/holdout/train_dimers.tsv \
  --test results/holdout/heldout_dimers.tsv --out results/holdout/test_overlap.json
python run.py train --data results/holdout/train_dimers.tsv --out results/holdout/model --jobs 2
python run.py evaluate --model results/holdout/model --data results/holdout/heldout_dimers.tsv \
  --out results/holdout/test_metrics.json
```

## Regenerate plots

Run these commands from the repository root with Matplotlib installed in the `ccnut` environment. Plots and tables are saved under the Git-ignored `results/` directory.

### Current dataset plots

```bash
conda activate ccnut

for format in pdf png svg; do
  python run.py plot all --data data/ccplus_legacy \
    --out-dir results/validation/dataset --format "$format"
done
```

This reads the supplied dataset directly and writes four figures in each format.

- `dataset_distributions` shows segment lengths and hex-pair counts. Antiparallel bars are drawn first so the parallel bars remain visible.
- `ads_density` shows four distributions, with duplicate windows removed within each group. The antiparallel `ada`-`dad` and `dad`-`ada` measurements have separate curves, as do parallel `ada` and `dad`. Model training uses a pooled antiparallel density. The companion `ads_density_pairwise_ttests.tsv` reports six two-sided Welch tests of mean ADS on the deduplicated window scores, with raw and Holm-adjusted p-values. Overlapping windows from a dimer can remain dependent after deduplication, so these window-level p-values are exploratory.
- `parallel_residue_heatmaps` and `antiparallel_residue_heatmaps` show residue-pair frequencies on a shared scale. Both axes group residues by side-chain chemistry in the order aliphatic (`AVILM`), aromatic (`FYW`), glycine and proline (`GP`), polar uncharged (`STCNQ`), basic (`HKR`), and acidic (`DE`).

The heatmap counts and normalized frequencies are in `residue_pair_frequencies.tsv`. To add alignment or validation plots to the bundle, supply `--scan` or `--oof` with the corresponding TSV.

### Cross-validation plots

Run [the validation commands](#reproduce-the-validation-runs) to generate the prediction TSVs.

```bash
for folds in 2 5 10; do
  for format in pdf png svg; do
    python run.py plot validation --data data/ccplus_legacy \
      --oof "results/validation/cv-$folds/cv_out_of_fold.tsv" \
      --out-dir "results/validation/cv-$folds/plots" --format "$format"
  done
done
```

The output contains the ROC curve, confusion matrix, orientation-score scatter, and accuracy by segment length.

### Alignment maps

Plot the candidate windows from the demo scan. To show more candidates, rerun `scan` with a larger `--top` value first.

```bash
python run.py plot alignment --input results/2zta_windows.tsv \
  --out results/figures/2zta_alignment.pdf
```

Parallel and antiparallel windows appear in separate panels with N-to-C axes. Color shows the Random Forest orientation score. Pass `--chain CHAIN.tsv` to overlay windows selected by the chaining heuristic.

### Feature importance

Use the demo's model and held-out dimers to recompute individual feature importance and replot it.

```bash
python run.py importance --model results/holdout/model \
  --data results/holdout/heldout_dimers.tsv --repeats 20 --jobs 2 \
  --out results/importance.tsv

for format in pdf png svg; do
  python run.py plot importance --input results/importance.tsv \
    --out "results/figures/importance.$format" --top 20
done
```

Each bar shows the mean decrease in held-out balanced accuracy after shuffling one input. Error bars show the standard deviation across shuffles. ADS labels distinguish phased contrast from the absolute difference between adjacent packing scores. The TSV contains all 122 inputs. Use `--top 122` to show them all.

## Run the software tests

```bash
python -m pytest -q
```

## Build the HTML documentation

Run from the project directory with the `ccnut` environment active.

```bash
python -m pip install sphinx sphinx-rtd-theme
make -C docs html
```

Open `docs/build/html/index.html` to browse the generated documentation.

## License

COCONUT is available under the GNU Lesser General Public License, version 3 or later. See [COPYING.LESSER](COPYING.LESSER).
