# COCONUT

COCONUT predicts parallel or antiparallel orientation for coiled-coil dimers with annotated heptad registers, scans pairs of sequences for candidate alignments, and builds idealized parallel Cα structures. The bundled CC+ dataset contains 1,149 labeled dimers and is ready for training.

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

The demo trains a model in `results/demo/`, predicts an example, scans 2ZTA, and generates dimer and trimer Cα PDB files. It writes holdout metrics to `results/holdout/test_metrics.json` and individual feature importance to `results/importance.tsv`. With Matplotlib installed, it exports PDF, PNG, and SVG figures to `results/figures/`. Pass an output directory, for example `bash examples/run_demo.sh results/demo-check`, to keep runs separate. The [validation guide](SCIENTIFIC_VALIDATION.md) gives the commands for all three fold counts.

## Train or retrain a model

```bash
python run.py train --data data/ccplus_legacy --out results/demo --jobs 2
```

The defaults are five sequence-grouped folds, 100 trees, and seed 1. Each fold fits its own residue frequencies, density estimators, and classifier. Training then refits a model on the full input dataset.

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

`predict` prints JSON with orientation-class scores. `scan` reads position, amino acid, heptad, and confidence columns from the annotation files and writes ranked candidate windows to a TSV.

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

## Run the software tests

```bash
python -m pytest -q
```

See [validation details](SCIENTIFIC_VALIDATION.md) and [optional plotting commands](PLOTTING.md). COCONUT is available under the GNU Lesser General Public License, version 3 or later. See [COPYING.LESSER](COPYING.LESSER).

## Build the HTML documentation

Run from the project directory with the `ccnut` environment active.

```bash
python -m pip install sphinx sphinx-rtd-theme
make -C docs html
```

Open `docs/build/html/index.html` to browse the generated documentation.
