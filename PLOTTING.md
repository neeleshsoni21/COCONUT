# COCONUT plotting utilities

These optional commands plot COCONUT datasets, alignments, and validation results. Install Matplotlib in the `ccnut` environment to use them.

```bash
conda activate ccnut
conda install -c conda-forge matplotlib -y
```

Run the commands from the project directory. The alignment and validation examples use the model and predictions from the [bundled demo](README.md#run-the-bundled-demo).

## Alignment maps — Fig. 5-style candidate segment plots

First generate a scan with **enough candidates for a useful map**. `--top` is a limit on returned scored rows, so a map made from `--top 50` contains **only 50 candidates**; it is not an exhaustive alignment heatmap.

```bash
python run.py scan \
  --model results/demo \
  --pcoil1 examples/2zta_pcoils.out \
  --pcoil2 examples/2zta_pcoils.out \
  --window 18 --top 1000 \
  --out results/2zta_scan.tsv

python run.py plot alignment \
  --input results/2zta_scan.tsv \
  --out results/figures/2zta_alignment.pdf
```

Parallel and antiparallel candidate windows appear in separate panels, both N-to-C axes. The figure uses the RF **orientation-class score**, not experimental binding affinity, thermodynamic stability or calibrated probability. An optional `--chain CHAIN.tsv` can overlay selected segments; it does not compute an optimal alignment.

## Residue-pair interaction heatmaps — Fig. 2-style

```bash
python run.py plot heatmaps \
  --data data/ccplus_legacy \
  --out-dir results/figures --format pdf
```

Creates `parallel_residue_heatmaps.pdf` and `antiparallel_residue_heatmaps.pdf` in the manuscript's two-row layout with a shared yellow-to-blue probability scale. `residue_pair_frequencies.tsv` contains the counts and normalized frequencies from the supplied dataset.

Both axes use the same chemical groups in every panel. In plot order, these are aliphatic (`AVILM`), aromatic (`FYW`), glycine and proline (`GP`), polar uncharged (`STCNQ`), basic (`HKR`), and acidic (`DE`). The lines and tick colors mark group boundaries. Each cell shows the observed frequency for its residue pair within that heptad category.

## Atomic-density score distributions — Fig. 1F-style

```bash
python run.py plot density \
  --data data/ccplus_legacy \
  --out results/figures/ads_density.pdf
```

Plots descriptive Scott-bandwidth KDEs for parallel and antiparallel `ada` and `dad` motifs with the manuscript's filled curves and color palette. The display covers the observed range of scores.

## Dataset composition — Fig. 1D/E-style

```bash
python run.py plot dataset \
  --data data/ccplus_legacy \
  --out results/figures/dataset_distributions.pdf
```

Both histograms draw antiparallel bars first so parallel bars remain visible where they overlap.

## Cross-validation ROC, confusion, score scatter, and length accuracy — Fig. 3-style

```bash
python run.py plot validation \
  --oof results/demo/cv_out_of_fold.tsv \
  --data data/ccplus_legacy \
  --out-dir results/figures/validation --format pdf
```

Outputs `roc_oof.pdf`, `confusion_oof.pdf`, `probability_oof.pdf`, and `length_accuracy_oof.pdf`. These come from **out-of-fold** probabilities and are **not** the original globally-precomputed-feature ROC figures. The label `OOF` is part of the filenames to avoid confusion.

## One-command figure bundle

```bash
for format in pdf png svg; do
  python run.py plot all \
    --data data/ccplus_legacy \
    --oof results/demo/cv_out_of_fold.tsv \
    --scan results/2zta_windows.tsv \
    --out-dir results/figures --format "$format"
done
```

You may omit `--scan` and/or `--oof`. Generated figures and TSVs go under `results/`, which the release's `.gitignore` ignores by default.

### Scientific limitations

- These commands **do not alter or refit the machine-learning model**.
- Outputs are new visualizations of the current revised pipeline. They cannot automatically replace the exact historical manuscript figures without reproducing original input semantics and comparing them.
- `scan` generates **ranked windows** and optional heuristic chaining; the original v2 graph-based traceback has not been reimplemented identically.
- Current model builds **idealized Cα-only** structures. The package does not generate a full-atom visualization from sequence alone; use PyMOL/ChimeraX for rendered molecular structures.
- No figure from these commands is evidence of an independent external validation dataset.

## Feature importance (optional)

If you have separately computed `importance` scores using independent labeled evaluation examples, plot them with:

```bash
python run.py plot importance \
  --input results/importance.tsv \
  --out results/figures/importance.pdf --top 20
```

This chart is **not** generated from the model itself and does **not** claim that feature importance is experimentally validated. The input must be produced by `python run.py importance ...` on a suitable independent labeled dataset.
