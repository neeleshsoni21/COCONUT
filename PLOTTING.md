# COCONUT plotting utilities

These optional commands plot COCONUT datasets, alignments, and validation results. Install Matplotlib in the `ccnut` environment to use them.

```bash
conda activate ccnut
conda install -c conda-forge matplotlib -y
```

Run the commands from the project directory. The alignment and validation examples use the model and predictions from the [bundled demo](README.md#run-the-bundled-demo).

## Alignment maps

`--top` limits how many ranked windows the scan saves. The plot displays the windows in the resulting TSV.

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

Parallel and antiparallel candidate windows appear in separate panels with N-to-C axes. Color shows the Random Forest orientation score. Pass `--chain CHAIN.tsv` to overlay windows selected by the chaining heuristic.

## Residue-pair interaction heatmaps

```bash
python run.py plot heatmaps \
  --data data/ccplus_legacy \
  --out-dir results/figures --format pdf
```

Creates `parallel_residue_heatmaps.pdf` and `antiparallel_residue_heatmaps.pdf` with a shared yellow-to-blue probability scale. `residue_pair_frequencies.tsv` contains the counts and normalized frequencies from the supplied dataset.

Both axes use the same chemical groups in every panel. In plot order, these are aliphatic (`AVILM`), aromatic (`FYW`), glycine and proline (`GP`), polar uncharged (`STCNQ`), basic (`HKR`), and acidic (`DE`). The lines and tick colors mark group boundaries. Each cell shows the observed frequency for its residue pair within that heptad category.

## Atomic-density score distributions

```bash
python run.py plot density \
  --data data/ccplus_legacy \
  --out results/figures/ads_density.pdf
```

Plots filled Scott-bandwidth KDE curves for parallel and antiparallel `ada` and `dad` motifs over the observed range of scores.

## Dataset composition

```bash
python run.py plot dataset \
  --data data/ccplus_legacy \
  --out results/figures/dataset_distributions.pdf
```

Both histograms draw antiparallel bars first so parallel bars remain visible where they overlap.

## Cross-validation ROC, confusion matrix, scores, and length accuracy

```bash
python run.py plot validation \
  --oof results/demo/cv_out_of_fold.tsv \
  --data data/ccplus_legacy \
  --out-dir results/figures/validation --format pdf
```

Uses the out-of-fold probabilities to write `roc_oof.pdf`, `confusion_oof.pdf`, `probability_oof.pdf`, and `length_accuracy_oof.pdf`.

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

## Feature importance (optional)

The demo generates this plot using the model fitted to the holdout training split. To regenerate it separately, use the same model and held-out dimers.

Each bar shows the mean decrease in held-out balanced accuracy after shuffling one input. Error bars show the standard deviation across shuffles. Pairwise amino acid frequency labels give the heptad contact and its zero-based slot. ADS packing labels distinguish the phased contrast from the absolute difference between adjacent packing scores.

```bash
python run.py importance \
  --model results/holdout/model \
  --data results/holdout/heldout_dimers.tsv \
  --repeats 20 \
  --out results/importance.tsv

for format in pdf png svg; do
  python run.py plot importance \
    --input results/importance.tsv \
    --out "results/figures/importance.$format" --top 20 --include-ads
done
```

`--include-ads` keeps the ADS packing inputs visible when they fall outside the top results. The TSV includes all 122 inputs, and `--top 122` plots them all.
