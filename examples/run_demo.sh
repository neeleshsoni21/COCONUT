#!/usr/bin/env bash
# From the repository root, run the setup once:
#   conda env create -f environment.yml
#   conda activate ccnut
# Then run: bash examples/run_demo.sh [output-directory]
set -euo pipefail
cd "$(dirname "$0")/.."

output_dir=${1:-results}
data_dir=data/ccplus_legacy
model_dir="$output_dir/demo"
holdout_dir="$output_dir/holdout"

# Fit and validate on the bundled dataset, then save a full-data model.
python run.py train --data "$data_dir" --out "$model_dir" --jobs 2

python run.py predict --model "$model_dir" \
  --seq1 LLELLALLETFI --hep1 defgabcdefga \
  --seq2 LLELLALLETFI --hep2 defgabcdefga

python run.py scan --model "$model_dir" \
  --pcoil1 examples/2zta_pcoils.out --pcoil2 examples/2zta_pcoils.out \
  --out "$output_dir/2zta_windows.tsv"

python run.py build --sequence LQKDLNDKTEENNRL \
  --parameters examples/standard_cc_dimer.par --out "$output_dir/dimer_ca.pdb"

python run.py build --sequence LQKDLNDKTEENNRL \
  --parameters examples/standard_cc_trimer.par --out "$output_dir/trimer_ca.pdb"

# Train a separate model for the grouped internal holdout.
python run.py prepare --input "$data_dir" --out "$holdout_dir/all_dimers.tsv"
python run.py cluster --data "$holdout_dir/all_dimers.tsv" --out "$holdout_dir/clusters.tsv"
python scripts/make_ccnut_validation_split.py --input "$holdout_dir/all_dimers.tsv" \
  --clusters "$holdout_dir/clusters.tsv" --out-dir "$holdout_dir"
python run.py audit-similarity --train "$holdout_dir/train_dimers.tsv" \
  --test "$holdout_dir/heldout_dimers.tsv" --out "$holdout_dir/test_overlap.json"
python run.py train --data "$holdout_dir/train_dimers.tsv" \
  --out "$holdout_dir/model" --jobs 2
python run.py evaluate --model "$holdout_dir/model" --data "$holdout_dir/heldout_dimers.tsv" \
  --out "$holdout_dir/test_metrics.json"
python run.py importance --model "$holdout_dir/model" --data "$holdout_dir/heldout_dimers.tsv" \
  --out "$output_dir/importance.tsv" --repeats 20 --jobs 2

# Matplotlib is optional. Export all three formats when it is installed.
if python -c 'import matplotlib' 2>/dev/null; then
  for format in pdf png svg; do
    python run.py plot all --data "$data_dir" --oof "$model_dir/cv_out_of_fold.tsv" \
      --scan "$output_dir/2zta_windows.tsv" --out-dir "$output_dir/figures" --format "$format"
    python run.py plot importance --input "$output_dir/importance.tsv" \
      --out "$output_dir/figures/importance.$format" --top 20 --include-ads
  done
else
  printf '%s\n' 'Install Matplotlib to enable figure export.'
fi
