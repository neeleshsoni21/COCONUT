#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
python -m coconut_ng train --data data/ccplus_legacy --out results/demo --folds 5 --groups pdb --trees 100
python -m coconut_ng predict --model results/demo --seq1 LLELLALLETFI --hep1 defgabcdefga --seq2 LLELLALLETFI --hep2 defgabcdefga
python -m coconut_ng scan --model results/demo --pcoil1 examples/2zta_pcoils.out --pcoil2 examples/2zta_pcoils.out --out results/2zta_windows.tsv
python -m coconut_ng build --sequence LQKDLNDKTEENNRL --parameters examples/standard_cc_trimer.par --out results/trimer_ca.pdb
