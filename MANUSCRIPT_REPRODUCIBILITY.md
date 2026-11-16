# Historical manuscript reproducibility

## Purpose

The original COCONUT v2 archive supplied with the manuscript includes:

- 1,149 labeled dimer examples (897 antiparallel; 252 parallel).
- `CC_dataset_dimers_RF_scores.txt` with **114 precomputed features per dimer** and labels.
- The historical `Core/ml_prediction.py` using `StratifiedKFold`, `random_state=1`, 100 estimators, bootstrap resampling, and entropy splitting.

`python run.py reproduce-manuscript` repeats the classifier stage using **exactly this archived feature matrix**, not features recomputed from a newer approximation. The source matrix, original scripts, and saved frequency/KDE assets are retained as a read-only reference in `reference/legacy_v2`. The provenance file records the SHA-256 checksum of the original matrix.

## Reproduced values

| CV | Mean fold accuracy | Mean fold MCC |
|--|--:|--:|
| 2 | 0.9564853810 | 0.8720729772 |
| 5 | 0.9625783178 | 0.8900672062 |
| 10 | 0.9608390542 | 0.8850057327 |

The 10-fold pooled confusion matrix (actual AP/P in rows, predicted AP/P in columns) is `[[880, 17], [28, 224]]`.

These are **the historical reported statistics**, accurately reproduced under their original computational conditions. They are **not** a new evaluation. In particular:

1. The saved dataset-wide feature matrix uses residue pair frequencies and atomic-density KDEs fitted before fold separation. Its cross-validation estimates can be optimistic because the held-out fold contributed to feature estimation.
2. The original dataset-preprocessing code uses the known orientation label for terminal trimming of 366 of the 1,149 dimers; that is unsuitable for blind inference unless an equivalent label-neutral procedure is specified.
3. Independent sequence families were not enforced in the original stratified folds.
4. The probability assigned to a dimer is a classifier probability, not its measured thermodynamic stability.
5. Reproducing original classifier metrics does **not** independently verify the manuscript's RMSD claims or structural modeling examples.

## Use in the paper

Do not silently replace the original MCCs with the modern code's MCC. Equally, do not describe the historical cross-validation figures as independently verified generalization. The article can report the original metrics transparently **with a clear qualification of the historical preprocessing and validation**, accompanied by the supplementary, more conservative sequence-grouped results when appropriate. If the published claims depend on unbiased out-of-sample accuracy, those claims need reconsideration rather than retaining the original values unchanged.
