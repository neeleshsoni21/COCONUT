# Validation note: manuscript release vs deployment model

## Two different numerical experiments

**Historical COCONUT v2:** The 114 input features come from a precomputed table built with global frequency/KDE estimates and legacy label-dependent sequence trimming. The original RF cross-validation exactly reproduces the manuscript metrics. This does not remove information leakage.

**Leakage-aware deployment model:** `python run.py train --data data/ccplus_legacy --groups sequence` loads CC+ records **without any label-dependent trimming**; model feature extraction (`CoiledCoilFeatures`) and classification occur in a scikit-learn `Pipeline` refitted within each fold. The entire training set is separately refitted after evaluation for deployment. Candidate sequences are always read N-to-C, whether P or AP. Data are grouped by original PDB and high-identity ungapped sequence overlap (70% identity, 80% shorter-sequence coverage, minimum 11 aligned residues); this is not a guarantee of full evolutionary-family independence.

Using this final release with the supplied 1,149-dimer dataset, five sequence-grouped folds, 100 trees, seed 1, two jobs, and the documented 70% threshold gave:

- OOF accuracy: **0.8825065274**
- Balanced accuracy: **0.8477066412**
- Matthews correlation coefficient: **0.6710853303**
- ROC-AUC: **0.9215219161**
- Confusion matrix (AP,P rows and columns): `[[816,81],[54,198]]`

This provides a **more conservative internal assessment** but is not an independent external test and is **not numerically equivalent to the original RF feature-generation pathway**. The 114-dimensional representation is inspired by v2's residue-pair and ADS/KDE models but uses numerically stable log-likelihoods and different smoothing. Numerical changes must not be attributed solely to the change in validation protocol.

## Residual scientific limitations

- The CC+ extracted strand pairing/register is supplied using structure-derived annotations. Label-neutral end trimming addresses one potential label leak but cannot transform this benchmark into completely blind register and orientation prediction from unannotated protein sequences.
- Short coiled-coil sequences may share high identity without clear homology; the sequence clustering protocol uses a heuristic and should be reported as such.
- Hyperparameter optimization was not nested, and the clustering threshold should not be tuned by selecting the highest CV score.
- Pair-specific input sequences are **not** being shown to bind experimentally, nor are thermodynamic affinities being predicted.
- The modern `scan` chaining is a heuristic, not the original full graph-based register alignment routine.
- Idealized `build` output contains **C-alpha atoms only**. Do not describe RMSD against this output as an all-heavy-atom comparison.
- The manuscript's remaining figures, residue-frequency plots, and structural RMSDs have not been regenerated in this release.

## Recommended journal wording

*The originally reported classification performance was obtained by stratified cross-validation of precomputed feature vectors. Because residue-frequency and atomic-density estimators were derived from the complete collection before classifier cross-validation, these historical estimates should not be interpreted as independent, leakage-free performance. We additionally provide a modernized pipeline that fits feature estimators within validation folds and groups closely related sequence segments to obtain a more conservative internal assessment.*

Numerical results from the additional assessment should be cited with the code version and precise evaluation protocol; they cannot be represented as a direct replication of the original 96% analysis.
