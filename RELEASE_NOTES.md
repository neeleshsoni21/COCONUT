# COCONUT manuscript support release 1.0.0

- Verified and archived exact 114-feature original v2 training matrix with checksum.
- Added `reproduce-manuscript` to reproduce historical 2/5/10-fold Random Forest ACC/MCC and output predictions.
- Separated historical reproduction clearly from leakage-aware `train`.
- Changed the release CLI's CC+ directory loader to **not** perform known-label-dependent trimming; raw 1149 records are retained. The old trim changed 366 records.
- Frequency distributions, KDEs and the classifier are re-fit inside grouped validation folds; final model is refitted separately using all provided records.
- Default `train` grouping is sequence-overlap clusters (and links same PDB). The complete downloadable release archive contains a trained model under `results/manuscript_safe_model`. The GitHub source repository intentionally does not track model binaries or generated results; run the documented training command to generate them locally.
- Preserved `run.py` source execution, predict, scan, build, RMSD and legacy documentation assets. Previous experimental bias/ablation commands remain optional diagnostics.
- The safe refit is **not feature-/prediction-equivalent** to original v2 and does not claim reproduction of original coiled-coil modeling or all paper figures.
- Does **not** alter or replace manuscript MCC/ACC numbers. The supplied documents clearly describe their different provenance and validation caveats.
