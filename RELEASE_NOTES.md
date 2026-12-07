# COCONUT 1.0.0

- Train on the bundled 1,149 labeled CC+ dimers or on your own labeled TSV. Training fits features and the classifier inside sequence-grouped folds and saves a separate full-data model.
- Run orientation prediction, alignment scans, and parallel Cα structure generation with `bash examples/run_demo.sh`.
- Evaluate a labeled test set or generate a grouped holdout from the bundled data. See the [quickstart](README.md).
- The source distribution includes the training inputs and runnable examples. Trained models and other outputs are written locally under `results/` in the demo.
