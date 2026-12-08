Usage, examples, and tests
==========================

Run the commands on this page from the repository root. Create the Conda
environment once, then activate it before running COCONUT.

.. code-block:: bash

   conda env create -f environment.yml
   conda activate ccnut
   python run.py --help

Run the bundled example
-----------------------

.. code-block:: bash

   bash examples/run_demo.sh results/quickstart

The demo trains on the bundled CC+ data, predicts an orientation, scans the
2ZTA example, and generates idealized dimer and trimer structures. It also
trains a separate model for a sequence-grouped internal holdout. Look for
``demo/cv_report.json``, ``2zta_windows.tsv``, ``dimer_ca.pdb``, and
``holdout/test_metrics.json`` under ``results/quickstart/``. The demo also
generates figures when Matplotlib is installed.

Train, predict, and scan
------------------------

.. code-block:: bash

   python run.py train --data data/ccplus_legacy --out results/my_model --jobs 2

   python run.py predict --model results/my_model \
     --seq1 LLELLALLETFI --hep1 defgabcdefga \
     --seq2 LLELLALLETFI --hep2 defgabcdefga

   python run.py scan --model results/my_model \
     --pcoil1 examples/2zta_pcoils.out --pcoil2 examples/2zta_pcoils.out \
     --out results/2zta_windows.tsv

``predict`` takes equal-length N-to-C strands with one continuous heptad
letter per residue and reports orientation scores in JSON. ``scan`` ranks
candidate alignments and writes a TSV. It accepts four-column annotations
or raw MPI PCOILS ``ProbList`` files. For ``ProbList`` inputs,
``--pcoils-window`` selects the 14-, 21-, or 28-residue PCOILS setting
(default 21). ``--window`` sets the COCONUT candidate length (default 18).

To train on your own dataset, pass a labeled TSV to ``--data``. The TSV
requires ``id``, ``seq1``, ``hep1``, ``seq2``, ``hep2``, and ``label``.
Use ``1`` for parallel and ``-1`` for antiparallel. An optional ``group``
column keeps related entries together during grouped validation.

Build an idealized structure
----------------------------

.. code-block:: bash

   mkdir -p results
   python run.py build --sequence LQKDLNDKTEENNRL \
     --parameters examples/standard_cc_dimer.par --out results/dimer_ca.pdb

The parameter file specifies the register, strand count, and geometry.
The output is an idealized parallel C-alpha PDB model.

Run the software tests and model validation
-------------------------------------------

.. code-block:: bash

   python -m pytest -q

To run a shorter set of core tests, use ``python -m pytest -q tests/test_core.py``.
The plotting tests require Matplotlib.

To run the bundled dataset's sequence-grouped 2-, 5-, and 10-fold
cross-validation, train into separate output directories.

.. code-block:: bash

   for folds in 2 5 10; do
     python run.py train --data data/ccplus_legacy \
       --out "results/validation/cv-$folds" --folds "$folds" --jobs 2
   done

Each run writes ``cv_report.json`` and ``cv_out_of_fold.tsv``. Use these
files for cross-validation metrics and predictions. The saved model is a
separate refit on all supplied training records.

Evaluate a labeled test dataset
-------------------------------

.. code-block:: bash

   python run.py audit-similarity --train data/ccplus_legacy --test test_dimers.tsv \
     --out results/test_overlap.json

Check that ``holdout_dimers_linked_to_training`` is zero before running
the evaluation. For a custom model, supply its actual training data to
the audit and its model directory to ``evaluate``.

.. code-block:: bash

   python run.py evaluate --model results/my_model --data test_dimers.tsv \
     --out results/test_metrics.json
