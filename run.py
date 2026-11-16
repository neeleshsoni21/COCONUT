#!/usr/bin/env python3
"""Run COCONUT directly from the source checkout without installing it.

Examples (from the project root)::

    python run.py --help
    python run.py train --data data/ccplus_legacy --out results/test_model --folds 5 --groups pdb
    python run.py predict --model results/test_model --seq1 LLELLALLETFI --hep1 defgabcdefga --seq2 LLELLALLETFI --hep2 defgabcdefga
    python run.py build --sequence LQKDLNDKTEENNRL --strands 3 --parameters examples/standard_cc_trimer.par --out results/trimer.pdb

Only the external scientific Python dependencies need to be installed.
"""
from __future__ import annotations

import sys
from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parent
    source = root / "src"

    # The original v0.1.0 rebuild uses `coconut_ng`. Also support local
    # checkouts renamed to `coconut`, as in `python -m coconut`.
    if (source / "coconut").is_dir():
        package = "coconut"
    elif (source / "coconut_ng").is_dir():
        package = "coconut_ng"
    else:
        raise SystemExit(
            "Cannot find src/coconut/ or src/coconut_ng/. "
            "Run this launcher from a complete COCONUT source checkout."
        )

    sys.path.insert(0, str(source))
    from importlib import import_module

    cli = import_module(f"{package}.cli")
    cli.main()


if __name__ == "__main__":
    main()
