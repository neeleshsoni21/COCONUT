"""Feature attribution on an independently labeled evaluation set."""
from __future__ import annotations
from pathlib import Path
import csv
import numpy as np
from sklearn.inspection import permutation_importance
from .data import Dimer


def independent_permutation_importance(model, labeled_records: list[Dimer],
                                       *, repeats: int=5, seed: int=1,
                                       n_jobs: int=1) -> list[dict]:
    """Permutation importance for the 114 engineered RF inputs.

    Requires a truly independent dataset; the CLI enforces ID/group overlap
    guard. Correlated features can conceal each other's individual importance.
    """
    if any(d.label not in (-1,1) for d in labeled_records):
        raise ValueError('Feature importance requires known orientation labels')
    X=model.named_steps['features'].transform(labeled_records)
    y=np.array([d.label for d in labeled_records],dtype=int)
    classifier=model.named_steps['classifier']
    result=permutation_importance(classifier,X,y,n_repeats=repeats,
                  random_state=seed,n_jobs=n_jobs,scoring='balanced_accuracy')
    names=model.named_steps['features'].get_feature_names_out()
    out=[{'feature':str(name),
          'balanced_accuracy_drop_mean':float(mean),
          'balanced_accuracy_drop_sd':float(sd)}
         for name,mean,sd in zip(names,result.importances_mean,result.importances_std)]
    return sorted(out,key=lambda r:-r['balanced_accuracy_drop_mean'])


def write_importance_tsv(rows: list[dict],path: str|Path):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
