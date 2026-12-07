"""Feature attribution on an independently labeled evaluation set."""
from __future__ import annotations
from pathlib import Path
import csv
from joblib import Parallel, delayed
import numpy as np
from sklearn.inspection import permutation_importance
from sklearn.metrics import balanced_accuracy_score
from .data import Dimer
from .features import ADS_PATTERN_NAMES, ADS_WINDOW_NAMES

ADS_LIKELIHOODS = 'Atomic density scores (ADS) via KDE likelihoods'
PAIRWISE_FREQUENCIES = {
    'P_a_': 'Pairwise amino acid frequencies (parallel a–a)',
    'P_d_': 'Pairwise amino acid frequencies (parallel d–d)',
    'AP_': 'Pairwise amino acid frequencies (antiparallel a–d / d–a)',
}


def independent_permutation_importance(model, labeled_records: list[Dimer],
                                       *, grouped: bool=False, repeats: int=5, seed: int=1,
                                       n_jobs: int=1) -> list[dict]:
    """Permutation importance for the fitted model inputs.

    Requires a truly independent dataset; the CLI enforces ID/group overlap
    guard. Correlated features can conceal each other's individual importance.
    """
    if any(d.label not in (-1,1) for d in labeled_records):
        raise ValueError('Feature importance requires known orientation labels')
    features = model.named_steps['features']
    X=features.transform(labeled_records)
    y=np.array([d.label for d in labeled_records],dtype=int)
    classifier=model.named_steps['classifier']
    names=features.get_feature_names_out()
    if grouped:
        return _grouped_permutation_importance(
            classifier, X, y, names,
            include_ads=getattr(features, 'use_kde_likelihood', True),
            repeats=repeats, seed=seed, n_jobs=n_jobs,
        )
    result=permutation_importance(classifier,X,y,n_repeats=repeats,
                  random_state=seed,n_jobs=n_jobs,scoring='balanced_accuracy')
    out=[{'feature':str(name),
          'balanced_accuracy_drop_mean':float(mean),
          'balanced_accuracy_drop_sd':float(sd)}
         for name,mean,sd in zip(names,result.importances_mean,result.importances_std)]
    return sorted(out,key=lambda r:-r['balanced_accuracy_drop_mean'])


def _grouped_permutation_importance(classifier, X, y, names, *, include_ads, repeats, seed, n_jobs):
    if repeats < 1:
        raise ValueError('repeats must be >= 1')
    score_inputs = 'residue frequencies + atomic-density likelihoods' if include_ads else 'residue frequencies'
    blocks = {
        'likelihood_': f'Combined orientation scores ({score_inputs})',
        'ADS_': ADS_LIKELIHOODS,
        **PAIRWISE_FREQUENCIES,
    }
    baseline = balanced_accuracy_score(y, classifier.predict(X))
    names = names.astype(str)
    block_columns = {
        label: np.flatnonzero(np.char.startswith(names, prefix))
        for prefix, label in blocks.items()
    }
    frequency_label = PAIRWISE_FREQUENCIES['AP_']
    extra_columns = np.isin(names, (*ADS_WINDOW_NAMES, *ADS_PATTERN_NAMES))
    block_columns[frequency_label] = block_columns[frequency_label][
        ~extra_columns[block_columns[frequency_label]]
    ]
    block_columns['ADS packing pattern'] = np.flatnonzero(np.isin(names, ADS_PATTERN_NAMES))
    block_columns['Valid ADS window counts'] = np.flatnonzero(np.isin(names, ADS_WINDOW_NAMES))
    separate_inputs = np.any(np.char.startswith(names, 'ADS_'))
    rng = np.random.default_rng(seed)
    permutations = [rng.permutation(len(X)) for _ in range(repeats)]

    def score_block(label, columns):
        shuffled = X.copy()
        drops = []
        for order in permutations:
            # Move the entire feature block together to preserve its internal relationships.
            shuffled[:, columns] = X[np.ix_(order, columns)]
            drops.append(baseline - balanced_accuracy_score(y, classifier.predict(shuffled)))
        return {
            'feature': label, 'n_columns': len(columns),
            'feature_model': 'separate_ads' if separate_inputs else 'combined_scores',
            'baseline_balanced_accuracy': float(baseline),
            'balanced_accuracy_drop_mean': float(np.mean(drops)),
            'balanced_accuracy_drop_sd': float(np.std(drops)),
        }

    rows = Parallel(n_jobs=n_jobs, prefer='threads')(
        delayed(score_block)(label, columns)
        for label, columns in block_columns.items() if len(columns)
    )
    return sorted(rows, key=lambda row: -row['balanced_accuracy_drop_mean'])


def write_importance_tsv(rows: list[dict],path: str|Path):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,delimiter='\t',fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
