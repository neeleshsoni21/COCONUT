"""Auditable reproduction of historical COCONUT RF validation results.

IMPORTANT: the historical 114-feature matrix was produced once from the full
labeled dataset before cross-validation. The results reproduce the submitted
manuscript but MUST NOT be represented as leakage-free or external validation.

For leak-aware model evaluation use `python run.py train --data ... --groups
sequence` instead; fold-specific frequency/KDE fitting is part of that model.
"""
from __future__ import annotations
import csv
import hashlib
import json
from pathlib import Path
from typing import Sequence
import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import accuracy_score, matthews_corrcoef, confusion_matrix, roc_auc_score
from sklearn import __version__ as sklearn_version


def _project_root() -> Path:
    return Path(__file__).resolve().parents[2]


def archived_features_path() -> Path:
    return _project_root() / 'reference' / 'legacy_v2' / 'CC_dataset_dimers_RF_scores.txt'


def read_legacy_matrix(path: Path | str):
    path = Path(path)
    X=[]; y=[]; ids=[]
    with path.open() as stream:
        for line_number, line in enumerate(stream, 1):
            toks=line.split()
            if not toks: continue
            if len(toks)!=116:
                raise ValueError(f'{path}:{line_number}: expected 114 features + id + orientation, got {len(toks)} tokens')
            X.append([float(x) for x in toks[:114]])
            ids.append(toks[-2])
            label=int(toks[-1])
            if label not in (-1,1):
                raise ValueError(f'{path}:{line_number}: orientation must be +/-1')
            y.append(label)
    X=np.asarray(X, dtype=float)
    y=np.asarray(y,dtype=int)
    if len(X)==0 or not np.isfinite(X).all():
        raise ValueError('No finite feature matrix was found')
    if len(ids)!=len(set(ids)):
        raise ValueError('Duplicate dimer identifiers in legacy matrix')
    return X,y,ids


def reproduce_legacy_cv(*, out: Path | str, folds: Sequence[int]=(2,5,10), jobs: int=2,
                        matrix: Path | str | None=None, seed: int=1) -> dict:
    """Match the historical 100-tree, entropy RF and stratified fold protocol.

    The `precomputed_global_features` flag is deliberately prominent: the
    pre-fit feature matrix is NOT a leakage-free benchmark. Never mix this
    report with the fold-refit metrics from `train`.
    """
    matrix=Path(matrix) if matrix is not None else archived_features_path()
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    raw_sha256=hashlib.sha256(matrix.read_bytes()).hexdigest()
    X,y,ids=read_legacy_matrix(matrix)
    report={'protocol':'historical RF on globally precomputed 114-feature matrix',
            'leakage_free':False,'does_not_estimate_independent_generalization':True,
            'critical_warning':'Dataset-wide residue frequencies and KDE models were fitted before CV. Historical statistics only.',
            'feature_matrix_sha256':raw_sha256,'feature_matrix':str(matrix),
            'n':len(y),'n_features':int(X.shape[1]),'class_counts':{'parallel':int((y==1).sum()), 'antiparallel':int((y==-1).sum())},
            'classifier':{'trees':100,'criterion':'entropy','bootstrap':True,'class_weight':{'-1':1.0,'1':1.0},'random_seed':seed},
            'scikit_learn_version':sklearn_version, 'folds':{}}
    for nfolds in folds:
        nfolds=int(nfolds)
        cv=StratifiedKFold(n_splits=nfolds,shuffle=True,random_state=seed)
        all_probs=np.full(len(y),np.nan)
        all_pred=np.zeros(len(y),dtype=int)
        all_folds=np.zeros(len(y),dtype=int)
        per_fold=[]
        for i,(train,test) in enumerate(cv.split(X,y),1):
            clf=RandomForestClassifier(n_estimators=100,bootstrap=True,
                 class_weight={-1:1.0,1:1.0},n_jobs=jobs,criterion='entropy',random_state=seed)
            clf.fit(X[train],y[train])
            pred=clf.predict(X[test]); probs=clf.predict_proba(X[test])[:,list(clf.classes_).index(1)]
            all_pred[test]=pred;all_probs[test]=probs;all_folds[test]=i
            per_fold.append({'fold':i,'n_test':len(test),
                            'accuracy':float(accuracy_score(y[test],pred)),
                            'mcc':float(matthews_corrcoef(y[test],pred)),
                            'confusion_true_AP_P_pred_AP_P':confusion_matrix(y[test],pred,labels=[-1,1]).tolist()})
        if np.isnan(all_probs).any() or (all_folds==0).any():
            raise AssertionError('Incomplete out-of-fold results')
        cv_report={'mean_fold_accuracy':float(np.mean([f['accuracy'] for f in per_fold])),
                   'mean_fold_mcc':float(np.mean([f['mcc'] for f in per_fold])),
                   'overall_oof_accuracy':float(accuracy_score(y,all_pred)),
                   'overall_oof_mcc':float(matthews_corrcoef(y,all_pred)),
                   'overall_oof_auc':float(roc_auc_score(y==1,all_probs)),
                   'confusion_true_AP_P_pred_AP_P':confusion_matrix(y,all_pred,labels=[-1,1]).tolist(),
                   'per_fold':per_fold}
        report['folds'][str(nfolds)]=cv_report
        with (out/f'legacy_{nfolds}_fold_out_of_fold.tsv').open('w',newline='') as stream:
            writer=csv.writer(stream,delimiter='\t')
            writer.writerow(['id','label','fold','prediction','p_parallel'])
            writer.writerows((ident,int(label),int(fold),int(pred),f'{float(prob):.12g}')
                for ident,label,fold,pred,prob in zip(ids,y,all_folds,all_pred,all_probs))
    (out/'legacy_cv_report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
