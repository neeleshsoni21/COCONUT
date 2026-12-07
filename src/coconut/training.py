"""Cross-validated training, evaluation and artifact provenance."""
from __future__ import annotations
from datetime import datetime, timezone
import json
from pathlib import Path
import hashlib
import csv
import platform
import numpy as np
import scipy, sklearn, joblib
from sklearn.pipeline import Pipeline
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold, train_test_split
from sklearn.metrics import (accuracy_score, balanced_accuracy_score, confusion_matrix,
                             matthews_corrcoef, roc_auc_score, precision_score,
                             recall_score, brier_score_loss)
from .features import CoiledCoilFeatures
from .data import Dimer


def make_pipeline(*, trees: int = 100, seed: int = 1, slots: int = 28,
                  smoothing: float = 1e-20, jobs: int = -1):
    """Retain the original 100-tree entropy-based RF with train-only features."""
    return Pipeline([
        ('features', CoiledCoilFeatures(slots=slots,smoothing=smoothing)),
        ('classifier', RandomForestClassifier(n_estimators=trees, criterion='entropy',
                                              bootstrap=True,random_state=seed,
                                              n_jobs=jobs))])


def predict_proba_parallel(model, records: list[Dimer]) -> np.ndarray:
    cls=model.named_steps['classifier'].classes_
    return model.predict_proba(records)[:,list(cls).index(1)]


def compute_metrics(y, parallel_probs, threshold: float = 0.5):
    labels=np.asarray(y,dtype=int)
    probs=np.asarray(parallel_probs,dtype=float)
    pred=np.where(probs>=threshold,1,-1)
    cm=confusion_matrix(labels,pred,labels=[-1,1])
    result={
        'n':int(len(labels)),
        'accuracy':float(accuracy_score(labels,pred)),
        'balanced_accuracy':float(balanced_accuracy_score(labels,pred)),
        'mcc':float(matthews_corrcoef(labels,pred)),
        'precision_parallel':float(precision_score(labels,pred,pos_label=1,zero_division=0)),
        'recall_parallel':float(recall_score(labels,pred,pos_label=1,zero_division=0)),
        'specificity_antiparallel':float(recall_score(labels,pred,pos_label=-1,zero_division=0)),
        'brier_parallel':float(brier_score_loss(labels==1,probs)),
        'confusion_true_AP_P_pred_AP_P':cm.tolist(),
    }
    try: result['roc_auc']=float(roc_auc_score(labels==1,probs))
    except ValueError:result['roc_auc']=None
    return result


def cross_validate(records: list[Dimer], *, folds: int = 5, group_by: str = 'pdb',
                   seed: int = 1, trees: int = 100, jobs: int = -1, slots: int=28,
                   smoothing: float = 1e-20) -> dict:
    """Every fold refits frequencies, KDE and RF entirely from training dimers.

    group_by='pdb' is a first safeguard, not a full homology cluster split.
    Use a curated 'group' field for sequence-family clusters.
    """
    if folds<2: raise ValueError('folds must be >= 2')
    if len(records)<folds*2:raise ValueError('Too few labeled records')
    y=np.array([d.label for d in records])
    if any(v not in (-1,1) for v in y):raise ValueError('Cross-validation needs labels')
    groups=np.array([d.pdb_group for d in records])
    cv=(StratifiedKFold(n_splits=folds,shuffle=True,random_state=seed)
        if group_by=='none' else
        StratifiedGroupKFold(n_splits=folds,shuffle=True,random_state=seed))
    index=np.arange(len(records))
    splitter=cv.split(index,y) if group_by=='none' else cv.split(index,y,groups)
    probs=np.full(len(records),np.nan)
    fold_report=[]
    for i,(train,test) in enumerate(splitter,1):
        if group_by!='none' and set(groups[train]) & set(groups[test]):
            raise AssertionError('Group leakage detected in validation split')
        if len(np.unique(y[train]))!=2:
            raise ValueError(f'Fold {i} is missing an orientation class; try fewer folds')
        model=make_pipeline(trees=trees,seed=seed,slots=slots,jobs=jobs,smoothing=smoothing)
        model.fit([records[j] for j in train],y[train])
        p=predict_proba_parallel(model,[records[j] for j in test])
        probs[test]=p
        metrics=compute_metrics(y[test],p)
        metrics.update({'fold':i,'n_train':len(train),'n_test':len(test),
                        'train_groups':len(set(groups[train])),
                        'test_groups':len(set(groups[test]))})
        fold_report.append(metrics)
    if np.isnan(probs).any():raise AssertionError('Some samples received no OOF prediction')
    return {'protocol':'fold-local fitted frequencies + KDE + RF',
            'group_by':group_by, 'folds':folds, 'seed':seed,
            'overall':compute_metrics(y,probs), 'per_fold':fold_report,
            'out_of_fold':[{'id':d.id,'group':d.pdb_group,'label':d.label,
                            'p_parallel':round(float(p),8)} for d,p in zip(records,probs)]}


def train_model(records: list[Dimer], output_dir: str|Path, *, seed: int=1,
                trees: int=100, folds: int=5, group_by: str='pdb',
                jobs: int=-1, slots: int=28, smoothing: float=0.5,
                cv: bool=True, source: str='user supplied'):
    """Train a deployable model on *all* supplied labeled records after CV.

    CV is an honest internal assessment (when grouping is appropriate);
    the final model is a distinct full-data refit. External test required.
    """
    output_dir=Path(output_dir);output_dir.mkdir(parents=True,exist_ok=True)
    y=np.array([d.label for d in records])
    if any(a not in (1,-1) for a in y):raise ValueError('All training dimers need labels')
    if len(set(y))!=2:raise ValueError('Both orientations needed')
    report=(cross_validate(records,folds=folds,group_by=group_by,seed=seed,
                           trees=trees,jobs=jobs,slots=slots,smoothing=smoothing)
            if cv else None)
    model=make_pipeline(trees=trees,seed=seed,slots=slots,smoothing=smoothing,jobs=jobs)
    model.fit(records,y)
    joblib.dump(model,output_dir/'coconut_model.joblib',compress=3)
    # This manifest enables automatic overlap checks in `coconut evaluate`.
    with (output_dir/'training_index.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['id','group','label','original_pdb'])
        for d in records:w.writerow([d.id,d.pdb_group,d.label,d.id.split('_')[0]])
    fingerprint=hashlib.sha256('\n'.join(
        '\t'.join(map(str,(d.id,d.seq1,d.hep1,d.seq2,d.hep2,d.label,d.pdb_group)))
        for d in records).encode('utf8')).hexdigest()
    metadata={'version':'1.0.0-manuscript', 'trained_utc':datetime.now(timezone.utc).isoformat(),
              'source':source,'label_neutral_input_verified_by_loader':source.startswith('label-neutral-ccplus::'),
              'dataset_sha256':fingerprint,'n_dimers':len(records),
              'n_parallel':int(np.sum(y==1)),'n_antiparallel':int(np.sum(y==-1)),
              'n_groups':len(set(d.pdb_group for d in records)),
              'trees':trees,'seed':seed,'slots':slots,'smoothing':smoothing,
              'n_features':int(model.named_steps['classifier'].n_features_in_),
              'group_by':group_by,'features':model.named_steps['features'].training_stats_,
              'python':platform.python_version(),'numpy':np.__version__,
              'scipy':scipy.__version__,'scikit_learn':sklearn.__version__,
              'validated_external':False,'note':'Orientation class, not thermodynamic stability.'}
    (output_dir/'model_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    if report is not None:
        (output_dir/'cv_report.json').write_text(json.dumps({k:v for k,v in report.items()
                 if k!='out_of_fold'},indent=2)+'\n')
        with (output_dir/'cv_out_of_fold.tsv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=['id','group','label','p_parallel'],delimiter='\t')
            writer.writeheader();writer.writerows(report['out_of_fold'])
    return model,report


def load_model(path: str | Path):
    """Only load joblib artifacts created by trusted sources (pickle security)."""
    path=Path(path)
    if path.is_dir():path=path/'coconut_model.joblib'
    return joblib.load(path)


def evaluate_model(model, records: list[Dimer]):
    y=[d.label for d in records]
    if any(v not in (-1,1) for v in y):raise ValueError('External test must be labeled')
    return compute_metrics(y,predict_proba_parallel(model,records))


def check_external_overlap(model_path: str|Path, records: list[Dimer]) -> dict:
    """Compare independent test IDs/groups against the model training manifest."""
    model_path=Path(model_path)
    manifest=(model_path if model_path.is_dir() else model_path.parent)/'training_index.tsv'
    if not manifest.exists():
        return {'manifest_found':False,'same_ids':[], 'same_groups':[]}
    with manifest.open(newline='') as f:
        prior=list(csv.DictReader(f,delimiter='\t'))
    train_ids={r['id'] for r in prior}
    train_groups={r['group'] for r in prior}
    # If training uses sequence-cluster group names, still catch accidental
    # overlap of ORIGINAL PDB structures with a plain held-out TSV.
    train_pdbs={r.get('original_pdb') or r['id'].split('_')[0] for r in prior}
    same_groups={d.pdb_group for d in records if d.pdb_group in train_groups}
    same_groups|={d.id.split('_')[0] for d in records
                  if d.id.split('_')[0] in train_pdbs}
    return {'manifest_found':True,
            'same_ids':sorted({d.id for d in records if d.id in train_ids}),
            'same_groups':sorted(same_groups)}
