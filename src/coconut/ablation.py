"""Paired, fold-local feature-ablation experiments with sequence-similarity groups.

All candidate feature variants use identical train/test indices and RF settings.
"""
from __future__ import annotations
import csv
from dataclasses import replace
import json
from pathlib import Path
from collections import Counter
import numpy as np
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.pipeline import Pipeline
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from .data import Dimer
from .features import ADS_WINDOW_NAMES, CoiledCoilFeatures, ads_window_features, hex_pairs, core_pairs
from .similarity import cluster_dimers
from .training import compute_metrics, predict_proba_parallel

VARIANTS=(
    'full',               # standard model
    'no_ads_kde',         # retain packing features and omit the KDE term in the orientation scores
    'pair_frequencies',   # only 112 heptad-dependent frequency features
    'likelihood_only',    # original 2 posterior-like orientation scores (frequency + KDE)
    'ads_kde_only',       # mean KDE log-density, two orientations; not a full ADS energy
    'register_only',      # negative control: heptad match counts, no AA information
)
ABLATION_VARIANTS = (*VARIANTS, 'split_ads_kde', 'ads_window_counts', 'no_ads_pattern')


class AblationFeatures(BaseEstimator,TransformerMixin):
    def __init__(self, variant: str='full', slots: int=28, smoothing: float=.5):
        self.variant=variant;self.slots=slots;self.smoothing=smoothing
    def fit(self,X,y=None):
        if self.variant not in ABLATION_VARIANTS:
            raise ValueError(f'Invalid variant {self.variant}')
        if self.variant!='register_only':
            self.inner_=CoiledCoilFeatures(slots=self.slots,smoothing=self.smoothing,
                use_kde_likelihood=self.variant != 'no_ads_kde',
                pool_antiparallel_ads=self.variant != 'split_ads_kde',
                include_ads_pattern=self.variant in ('full', 'split_ads_kde', 'no_ads_kde'))
            self.inner_.fit(X,y)
        return self
    def transform(self,X):
        items=list(X)
        if self.variant=='register_only':
            out=[]
            for d in items:
                denom=max(1,len(d.seq1))
                out.append([len(hex_pairs(d,1))/denom,
                            len(hex_pairs(d,-1))/denom,
                            sum(1 for _ in core_pairs(d,1))/denom,
                            sum(1 for _ in core_pairs(d,-1))/denom])
            return np.asarray(out,dtype=float).reshape(-1,4)
        if self.variant == 'ads_kde_only':
            result=[]
            for d in items:
                pair=[]
                for orientation in (-1,1):
                    hs=hex_pairs(d,orientation)
                    values=[]
                    for h in hs:
                        model=self.inner_.kde_[(orientation,h.kind)]
                        if model is not None:
                            values.append(float(model.score_samples([[h.density]])[0]))
                    pair.append(float(np.mean(values)) if values else -25.)
                result.append(pair)
            return np.asarray(result,dtype=float).reshape(-1,2)
        full=self.inner_.transform(items)
        if self.variant=='pair_frequencies':return full[:,2:]
        if self.variant=='likelihood_only':return full[:,:2]
        if self.variant == 'ads_window_counts':
            extra = ads_window_features(items, include_pattern=False)
            return np.column_stack((full, extra))
        return full

    def get_feature_names_out(self, input_features=None):
        ads_names = ['ADS_AP', 'ADS_P']
        if self.variant == 'ads_kde_only':
            return np.asarray(ads_names, dtype=object)
        if self.variant == 'register_only':
            return np.asarray(['hex_count_P', 'hex_count_AP', 'core_count_P', 'core_count_AP'], dtype=object)
        names = self.inner_.get_feature_names_out()
        if self.variant == 'pair_frequencies':
            return names[2:]
        if self.variant == 'likelihood_only':
            return names[:2]
        if self.variant == 'ads_window_counts':
            return np.concatenate((names, ADS_WINDOW_NAMES))
        return names


def make_ablation_pipeline(variant: str, *, trees: int=100, seed: int=1,
                           slots: int=28,smoothing: float=.5,jobs: int=-1):
    return Pipeline([
        ('features',AblationFeatures(variant,slots,smoothing)),
        ('classifier',RandomForestClassifier(n_estimators=trees,
                criterion='entropy',bootstrap=True,random_state=seed,n_jobs=jobs))])


def run_ablation(records: list[Dimer], output_dir: str|Path, *,
                 group_by: str='sequence',identity: float=.70,coverage: float=.80,
                 min_aligned: int=11,folds: int=5,trees: int=100,
                 seed: int=1,jobs: int=-1,variants: tuple[str,...]=VARIANTS,
                 bootstrap_replicates: int=500) -> dict:
    """Shared folds; fitted features isolated within each training fold."""
    if group_by not in ('sequence','pdb','none'):raise ValueError('Unknown group_by')
    if folds<2:raise ValueError('Need at least two folds')
    if len({d.id for d in records})!=len(records):
        raise ValueError('Each record needs a unique id')
    y=np.asarray([d.label for d in records],dtype=int)
    if set(y)!={-1,1}:raise ValueError('Need both orientation classes')
    for variant in variants:
        if variant not in ABLATION_VARIANTS:raise ValueError(f'Unknown variant {variant}')
    output=Path(output_dir);output.mkdir(parents=True,exist_ok=True)
    if group_by=='sequence':
        clusters=cluster_dimers(records,identity=identity,
                coverage=coverage,min_aligned=min_aligned)
        grouping=clusters.ids
        cl_summary=clusters.summary
    else:
        grouping=[d.pdb_group if group_by=='pdb' else d.id for d in records]
        cl_summary=None
    if len(set(grouping))<folds:raise ValueError('Fewer groups than folds')
    groups=np.asarray(grouping)
    cv=(StratifiedKFold(n_splits=folds,shuffle=True,random_state=seed)
        if group_by=='none' else
        StratifiedGroupKFold(n_splits=folds,shuffle=True,random_state=seed))
    idx=np.arange(len(records))
    splits=list(cv.split(idx,y) if group_by=='none' else cv.split(idx,y,groups))
    # Strong audit: all variants get exactly the same memberships and no overlapping groups.
    fold_for_id={}; fold_diagnostics=[]
    for fold,(tr,te) in enumerate(splits,1):
        if len(set(y[tr]))!=2 or len(set(y[te]))!=2:
            raise ValueError(f'Fold {fold} lacks a class; change grouping/seed/folds')
        if set(groups[tr]) & set(groups[te]):
            raise AssertionError(f'Group leakage in fold {fold}')
        for t in te:fold_for_id[records[t].id]=fold
        fold_diagnostics.append({'fold':fold,'train_n':len(tr),'test_n':len(te),
            'test_parallel':int(np.sum(y[te]==1)),
            'test_antiparallel':int(np.sum(y[te]==-1)),
            'test_unique_groups':len(set(groups[te]))})
    with (output/'fold_assignments.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['id','pdb_group','validation_group','label','fold'])
        for i,d in enumerate(records):
            w.writerow([d.id,d.id.split('_')[0],grouping[i],d.label,fold_for_id[d.id]])
    oof_rows=[]; variant_metrics={}; variant_probabilities={}
    for variant in variants:
        probabilities=np.full(len(records),np.nan)
        per_fold=[]
        for fold,(tr,te) in enumerate(splits,1):
            fitted=make_ablation_pipeline(variant,trees=trees,seed=seed,jobs=jobs)
            fitted.fit([records[j] for j in tr],y[tr])
            predictions=predict_proba_parallel(fitted,[records[j] for j in te])
            probabilities[te]=predictions
            summary=compute_metrics(y[te],predictions)
            summary['fold']=fold
            per_fold.append(summary)
        if np.isnan(probabilities).any():raise AssertionError('Missing OOF prediction')
        variant_probabilities[variant]=probabilities.copy()
        variant_metrics[variant]={'overall':compute_metrics(y,probabilities),
                                  'per_fold':per_fold}
        for i,d in enumerate(records):
            oof_rows.append({'variant':variant,'id':d.id,'group':grouping[i],
                    'fold':fold_for_id[d.id],'label':d.label,
                    'p_parallel':round(float(probabilities[i]),8),
                    'predicted_label':1 if probabilities[i]>=.5 else -1})
    with (output/'ablation_out_of_fold.tsv').open('w',newline='') as f:
        names=['variant','id','group','fold','label','p_parallel','predicted_label']
        w=csv.DictWriter(f,fieldnames=names,delimiter='\t');w.writeheader();w.writerows(oof_rows)
    # Exploratory paired cluster-bootstrap uncertainty. Work with a per-group
    # confusion-count matrix and vectorized aggregation, not thousands of slow
    # sklearn metric calls on duplicated rows.
    paired_bootstrap={}
    if bootstrap_replicates>0 and len(variants)>1:
        rng=np.random.default_rng(seed+5001)
        keys=sorted(set(groups))
        group_indexes=[np.flatnonzero(groups==key) for key in keys]
        choices=rng.integers(0,len(keys),size=(bootstrap_replicates,len(keys)))
        baseline='full' if 'full' in variant_probabilities else variants[0]
        per_variant={}
        for variant,probs in variant_probabilities.items():
            pred=probs>=.5
            cells=(y==1).astype(int)*2 + pred.astype(int)
            counts=np.asarray([np.bincount(cells[index],minlength=4)
                               for index in group_indexes],dtype=np.float64)
            sampled=counts[choices].sum(axis=1)
            tn,fp,fn,tp=[sampled[:,i] for i in range(4)]
            with np.errstate(divide='ignore',invalid='ignore'):
                bal=.5*(tp/(tp+fn)+tn/(tn+fp))
                denom=np.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
                mcc=np.divide(tp*tn-fp*fn,denom,
                              out=np.zeros_like(tp),where=denom>0)
            per_variant[variant]={'balanced_accuracy':bal,'mcc':mcc}
        for variant in variant_probabilities:
            if variant==baseline:continue
            paired_bootstrap[variant]={}
            for name in ('balanced_accuracy','mcc'):
                delta=per_variant[baseline][name]-per_variant[variant][name]
                delta=delta[np.isfinite(delta)]
                interval=np.quantile(delta,[.025,.50,.975]) if len(delta) else [float('nan')]*3
                paired_bootstrap[variant][name]={
                    'observed_full_minus_variant':
                       variant_metrics[baseline]['overall'][name]-variant_metrics[variant]['overall'][name],
                    'cluster_bootstrap_ci95':[float(interval[0]),float(interval[2])],
                    'bootstrap_median':float(interval[1])}
    bootstrap_note=('Cluster-resampled paired uncertainty of out-of-fold metric DIFFERENCES, '
        'not a formal hypothesis test or independent external validation.')
    report={'protocol':'train-fold-only feature fitting, shared test folds, fixed RF hyperparameters',
        'dataset_size':len(records),'class_counts':dict(Counter(map(str,y))),
        'groups':group_by,'seed':seed,'folds':folds,'trees':trees,
        'sequence_clustering':cl_summary,
        'fold_diagnostics':fold_diagnostics,'variants':variant_metrics,
        'paired_bootstrap':paired_bootstrap,
        'paired_bootstrap_replicates':bootstrap_replicates,
        'paired_bootstrap_note':bootstrap_note,
        'caveats':[
          'The 70%-identity default addresses close ungapped similarity only; it does not guarantee 35%-identity homology independence.',
          'Register-only is a control for annotation-derived signal.',
          'Ablation results identify predictive signal, not causal biophysical importance.',
          'All data retain structurally annotated heptad registers; this is not blind-register prediction.',
        ]}
    (output/'ablation_report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
