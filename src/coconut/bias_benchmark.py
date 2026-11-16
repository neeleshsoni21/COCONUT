"""Controlled orientation x identical-strands bias benchmark for COCONUT.

Runs three prespecified models using identical, sequence-cluster-disjoint folds:
- logistic on simple, non-label-derived sequence/heptad composition descriptors
- 100-tree unweighted RF on current fitted COCONUT features
- the same RF, with fold-local weights equalizing the four label/equality strata

All learned feature statistics and sample weights are fitted from training folds
only. This is an internal exploratory CV experiment, not external validation.
"""
from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path
from typing import Sequence

import numpy as np
import sklearn
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .ablation import make_ablation_pipeline
from .data import AA, Dimer
from .similarity import cluster_dimers
from .training import compute_metrics, predict_proba_parallel

MODELS = ('logistic_descriptors', 'rf_full', 'rf_strata_weighted')
AA_ORDER = 'ACDEFGHIKLMNPQRSTVWY'
STRATA = ('P_identical', 'P_different', 'AP_identical', 'AP_different')


def stratum(d: Dimer) -> str:
    if d.label not in (-1, 1):
        raise ValueError(f'Missing orientation label for {d.id}')
    return ('P' if d.label == 1 else 'AP') + ('_identical' if d.seq1 == d.seq2 else '_different')


def inverse_stratum_weights(rows: Sequence[Dimer]) -> np.ndarray:
    """Each observed P/AP x identical/different cell gets equal total weight.

    Calculated only from the training indices of each fold. The overall mean
    is one to minimize changes to other RF behavior. Never drop records.
    """
    categories = [stratum(r) for r in rows]
    counts = Counter(categories)
    k = len(counts)
    if not k:
        raise ValueError('Empty training fold')
    return np.array([len(rows) / (k * counts[s]) for s in categories], dtype=float)


class BasicSequenceDescriptors(BaseEstimator, TransformerMixin):
    """Fixed descriptors; no label, PDB ID, cluster ID or fitted frequencies.

    This is a *covariate* baseline, not COCONUT's physical scoring engine.
    Identical-sequence flag and position-wise equality are kept deliberately
    to test whether the simple similarity signal can explain RF predictions.
    """
    def fit(self, X, y=None):
        self.feature_names_ = (
            ['mean_length', 'absolute_length_difference', 'exact_strand_identity',
             'positionwise_identity', 'hydrophobic_fraction', 'charged_fraction',
             'core_hydrophobic_fraction', 'core_charged_fraction',
             'core_position_fraction', 'core_hydrophobic_difference']
            + [f'mean_aa_{aa}' for aa in AA_ORDER]
            + [f'absolute_composition_difference_{aa}' for aa in AA_ORDER]
        )
        return self

    def transform(self, X):
        vals = []
        hyd = set('AILMFWVY')
        charged = set('DEKRH')
        for d in X:
            n1, n2 = len(d.seq1), len(d.seq2)
            minimum = min(n1, n2)
            same_positions = sum(a == b for a,b in zip(d.seq1, d.seq2))
            seq = d.seq1+d.seq2
            core1 = [a for a,h in zip(d.seq1,d.hep1) if h in 'ad']
            core2 = [a for a,h in zip(d.seq2,d.hep2) if h in 'ad']
            core = core1+core2
            count_core = max(1,len(core))
            fractions1 = [d.seq1.count(aa)/n1 for aa in AA_ORDER]
            fractions2 = [d.seq2.count(aa)/n2 for aa in AA_ORDER]
            hfrac1=sum(a in hyd for a in core1)/max(1,len(core1))
            hfrac2=sum(a in hyd for a in core2)/max(1,len(core2))
            values = [
                (n1+n2)/2.0,abs(n1-n2),float(d.seq1==d.seq2),
                same_positions/max(1,minimum),
                sum(a in hyd for a in seq)/len(seq),
                sum(a in charged for a in seq)/len(seq),
                sum(a in hyd for a in core)/count_core,
                sum(a in charged for a in core)/count_core,
                len(core)/len(seq),abs(hfrac1-hfrac2),
            ]
            values += [(a+b)/2 for a,b in zip(fractions1,fractions2)]
            values += [abs(a-b) for a,b in zip(fractions1,fractions2)]
            vals.append(values)
        return np.asarray(vals, dtype=float).reshape(len(vals), 10+2*len(AA_ORDER))


def make_baseline(seed: int=1) -> Pipeline:
    return Pipeline([
        ('descriptors', BasicSequenceDescriptors()),
        ('scale', StandardScaler()),
        ('classifier', LogisticRegression(max_iter=3000, class_weight='balanced',
                                          random_state=seed)),
    ])


def _get_p_parallel(model, data):
    index = list(model.named_steps['classifier'].classes_).index(1)
    return np.asarray(model.predict_proba(data)[:,index], dtype=float)


def _read_fold_assignments(path: Path, records: list[Dimer], folds: int):
    rows=list(csv.DictReader(path.open(newline=''),delimiter='\t'))
    required={'id','fold','validation_group','label'}
    if not rows or not required.issubset(rows[0]):
        raise ValueError('Fold table needs columns: id, fold, validation_group, label')
    by_id={r['id']:r for r in rows}
    if len(by_id)!=len(rows) or set(by_id)!={d.id for d in records}:
        raise ValueError('Fold assignment IDs must match all input records uniquely')
    folder=np.array([int(by_id[d.id]['fold']) for d in records],dtype=int)
    if set(folder)!=set(range(1,folds+1)):
        raise ValueError('Expected consecutive fold numbers 1 ... folds')
    grouping=np.array([by_id[d.id]['validation_group'] for d in records])
    for d in records:
        if int(by_id[d.id]['label']) != d.label:
            raise ValueError(f'Fold assignment label mismatch for {d.id}')
    return folder, grouping


def _generate_folds(records, folds, seed, identity, coverage, min_aligned):
    clusters=cluster_dimers(records, identity=identity,coverage=coverage,
                            min_aligned=min_aligned)
    y=np.asarray([d.label for d in records])
    groups=np.asarray(clusters.ids)
    splitter=StratifiedGroupKFold(n_splits=folds,shuffle=True,random_state=seed)
    assignment=np.zeros(len(records),dtype=int)
    for fold,(_,test) in enumerate(splitter.split(np.arange(len(records)),y,groups),1):
        assignment[test]=fold
    return assignment,groups,clusters.summary


def _subgroup(rows, labels, predictions):
    output={}
    for category in STRATA:
        indexes=np.array([stratum(d)==category for d in rows])
        total=int(np.sum(indexes))
        if total:
            correct=int(np.sum((predictions[indexes]>=.5)==(labels[indexes]==1)))
            output[category]={'n':total,'correct':correct,'accuracy':correct/total}
        else:
            output[category]={'n':0,'correct':0,'accuracy':None}
    output['P_identical_minus_different_gap']=(
        output['P_identical']['accuracy']-output['P_different']['accuracy']
        if output['P_identical']['n'] and output['P_different']['n'] else None)
    output['AP_different_minus_identical_gap']=(
        output['AP_different']['accuracy']-output['AP_identical']['accuracy']
        if output['AP_identical']['n'] and output['AP_different']['n'] else None)
    return output


def _stats_from_counts(c):
    tn,fp,fn,tp=[c[...,i] for i in range(4)]
    n=tn+fp+fn+tp
    with np.errstate(divide='ignore',invalid='ignore'):
        accuracy=np.divide(tp+tn,n,where=n>0,out=np.full_like(n,np.nan,dtype=float))
        bal=.5*(tp/(tp+fn)+tn/(tn+fp))
        denom=np.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
        mcc=np.divide(tp*tn-fp*fn,denom,where=denom>0,out=np.zeros_like(n,dtype=float))
    return {'accuracy':accuracy,'balanced_accuracy':bal,'mcc':mcc}


def _cluster_bootstrap(records, groups, y, prediction_dict, *, replicates=1500, seed=1):
    """Paired group resampling for OOF differences; exploratory intervals only."""
    if replicates<=0:return {}
    unique, group_i=np.unique(groups,return_inverse=True)
    rng=np.random.default_rng(seed+9193)
    choice=rng.integers(0,len(unique),size=(replicates,len(unique)))
    scores={}
    for model,probs in prediction_dict.items():
        pred=probs>=.5
        cells=(y==1).astype(int)*2+pred.astype(int)
        counts=np.zeros((len(unique),4),dtype=float)
        np.add.at(counts,(group_i,cells),1)
        sample=counts[choice].sum(axis=1)
        scores[model]=_stats_from_counts(sample)
        good=(pred==(y==1)).astype(float)
        for cat in STRATA:
            mask=np.asarray([stratum(d)==cat for d in records])
            group_n=np.bincount(group_i,weights=mask.astype(float),minlength=len(unique))
            group_good=np.bincount(group_i,weights=good*mask,minlength=len(unique))
            sample_n=group_n[choice].sum(axis=1)
            sample_good=group_good[choice].sum(axis=1)
            scores[model][cat]=np.divide(sample_good,sample_n,
                             where=sample_n>0,out=np.full(len(choice),np.nan))
    pairs=(('rf_strata_weighted','rf_full'),('rf_full','logistic_descriptors'),
           ('rf_strata_weighted','logistic_descriptors'))
    output={}
    for candidate,base in pairs:
        output[f'{candidate}_minus_{base}']={}
        for metric in ('accuracy','balanced_accuracy','mcc',*STRATA):
            dif=scores[candidate][metric]-scores[base][metric]
            dif=dif[np.isfinite(dif)]
            ci=np.quantile(dif,[.025,.5,.975]) if len(dif) else [np.nan]*3
            output[f'{candidate}_minus_{base}'][metric]={
                'median':float(ci[1]),'ci95':[float(ci[0]),float(ci[2])],
                'n_finite_replicates':int(len(dif))}
    return output


def run_bias_benchmark(records: list[Dimer], output_dir: str|Path, *,
                       fold_assignments: str|Path|None=None, folds: int=5,
                       seed: int=1,trees: int=100,jobs: int=2,
                       identity: float=.70,coverage: float=.80,min_aligned: int=11,
                       bootstrap: int=1500) -> dict:
    if len(records)<folds*2 or folds<2:
        raise ValueError('Not enough dimers for requested folds')
    if len({d.id for d in records})!=len(records):
        raise ValueError('Dimer IDs must be unique')
    if any(d.label not in (-1,1) for d in records):
        raise ValueError('All records must have orientation labels')
    out=Path(output_dir);out.mkdir(parents=True,exist_ok=True)
    y=np.array([d.label for d in records],dtype=int)
    if fold_assignments is not None:
        assignments,groups=_read_fold_assignments(Path(fold_assignments),records,folds)
        cluster_meta={'mode':'provided fold assignments','file':str(fold_assignments)}
    else:
        assignments,groups,cluster_meta=_generate_folds(
            records,folds,seed,identity,coverage,min_aligned)
    for fold in range(1,folds+1):
        train=np.flatnonzero(assignments!=fold)
        test=np.flatnonzero(assignments==fold)
        if not len(test) or set(y[train])!={-1,1} or set(y[test])!={-1,1}:
            raise ValueError(f'Fold {fold} lacks adequate examples')
        if set(groups[train]) & set(groups[test]):
            raise ValueError(f'Fold {fold} shares sequence groups across train/test')
    with (out/'fold_assignments.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t')
        w.writerow(['id','pdb_group','validation_group','label','fold'])
        for d,grp,fold in zip(records,groups,assignments):
            w.writerow([d.id,d.id.split('_')[0],grp,d.label,int(fold)])

    probs={name:np.full(len(records),np.nan) for name in MODELS}
    fold_info=[]
    for fold in range(1,folds+1):
        train=np.flatnonzero(assignments!=fold)
        test=np.flatnonzero(assignments==fold)
        xtrain=[records[i] for i in train]
        xtest=[records[i] for i in test]
        str_counts=Counter(stratum(r) for r in xtrain)
        weights=inverse_stratum_weights(xtrain)
        fold_info.append({'fold':fold,'train_n':len(train),'test_n':len(test),
                          'train_strata':dict(str_counts),
                          'train_weight_sum_by_stratum':{
                              s:float(sum(w for r,w in zip(xtrain,weights) if stratum(r)==s))
                              for s in STRATA}})
        for name in MODELS:
            if name=='logistic_descriptors':
                model=make_baseline(seed=seed)
                model.fit(xtrain,y[train])
            else:
                model=make_ablation_pipeline('full',trees=trees,seed=seed,jobs=jobs)
                fit_kwargs=({'classifier__sample_weight':weights}
                            if name=='rf_strata_weighted' else {})
                model.fit(xtrain,y[train],**fit_kwargs)
            probs[name][test]=_get_p_parallel(model,xtest)
        print(f'  Fold {fold}/{folds} complete: {len(test)} held-out dimers',flush=True)
    if any(not np.isfinite(p).all() for p in probs.values()):
        raise AssertionError('Missing OOF predictions')

    metrics={name:{'overall':compute_metrics(y,p),
                   'subgroups':_subgroup(records,y,p),
                   'per_fold':[compute_metrics(y[assignments==i],p[assignments==i])
                               for i in range(1,folds+1)]} for name,p in probs.items()}
    with (out/'out_of_fold_predictions.tsv').open('w',newline='') as f:
        fields=['id','pdb_group','sequence_group','fold','label','stratum',
                'length','identical_strands']+[f'{name}_p_parallel' for name in MODELS]+[
                f'{name}_predicted_label' for name in MODELS]
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t');writer.writeheader()
        for i,d in enumerate(records):
            row={'id':d.id,'pdb_group':d.id.split('_')[0],'sequence_group':groups[i],
                 'fold':int(assignments[i]),'label':d.label,'stratum':stratum(d),
                 'length':len(d.seq1),'identical_strands':int(d.seq1==d.seq2)}
            row.update({f'{name}_p_parallel':f'{probs[name][i]:.8f}' for name in MODELS})
            row.update({f'{name}_predicted_label':int(1 if probs[name][i]>=.5 else -1)
                        for name in MODELS})
            writer.writerow(row)
    with (out/'subgroup_metrics.tsv').open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(['model','subgroup','n','correct','accuracy'])
        for model in MODELS:
            for subgroup in STRATA:
                val=metrics[model]['subgroups'][subgroup]
                writer.writerow([model,subgroup,val['n'],val['correct'],val['accuracy']])
    with (out/'error_transitions.tsv').open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(['id','stratum','rf_full_correct','rf_strata_weighted_correct',
                         'logistic_descriptors_correct','rf_full_p_parallel','weighted_p_parallel'])
        for i,d in enumerate(records):
            ok={name:int((probs[name][i]>=.5)==(y[i]==1)) for name in MODELS}
            if len(set(ok.values()))==1:continue
            writer.writerow([d.id,stratum(d),ok['rf_full'],ok['rf_strata_weighted'],
                             ok['logistic_descriptors'],f'{probs["rf_full"][i]:.5f}',
                             f'{probs["rf_strata_weighted"][i]:.5f}'])
    bootstrap_report=_cluster_bootstrap(records,groups,y,probs,
                                         replicates=bootstrap,seed=seed)
    report={
        'protocol':'identical fixed, sequence-group-disjoint CV folds; all preprocessing and weights training-fold only',
        'dataset_size':len(records),'n_clusters':len(set(groups)),
        'class_counts':dict(Counter(map(str,y))),
        'stratum_counts':dict(Counter(stratum(d) for d in records)),
        'folds':folds,'trees':trees,'seed':seed,'jobs':jobs,
        'cluster_definition':cluster_meta,'folds_detail':fold_info,
        'models':metrics,'paired_cluster_bootstrap':bootstrap_report,
        'bootstrap_replicates':bootstrap,'library_versions':{
            'scikit_learn':sklearn.__version__,'numpy':np.__version__},
        'caveats':[
            'Exploratory 938-dimer internal CV; the 211-dimer holdout was not used.',
            'Identical means exactly equal extracted strands, not a confirmed biological homodimer.',
            '70% ungapped clustering does not establish full protein-family independence.',
            'Structural heptad annotations/registers are supplied; not blind inference.',
            'Inverse-stratum weights rebalance within each training fold, not the test distribution.',
            'Uncalibrated RF probabilities; bootstrap intervals are exploratory paired comparisons.',
            'Choosing a method based on these results requires a future fully independent test.'
        ]}
    (out/'bias_benchmark_report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report
