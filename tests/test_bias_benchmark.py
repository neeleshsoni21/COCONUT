"""Small, deterministic tests for sequence-bias comparison."""
from pathlib import Path
import csv
import numpy as np
from coconut.data import read_ccplus
from coconut.bias_benchmark import (
    BasicSequenceDescriptors, inverse_stratum_weights, run_bias_benchmark, stratum
)

ROOT=Path(__file__).resolve().parents[1]


def test_descriptors_are_label_independent_and_finite():
    rows=read_ccplus(ROOT/'data/ccplus_legacy')
    pair=rows[:2]
    v=BasicSequenceDescriptors().fit_transform(pair)
    assert v.shape==(2,50)
    assert np.isfinite(v).all()
    assert v[0,2]==float(pair[0].seq1==pair[0].seq2)


def test_stratum_weights_equalize_four_cells():
    rows=read_ccplus(ROOT/'data/ccplus_legacy')
    by={}
    for row in rows:
        by.setdefault(stratum(row),[]).append(row)
    assert len(by)==4
    subset=by['P_identical'][:4]+by['P_different'][:7]+by['AP_identical'][:2]+by['AP_different'][:10]
    weights=inverse_stratum_weights(subset)
    totals=[sum(w for d,w in zip(subset,weights) if stratum(d)==name) for name in by]
    assert np.allclose(totals, np.mean(totals))
    assert abs(float(weights.mean())-1)<1e-10


def test_shared_folds_group_and_artifacts(tmp_path):
    rows=read_ccplus(ROOT/'data/ccplus_legacy')
    p=[r for r in rows if r.label==1][:18]
    a=[r for r in rows if r.label==-1][:18]
    records=p+a
    report=run_bias_benchmark(records,tmp_path,folds=2,trees=3,jobs=1,
                              bootstrap=20)
    assert len(report['models'])==3
    assert report['dataset_size']==36
    assert (tmp_path/'error_transitions.tsv').exists()
    assert (tmp_path/'subgroup_metrics.tsv').exists()
    assert (tmp_path/'bias_benchmark_report.json').exists()
    fold_rows=list(csv.DictReader((tmp_path/'fold_assignments.tsv').open(),delimiter='\t'))
    for fold in ('1','2'):
        tr={r['validation_group'] for r in fold_rows if r['fold']!=fold}
        te={r['validation_group'] for r in fold_rows if r['fold']==fold}
        assert not tr.intersection(te)
    report_2=run_bias_benchmark(records,tmp_path/'reused',folds=2,trees=3,jobs=1,
                     fold_assignments=tmp_path/'fold_assignments.tsv',bootstrap=0)
    assert report_2['models']['rf_full']['overall']==report['models']['rf_full']['overall']
