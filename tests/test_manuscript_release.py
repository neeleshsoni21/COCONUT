"""Tests for the two explicitly separated scientific validation protocols."""
from dataclasses import replace
from pathlib import Path
import hashlib
import json
import numpy as np
import pytest
from coconut.data import read_ccplus
from coconut.features import CoiledCoilFeatures
from coconut.manuscript import archived_features_path, read_legacy_matrix, reproduce_legacy_cv
from coconut import cli

ROOT = Path(__file__).resolve().parents[1]


def test_exact_original_matrix_and_reproduction(tmp_path):
    matrix=archived_features_path()
    provenance = matrix.parent / 'PROVENANCE.json'
    if not matrix.is_file() or not provenance.is_file():
        pytest.skip('Optional historical feature matrix and provenance not included in source repository')
    original=json.loads(provenance.read_text())
    assert hashlib.sha256(matrix.read_bytes()).hexdigest()==original['feature_matrix']['sha256']
    X,y,ids=read_legacy_matrix(matrix)
    assert X.shape == (1149,114)
    assert sum(y==1)==252 and sum(y==-1)==897
    assert len(ids)==len(set(ids))
    r=reproduce_legacy_cv(out=tmp_path,folds=[2],jobs=1)
    assert r['leakage_free'] is False
    assert abs(r['folds']['2']['mean_fold_mcc']-0.8720729772228171)<1e-6
    assert (tmp_path/'legacy_2_fold_out_of_fold.tsv').exists()


def test_default_dataset_loader_is_label_neutral():
    path=ROOT/'data/ccplus_legacy'
    neutral=cli._dataset(path)
    expected=read_ccplus(path)
    assert [(d.seq1,d.seq2) for d in expected] == [(d.seq1,d.seq2) for d in read_ccplus(path,legacy_trim=False)]
    historical=read_ccplus(path, legacy_trim=True)
    assert len(neutral)==len(expected)==len(historical)==1149
    assert [(d.seq1,d.seq2) for d in neutral]==[(d.seq1,d.seq2) for d in expected]
    assert sum((d.seq1,d.seq2)!=(h.seq1,h.seq2) for d,h in zip(neutral,historical))==366


def test_label_is_not_used_at_transform_time():
    seq=read_ccplus(ROOT/'data/ccplus_legacy',legacy_trim=False)
    ds=[d for d in seq if d.label==1][:8]+[d for d in seq if d.label==-1][:8]
    tr=CoiledCoilFeatures().fit(ds,[d.label for d in ds])
    exemplar=ds[0]
    feature_positive=tr.transform([exemplar])
    feature_negative=tr.transform([replace(exemplar,label=-1)])
    assert np.allclose(feature_positive,feature_negative)


def test_prepare_provenance_and_safe_tsv_guard(tmp_path):
    from coconut.cli import main
    import pytest
    raw=ROOT/'data/ccplus_legacy'
    target=tmp_path/'prepared.tsv'
    main(['prepare','--input',str(raw),'--out',str(target),'--legacy-trim'])
    manifest=target.with_name(target.name+'.provenance.json')
    assert json.loads(manifest.read_text())['label_dependent_trimming'] is True
    with pytest.raises(SystemExit) as err:
        main(['train','--data',str(target),'--out',str(tmp_path/'model'), '--no-cv', '--trees','5'])

    assert err.value.code == 2
