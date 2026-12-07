"""Checks for label-neutral training inputs and inference features."""
from dataclasses import replace
from pathlib import Path
import json
import numpy as np
import pytest
from coconut.data import read_ccplus
from coconut.features import CoiledCoilFeatures
from coconut import cli

ROOT = Path(__file__).resolve().parents[1]


def test_label_is_not_used_at_transform_time():
    seq=read_ccplus(ROOT/'data/ccplus_legacy')
    ds=[d for d in seq if d.label==1][:8]+[d for d in seq if d.label==-1][:8]
    tr=CoiledCoilFeatures().fit(ds,[d.label for d in ds])
    exemplar=ds[0]
    feature_positive=tr.transform([exemplar])
    feature_negative=tr.transform([replace(exemplar,label=-1)])
    assert np.allclose(feature_positive,feature_negative)


def test_prepare_provenance_and_safe_tsv_guard(tmp_path):
    raw = ROOT / 'data/ccplus_legacy'
    target = tmp_path / 'prepared.tsv'
    cli.main(['prepare', '--input', str(raw), '--out', str(target)])
    manifest = target.with_suffix('.tsv.provenance.json')
    assert json.loads(manifest.read_text())['label_dependent_trimming'] is False
    assert cli._dataset(target) == read_ccplus(raw)

    manifest.write_text(json.dumps({'label_dependent_trimming': True}))
    copied = tmp_path / 'copied.tsv'
    cli.main(['prepare', '--input', str(target), '--out', str(copied)])
    copied_manifest = copied.with_suffix('.tsv.provenance.json')
    assert json.loads(copied_manifest.read_text())['label_dependent_trimming'] is True
    with pytest.raises(SystemExit) as err:
        cli.main(['train', '--data', str(copied), '--out', str(tmp_path / 'model'), '--no-cv'])

    assert err.value.code == 2
