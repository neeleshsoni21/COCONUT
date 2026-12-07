"""Reproducibility, seed-completeness, and held-out-fold invariants."""
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
from coconut.data import Dimer, read_ccplus
from coconut.similarity import cluster_dimers, overlaps_at_identity, holdout_cluster_audit
from coconut.ablation import run_ablation,VARIANTS

ROOT=Path(__file__).resolve().parents[1]


def dimer(id, seq, label=1, group=None):
    h=('abcdefg'*20)[:len(seq)]
    return Dimer(id,seq,h,seq,h,label,group)


def test_similarity_is_coverage_aware_and_label_free():
    assert overlaps_at_identity('ACDEFGHIKLM','ACDEFGHIKLM',identity=.7,coverage=.8)
    assert not overlaps_at_identity('ACDEFGHIKLM','YYYYYYYYYYY',identity=.7,coverage=.8)
    assert not overlaps_at_identity('ACDEFGHIKLM','ACDEFGHIKLM',min_aligned=12)
    rows=[dimer('1abc_1','ACDEFGHIKLM',1),
          dimer('2xyz_1','ACDEFGHIKLM',-1),
          dimer('2xyz_2','YYYYYYYYYYY',-1),
          dimer('3yyy_1','WWWWWWWWWWW',1)]
    cl=cluster_dimers(rows,identity=.7)
    assert cl.ids[0]==cl.ids[1]==cl.ids[2]  # via any strand & identical PDB
    assert cl.ids[3]!=cl.ids[0]
    audit=holdout_cluster_audit(rows[:1],rows[1:],identity=.7)
    assert audit['holdout_dimers_linked_to_training']==2


def test_sequence_groups_keep_original_pdb_and_supplied_groups():
    rows=[dimer('1abc_1','AAAAAAAAAAA',group='one'),
          dimer('1ABC_2','EEEEEEEEEEE',group='two'),
          dimer('2xyz_1','KKKKKKKKKKK',group='two'),
          dimer('3xyz_1','LLLLLLLLLLL',group='three')]
    clusters=cluster_dimers(rows)
    assert clusters.ids[0]==clusters.ids[1]==clusters.ids[2]
    assert clusters.ids[3]!=clusters.ids[0]


def test_ablation_identical_folds_and_artifacts(tmp_path):
    all_rows=read_ccplus(ROOT/'data/ccplus_legacy')
    records=[d for d in all_rows if d.label==1][:18]+[d for d in all_rows if d.label==-1][:18]
    report=run_ablation(records,tmp_path,group_by='sequence',folds=2,
                       trees=5,jobs=1,variants=('full','no_ads_kde','register_only'),
                       bootstrap_replicates=20)
    assert report['sequence_clustering']['n_dimers']==36
    assert set(report['variants'])=={'full','no_ads_kde','register_only'}
    assert report['paired_bootstrap']['register_only']['mcc']
    rows=list(csv.DictReader((tmp_path/'ablation_out_of_fold.tsv').open(),delimiter='\t'))
    by_id=defaultdict(set)
    for row in rows:
        by_id[row['id']].add(row['fold'])
    assert len(by_id)==36 and all(len(x)==1 for x in by_id.values())
    assignment=list(csv.DictReader((tmp_path/'fold_assignments.tsv').open(),delimiter='\t'))
    for fold in ('1','2'):
        test={r['validation_group'] for r in assignment if r['fold']==fold}
        train={r['validation_group'] for r in assignment if r['fold']!=fold}
        assert not (train & test)


def test_no_ads_switch_and_default_features():
    from coconut.features import CoiledCoilFeatures
    all_rows=read_ccplus(ROOT/'data/ccplus_legacy')
    records=[d for d in all_rows if d.label==1][:8]+[d for d in all_rows if d.label==-1][:8]
    labels=[d.label for d in records]
    original=CoiledCoilFeatures(smoothing=.5).fit(records,labels)
    without=CoiledCoilFeatures(smoothing=.5,use_kde_likelihood=False).fit(records,labels)
    a=original.transform(records)
    b=without.transform(records)
    assert a.shape==b.shape==(16,122)
    assert np.array_equal(a[:,2:],b[:,2:])
    assert np.max(np.abs(a[:,:2]-b[:,:2]))>1e-9


def test_ads_pattern_ablation_preserves_standard_orientation_and_frequency_inputs():
    from coconut.ablation import AblationFeatures

    all_rows = read_ccplus(ROOT / 'data/ccplus_legacy')
    records = [d for d in all_rows if d.label == 1][:8] + [d for d in all_rows if d.label == -1][:8]
    standard = AblationFeatures('full').fit(records)
    no_pattern = AblationFeatures('no_ads_pattern').fit(records)
    np.testing.assert_array_equal(standard.transform(records)[:, :114], no_pattern.transform(records))
    assert list(standard.get_feature_names_out()[:114]) == list(no_pattern.get_feature_names_out())


def test_ads_pattern_distinguishes_alternating_and_uniform_core_packing():
    from coconut.features import ads_window_features
    from coconut.data import Dimer

    heptads = 'abcdefgabcdefga'
    phased = ''.join({'a': 'V', 'd': 'G'}.get(position, 'L') for position in heptads)
    uniform = 'L' * len(heptads)
    dimers = [
        Dimer('alternating', phased, heptads, phased, heptads),
        Dimer('uniform', uniform, heptads, uniform, heptads),
    ]
    counts = ads_window_features(dimers, include_pattern=False)
    patterns = ads_window_features(dimers, include_pattern=True)
    np.testing.assert_array_equal(patterns[:, :4], counts)
    np.testing.assert_array_equal(counts[:, 2:], [[2, 1], [2, 1]])
    np.testing.assert_array_equal(patterns[:, 6:], [[6., 6.], [0., 0.]])
