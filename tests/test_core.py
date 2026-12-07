from collections import Counter
from pathlib import Path
import numpy as np
import pytest
from coconut.data import Dimer,read_ccplus,is_contiguous
from coconut.features import hex_pairs,CoiledCoilFeatures
from coconut.training import make_pipeline,cross_validate,compute_metrics
from coconut.inference import predict_pair,load_pcoil,pcoil_windows,scan_alignments
from coconut.geometry import CoiledCoilParameters,build_ca_model,write_ca_pdb

ROOT=Path(__file__).resolve().parents[1]


def test_ccplus_dataset_counts():
    rows=read_ccplus(ROOT/'data/ccplus_legacy')
    assert len(rows)==1149
    assert Counter(d.label for d in rows)=={-1:897,1:252}
    assert sum(len(hex_pairs(d,1)) for d in rows if d.label==1)==1626
    assert sum(len(hex_pairs(d,-1)) for d in rows if d.label==-1)==3680


def test_heptad_and_validation():
    assert is_contiguous('abcdefgabcdef')
    assert not is_contiguous('abadefg')
    with pytest.raises(ValueError):Dimer('x','ACD','abc','ACL','aa')


def test_grouped_importance_shuffles_related_columns_together():
    from coconut.interpretation import _grouped_permutation_importance

    ap = np.linspace(0.1, 0.9, 8)
    X = np.column_stack((ap, 1 - ap, ap, ap, ap, 2 * ap))
    names = np.array(['likelihood_AP', 'likelihood_P', 'P_a_0', 'P_d_0', 'AP_a_0', 'AP_d_0'])
    y = np.where(ap >= 0.5, -1, 1)

    class Classifier:
        def predict(self, inputs):
            np.testing.assert_allclose(inputs[:, 0] + inputs[:, 1], 1)
            np.testing.assert_allclose(inputs[:, 4] * 2, inputs[:, 5])
            return np.where(inputs[:, 0] >= 0.5, -1, 1)

    rows = _grouped_permutation_importance(
        Classifier(), X, y, names, include_ads=True, repeats=5, seed=1, n_jobs=1,
    )
    assert rows[0]['feature'].startswith('Combined orientation scores')
    assert rows[0]['balanced_accuracy_drop_mean'] > 0
    assert sorted(row['n_columns'] for row in rows) == [1, 1, 2, 2]
    assert all(row['balanced_accuracy_drop_mean'] == 0 for row in rows[1:])


def test_feature_training_is_local():
    rows=read_ccplus(ROOT/'data/ccplus_legacy')
    subset=[d for d in rows if d.label==1][:16]+[d for d in rows if d.label==-1][:16]
    y=[d.label for d in subset]
    features=CoiledCoilFeatures().fit(subset,y)
    X=features.transform(subset)
    assert X.shape==(32,122)
    assert np.isfinite(X).all()
    assert np.allclose(X[:,:2].sum(axis=1),1.0)
    assert features.training_stats_['dimers']==32
    fresh=CoiledCoilFeatures().fit(subset[:8]+subset[16:24],[1]*8+[-1]*8)
    assert fresh.training_stats_['dimers']==16
    assert fresh.frequencies_['aa']!=features.frequencies_['aa']


def test_training_and_group_cv():
    rows=read_ccplus(ROOT/'data/ccplus_legacy')
    subset=[d for d in rows if d.label==1][:22]+[d for d in rows if d.label==-1][:22]
    # PDB-grouped across subset, with new features fit inside each fold
    report=cross_validate(subset,folds=2,trees=5,jobs=1)
    assert len(report['out_of_fold'])==len(subset)
    assert report['group_by']=='pdb'
    assert 0<=report['overall']['accuracy']<=1
    model=make_pipeline(trees=5,jobs=1).fit(subset,[d.label for d in subset])
    result=predict_pair(model,subset[0].seq1,subset[0].hep1,subset[0].seq2,subset[0].hep2)
    assert 0<=result['p_parallel']<=1


def test_paircoil_and_scanning():
    data=load_pcoil(ROOT/'examples/2zta_pcoils.out')
    assert data
    assert pcoil_windows(data,window=18)


def test_paircoil_skips_unannotated_residues_in_windows(tmp_path):
    path=tmp_path/'annotations.out'
    path.write_text(''.join(f'{i} A {heptad} {confidence}\n'
                            for i,(heptad,confidence) in enumerate(
                                zip('abcdefgabcdefgabcdefgabcdefg', [1]*7+[0]+[1]*20),1)))
    assert [w[:2] for w in pcoil_windows(load_pcoil(path),window=18)]==[(11,28)]


def test_mpi_pcoils_reads_each_probability_and_register_column(tmp_path):
    rows = '62 I a 0.842 d 0.040 d 0.251\n88 L d 0.047 d 0.461 d 0.190\n'
    raw = tmp_path / 'problist.out'
    raw.write_text('PCOILS v1.0.1\nInput Matrix : MTIDK\nUsing weights\n'
                   'Input Sequence:\n>1DKG_GrpE\nIL\n\n' + rows)
    table = tmp_path / 'normalized.tsv'
    table.write_text('position residue heptad_14 probability_14 heptad_21 probability_21 '
                     'heptad_28 probability_28\n' + rows)
    expected = {14: [('a', 0.842), ('-', 0.047)],
                21: [('-', 0.040), ('d', 0.461)],
                28: [('d', 0.251), ('-', 0.190)]}
    for window, fields in expected.items():
        annotations = load_pcoil(raw, pcoils_window=window)
        assert annotations == load_pcoil(table, pcoils_window=window)
        assert [(r.index, r.aa) for r in annotations] == [(62, 'I'), (88, 'L')]
        assert [(r.heptad, r.confidence) for r in annotations] == fields
    assert load_pcoil(raw) == load_pcoil(raw, pcoils_window=21)


def test_geometry_writes_ca_only(tmp_path):
    params=CoiledCoilParameters(strands=3,radius_major=6.3)
    seq='LQKDLNDKTEENNRL'
    xyz=build_ca_model([seq]*3,params)
    assert len(xyz)==3
    assert all(x.shape==(len(seq),3) for x in xyz)
    assert all(np.isfinite(x).all() for x in xyz)
    path=tmp_path/'test.pdb'
    write_ca_pdb(path,[seq]*3,xyz)
    lines=path.read_text().splitlines()
    assert len([x for x in lines if x.startswith('ATOM')])==len(seq)*3
    assert {x[12:16].strip() for x in lines if x.startswith('ATOM')}=={'CA'}
    assert lines[-1]=='END'
    from coconut.structure_compare import compare_pdb_ca
    comparison=compare_pdb_ca(path,path)
    assert comparison['n_ca_atoms']==len(seq)*3
    assert comparison['ca_rmsd_angstrom']==pytest.approx(0,abs=1e-8)


def test_original_par_parameter_file():
    param=CoiledCoilParameters.from_legacy_par(ROOT/'examples/standard_cc_trimer.par')
    assert param.strands==3 and param.radius_major==6.3


def test_ca_rmsd_identity_and_rotation():
    from coconut.structure_compare import kabsch_rmsd,compare_pdb_ca
    ref=np.array([[0.,0.,0.],[1.,2.,3.],[2.,-2.,1.],[5.,0.,1.]])
    rot=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
    rmsd,aligned=kabsch_rmsd(ref,ref@rot+np.array([10.,5.,-2.]))
    assert rmsd<1e-8
    assert np.allclose(aligned,ref)


def test_serialized_training_and_overlap_guard(tmp_path):
    from coconut.training import train_model,load_model,check_external_overlap,predict_proba_parallel
    from coconut.data import write_dimers_tsv,read_dimers_tsv
    data=read_ccplus(ROOT/'data/ccplus_legacy')
    subset=[d for d in data if d.label==1][:12]+[d for d in data if d.label==-1][:12]
    model,_=train_model(subset,tmp_path,trees=5,jobs=1,cv=False)
    loaded=load_model(tmp_path)
    assert np.allclose(predict_proba_parallel(model,subset),
                       predict_proba_parallel(loaded,subset))
    assert len(loaded.named_steps['features'].get_feature_names_out()) == 122
    assert (tmp_path/'training_index.tsv').exists()
    assert (tmp_path/'model_metadata.json').exists()
    overlap=check_external_overlap(tmp_path,subset)
    assert len(overlap['same_ids'])==len(subset)
    assert len(overlap['same_groups'])>0
    write_dimers_tsv(subset,tmp_path/'input.tsv')
    newer=read_dimers_tsv(tmp_path/'input.tsv',require_labels=True)
    assert len(newer)==len(subset)


def test_sliding_window_both_orientation_scores():
    from coconut.inference import scan_alignments
    records=read_ccplus(ROOT/'data/ccplus_legacy')
    sample=[d for d in records if d.label==1][:14]+[d for d in records if d.label==-1][:14]
    model=make_pipeline(trees=5,jobs=1).fit(sample,[d.label for d in sample])
    pcoil=load_pcoil(ROOT/'examples/2zta_pcoils.out')
    rows=scan_alignments(model,pcoil,pcoil,window=18,top=1000)
    assert rows
    assert {r['orientation'] for r in rows}=={'parallel','antiparallel'}
    assert all(0<=r['score']<=1 for r in rows)
