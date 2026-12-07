"""Manuscript plotting compatibility tests; do not require legacy archive locally."""
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from coconut.manuscript_plots import (
    AA, read_legacy_pair_distribution, legacy_density_values,
    make_manuscript_figures,
)


def test_original_heatmap_amino_acid_order():
    lines=[]
    for i,a in enumerate(AA):
        for j,b in enumerate(AA):
            lines.append(f'{a} {b} {(i*20+j+1)/1000.0}')
    arr=read_legacy_pair_distribution(('\n'.join(lines)).encode())
    assert arr.shape==(20,20)
    assert arr[0,0]==(19*20+1)/1000
    assert arr[-1,-1]==20/1000


def test_original_ads_scoring_uses_branching_constants_and_deduplication():
    # gadega => core residues at indices 1,2,5.
    sample=b'1_0\tALAKEL\tALAKEL\tgadega\tgadega\n1_1\tALAKEL\tALAKEL\tgadega\tgadega\n'
    got=legacy_density_values(sample)
    assert len(got)==1
    core=['L','A','L']
    from coconut.manuscript_plots import BRANCH
    sums=np.array([2*BRANCH[a] for a in core])
    assert np.isclose(got[0],sums[1]-(sums[0]+sums[2])/2)


def test_copy_only_from_explicit_archive_paths(tmp_path):
    source=tmp_path/'source.zip'
    original=b'%PDF-1.4\nexact-original\n'
    with ZipFile(source,'w') as z:
        z.writestr('COCONUT/coconut/src/Models/Plots/Residue_pair_aa.pdf',original)
        z.writestr('COCONUT/coconut/other/secrets.txt','do not extract')
    output=tmp_path/'figures'
    report=make_manuscript_figures(source,output,originals_only=True)
    assert report['archived_originals_n']==1
    assert (output/'archived_originals/plots/Residue_pair_aa.pdf').read_bytes()==original
    assert not (output/'archived_originals/other/secrets.txt').exists()
    assert (output/'provenance.json').exists()
