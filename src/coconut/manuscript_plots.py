"""Recreate figures from the user-supplied original CoconutClass.py settings.

The numerical inputs are read from the user's ORIGINAL v2 archive, not from
modernized/leakage-aware models. For *exact original PDFs*, copy the original
figure artifacts from the archive. Regenerated plots are not bitwise-identical
under different matplotlib/seaborn/SciPy versions.

This is a plotting-only module and does not train models or make predictions.
Copyright of the underlying original data/source remains with the authors.
"""
from __future__ import annotations

from collections import OrderedDict
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"
HEPTAD_PAIRS = ('aa', 'dd', 'ad', 'ag', 'de', 'ae', 'dg', 'ee', 'gg', 'eg')
BRANCH = {'A': 1., 'C':3.5, 'D':3., 'E':2., 'F':3., 'G':0.,
          'H':3., 'I':3.25, 'K':2., 'L':2.5, 'M':2.5, 'N':3.,
          'P':4., 'Q':2., 'R':2., 'S':2., 'T':3., 'V':3., 'W':3., 'Y':3.}
ROOT = 'COCONUT/coconut/'


def _matplotlib():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import SymLogNorm
    from matplotlib.patches import Patch
    # Original CoconutClass.py/train_models.py used Arial, 14-point type.
    # Matplotlib falls back safely if Arial is not installed.
    return plt, SymLogNorm, Patch


def _archive_member(z: ZipFile, relative: str) -> bytes:
    """Only fixed archive paths are accessed, never untrusted extraction paths."""
    key = ROOT + relative
    try:
        return z.read(key)
    except KeyError as exc:
        raise FileNotFoundError(f'Missing original COCONUT v2 source: {key}') from exc


def _save(fig, path: Path):
    plt, _, _ = _matplotlib()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    return str(path)


def read_legacy_pair_distribution(data: bytes):
    """Read original unsmoothed/smoothed probabilities, keeping legacy indices."""
    dist={}
    for lineno, line in enumerate(data.decode('utf-8').splitlines(),1):
        if not line.strip() or line.startswith('#'):
            continue
        tok=line.split()
        if len(tok)!=3:
            raise ValueError(f'Original frequency file line {lineno}: expected 3 fields')
        a,b=tok[:2]
        if a not in AA or b not in AA:
            raise ValueError(f'Invalid amino-acid pair {a},{b}')
        dist[a,b]=float(tok[2])
    if len(dist)!=400:
        raise ValueError(f'Expected all 400 amino acid combinations, got {len(dist)}')
    return np.asarray([[dist[a,b] for b in AA] for a in AA[::-1]],dtype=float)


@contextmanager
def attached_plot_style():
    """CoconutClass.py lines 32-33: Arial, 14 pt.

    Arial is requested first and used when installed (e.g. macOS). DejaVu Sans
    is an explicit fallback for systems that lack Arial; in that case the
    regenerated PDF cannot be pixel-identical to the original.
    """
    import matplotlib.pyplot as plt
    with plt.rc_context({'font.family': 'sans-serif',
                         'font.sans-serif': ['Arial', 'DejaVu Sans'],
                         'font.size': 14}):
        yield


def attached_heatmap_figure(mat, heptad_pair):
    """Direct port of the supplied CoconutClass.plot_pairwise_distributions.

    matplotlib default figure dimensions (6.4 x 4.8 in) are retained, just as
    in the original `fig = plt.figure()` call. We deliberately do not apply
    tight_layout() or alter the colorbar, font, color scale or label strings.
    """
    import seaborn as sns
    plt, SymLogNorm, _ = _matplotlib()
    fig = plt.figure()
    ax = sns.heatmap(mat, cmap='YlGnBu',
                     xticklabels=list(AA), yticklabels=list(AA[::-1]),
                     square=True, cbar=True,
                     norm=SymLogNorm(linthresh=0.0001),
                     cbar_kws={'label': 'Probability'})
    ax.set_xlabel('Residue at Heptad '+heptad_pair[0])
    ax.set_ylabel('Residue at Heptad '+heptad_pair[1])
    return fig


def replot_original_heatmaps(z: ZipFile, out_dir: Path):
    """Regenerate all ten heptad-pair panels from original v2 probabilities.

    Styles are copied from the ATTACHED CoconutClass(1).py, not new defaults.
    """
    plt, _, _ = _matplotlib()
    paths=[]
    with attached_plot_style():
        for pair in HEPTAD_PAIRS:
            mat=read_legacy_pair_distribution(_archive_member(
                z, f'src/Models/Distributions/pairwise_{pair}_residues.out'))
            fig=attached_heatmap_figure(mat,pair)
            paths.append(_save(fig,out_dir/f'Residue_pair_{pair}.pdf'))
    return paths


def legacy_density_values(data: bytes):
    """Port of v2 train_models.read_dodec_pairs + calculate_feature_values.

    The original deduplicated strand-symmetric hex pairs before calculating ADS.
    Only the recognized 6-character heptad patterns are considered.
    """
    unique=OrderedDict()
    valid={('gadega','gadega'):(1,2,5),
           ('degade','degade'):(0,3,4),
           ('gadega','edaged'):(1,2,5),
           ('degade','agedag'):(0,3,4)}
    for line in data.decode('utf-8').splitlines():
        if not line.strip() or line.lstrip().startswith('#'):continue
        cols=line.split('\t')
        if len(cols)<5:continue
        s1,s2,h1,h2=cols[1:5]
        indices=valid.get((h1,h2))
        if indices is None or len(s1)<6 or len(s2)<6:continue
        a=''.join(s1[i] for i in indices);b=''.join(s2[i] for i in indices)
        if any(res not in BRANCH for res in a+b):continue
        k1=s1+'-'+s2;k2=s2+'-'+s1
        if k1 in unique or k2 in unique:continue
        score=np.array([BRANCH[x]+BRANCH[y] for x,y in zip(a,b)])
        unique[k1]=float(score[1]-(score[0]+score[2])/2.0)
    if not unique: raise ValueError('No valid original dodec pairs')
    return np.array(list(unique.values()),dtype=float)


def replot_original_density(z: ZipFile, output: Path):
    """Port of original train_models.get_kerneldensity plotting logic.

    This routine is NOT part of attached CoconutClass(1).py: the attachment
    delegates to Core.train_models.train_kde_models. We use the same archived
    dodec data, sklearn KernelDensity(kernel='gaussian', bandwidth='scott'),
    sorted training positions, fill opacity, and legend labels from that source.
    """
    from sklearn.neighbors import KernelDensity
    plt,_,Patch=_matplotlib()
    arrays={}
    for key in ('AP_ada','AP_dad','P_ada','P_dad'):
        arrays[key]=legacy_density_values(_archive_member(
            z,f'src/Models/dodec_pairs/{key}.out'))
    with attached_plot_style():
        fig,ax=plt.subplots(1,1,figsize=(5,4))
        for name,c in [('AP_ada','blue'),('AP_dad','turquoise'),
                       ('P_ada','olivedrab'),('P_dad','lightsalmon')]:
            arr=np.sort(arrays[name]).reshape(-1,1)
            kde=KernelDensity(kernel='gaussian',bandwidth='scott').fit(arr)
            den=np.exp(kde.score_samples(arr))
            ax.fill(arr[:,0],den,fc=c,alpha=0.4)
            ax.plot(arr[:,0],den,color='gray',linewidth=0.8)
        handles=[Patch(color='cornflowerblue',alpha=.9,label='Anti-P ada'),
                 Patch(color='turquoise',alpha=.4,label='Anti-P dad'),
                 Patch(color='olivedrab',alpha=.4,label='P ada'),
                 Patch(color='lightsalmon',alpha=.4,label='P dad')]
        ax.legend(handles=handles)
        ax.set_xlabel('ada/dad Atomic Density');ax.set_ylabel('Density')
        ax.set_xlim(-4,4);ax.set_title('Coiled-coil Atomic Density Scores')
        return _save(fig,output)


def attached_dataset_figure(distributions):
    """Direct port of user-supplied plot_dimer_length_distribution method.

    The list order must be [P lengths, AP lengths, P hex pairs, AP hex pairs].
    Values are plotted with the original sns.histplot call order, binwidth,
    colors, 8x4 size, x limits, legend names and titles.
    """
    import seaborn as sns
    plt,_,_=_matplotlib()
    P_Dist, AP_Dist, P_HexPair_Dist, AP_HexPair_Dist = distributions
    fig,ax1=plt.subplots(1,2,figsize=(8,4))
    sns.histplot(AP_Dist,ax=ax1[0],binwidth=2,color='salmon')
    sns.histplot(P_Dist,ax=ax1[0],binwidth=2,color='teal')
    ax1[0].set_xlabel('Number of Residues in Dimers')
    ax1[0].set_xlim(0,40)
    ax1[0].legend(labels=['Anti-Parallel','Parallel'])
    ax1[0].set_title('Residue Distributions in CoiledCoils')
    sns.histplot(AP_HexPair_Dist,ax=ax1[1],binwidth=1,color='salmon')
    sns.histplot(P_HexPair_Dist,ax=ax1[1],binwidth=1,color='teal')
    ax1[1].set_xlabel('Number of Hex-pairs in Dimers')
    ax1[1].set_xlim(0,20)
    ax1[1].legend(labels=['Anti-Parallel','Parallel'])
    ax1[1].set_title('Hexpair Distributions in CoiledCoils')
    return fig


def replot_original_dataset(data_dir: Path, output: Path):
    """Port of attached CoconutClass's histograms on original CC+ inputs.

    The original Core.ScoringClass calculated the hex-pair counts from the
    parallel-pattern list (dimer[3]) for both types of dimers. The v2 loader's
    orientation-specific trimming is reused HERE ONLY to reproduce the old
    descriptive histogram. No training or cross-validation is performed.
    """
    from .data import read_ccplus
    from .features import hex_pairs
    dimers=read_ccplus(data_dir,legacy_trim=True)
    groups={ori:[x for x in dimers if x.label==ori] for ori in (1,-1)}
    p_lengths=[len(d.seq1) for d in groups[1]]
    ap_lengths=[len(d.seq1) for d in groups[-1]]
    p_hex=[len(hex_pairs(d,1)) for d in groups[1]]
    ap_hex=[len(hex_pairs(d,1)) for d in groups[-1]]
    with attached_plot_style():
        fig=attached_dataset_figure([p_lengths,ap_lengths,p_hex,ap_hex])
        return _save(fig,output)


def _original_alignment_windows(z:ZipFile, stem:str, orientation:str):
    """Parse the exact scored 11-residue windows recorded by original v2 code."""
    records={}
    for h in ('a','d'):
        file=f'example/pipeline1/{stem}/{stem if stem=="k5k14" else "2zta_2zta"}_CoiledCoil_Scores_{h}.dat'
        # 2zta and k5k14 filenames differ in the archived folder.
        if stem=='k5k14':file=f'example/pipeline1/k5k14/k5_k14_CoiledCoil_Scores_{h}.dat'
        raw=_archive_member(z,file).decode('utf-8')
        for line in raw.splitlines():
            if not line.strip() or line.startswith('#'):continue
            tok=line.split()
            if len(tok)<9:continue
            try:
                a,b,c,d=map(int,tok[8].split('-'))
                score=float(tok[6] if orientation=='parallel' else tok[5])
            except (ValueError,IndexError):continue
            records[(a,b,c,d)]=score  # legacy last-value-wins behavior
    if not records:raise ValueError(f'No scored windows for {stem} {orientation}')
    return records


def replot_original_alignment(z: ZipFile, stem: str, orientation: str, output:Path):
    """Original point-map styling, from original scored windows (no traceback).

    This recreates colors, labels, aspect and point size. The historical v2
    plot used an additional segment-extension/overlap routine; because that is
    not rerun here, pixels/scores may differ from the archived original PDF.
    """
    plt,_,_=_matplotlib()
    windows=_original_alignment_windows(z,stem,orientation)
    vals=OrderedDict()
    for (a,b,c,d),s in windows.items():
        first=list(range(a,b+1));second=list(range(c,d+1))
        if orientation=='antiparallel':second=second[::-1]
        if len(first)!=len(second):continue
        for x,y in zip(first,second):
            vals.setdefault((x,y),[]).append(s)
    # v2 represents all zero cells as white; only nonzero cells plotted.
    xx=[];yy=[];color=[]
    for (x,y),ss in vals.items():
        score=float(np.mean(ss))
        if score==0:continue
        xx.append(x-1); yy.append(y-1);color.append(score)
    scale=int(max(max(xx),max(yy))/800+1)
    import seaborn as sns
    with plt.rc_context({'font.sans-serif':['Arial','DejaVu Sans']}), sns.axes_style('darkgrid'):
        fig,ax=plt.subplots(figsize=(4*scale,3*scale))
        pts=ax.scatter(xx,yy,s=1,c=color,cmap='cool',alpha=1.)
        fig.colorbar(pts,ax=ax)
        fig.tight_layout()
        ax.set_xlabel('Amino acid sequence 1');ax.set_ylabel('Amino acid sequence 2')
        ax.set_xlim(0,max(xx)+4);ax.set_ylim(0,max(yy)+4)
        ax.set_title(orientation+' alignment')
        return _save(fig,output)


def copy_original_figures(z: ZipFile, dest: Path):
    """Extract only the original manuscript plot PDFs, never arbitrary archive files."""
    chosen=[]
    for member in z.namelist():
        if not member.endswith('.pdf') or not member.startswith(ROOT):continue
        if member.startswith(ROOT+'src/Models/Plots/'):
            chosen.append((member,'plots/'+Path(member).name))
        elif member.startswith(ROOT+'example/pipeline1/2zta/') and (
                '_Aligned_score_' in member or member.endswith('_Aligned_score.pdf')):
            chosen.append((member,'alignments/2zta/'+Path(member).name))
        elif member.startswith(ROOT+'example/pipeline1/k5k14/') and (
                '_Aligned_score_' in member or member.endswith('_Aligned_score.pdf')):
            chosen.append((member,'alignments/k5k14/'+Path(member).name))
    paths=[]
    for member,relative in chosen:
        target=dest/relative;target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(z.read(member));paths.append(str(target))
    if not paths:raise ValueError('No original figure PDFs found in supplied archive')
    return paths


def make_manuscript_figures(legacy_zip:Path, out_dir:Path, *, data_dir:Path|None=None,
                            originals_only:bool=False):
    """Build manuscript-era plotting bundle and provenance without retraining.

    Always preserve the source PDF panels for pixel-exact archival results.
    Regenerated plots use the archived source arrays and original styles.
    """
    legacy_zip=Path(legacy_zip);out_dir=Path(out_dir)
    if not legacy_zip.is_file(): raise FileNotFoundError(legacy_zip)
    out_dir.mkdir(parents=True,exist_ok=True)
    sha=hashlib.sha256(legacy_zip.read_bytes()).hexdigest()
    with ZipFile(legacy_zip) as z:
        original=copy_original_figures(z,out_dir/'archived_originals')
        regenerated=[]
        if not originals_only:
            regenerated+=replot_original_heatmaps(z,out_dir/'regenerated'/'heatmaps')
            regenerated.append(replot_original_density(z,out_dir/'regenerated'/'AP_P_ada_dad_atomic_density.pdf'))
            if data_dir is not None:
                regenerated.append(replot_original_dataset(Path(data_dir),
                                      out_dir/'regenerated'/'Dimer-Hexpair_Length_Distribution.pdf'))
            for stem in ('2zta','k5k14'):
                for ori in ('parallel','antiparallel'):
                    try:
                        regenerated.append(replot_original_alignment(z,stem,ori,
                            out_dir/'regenerated'/f'{stem}_{ori}_alignment.pdf'))
                    except (FileNotFoundError,ValueError) as exc:
                        # Not all published v2 archives include every intermediate.
                        print(f'WARNING: skipped {stem} {ori}: {exc}')
    manifest={'source_archive':str(legacy_zip),'archive_sha256':sha,
              'plotting_source':'User attached CoconutClass(1).py = v2 CoconutClass.py, SHA256 591ca621b4de7122600f582f29359e74d744b84743cb4575b808f9a6645fb2a5',
              'settings':'Arial 14 pt; YlGnBu; SymLogNorm(1e-4); 8x4 histograms; salmon/teal; 2/1 binwidths; sklearn Scott KDE',
              'archived_originals_n':len(original),'regenerated_n':len(regenerated),
              'archived_originals':original,'regenerated':regenerated,
              'caveat':'archived_originals are exact v2 file copies; regenerated plots use v2 numerical inputs and plotting settings but are not guaranteed pixel-identical. This command never trains a model.',
              'dataset_data_dir':str(data_dir) if data_dir else None}
    (out_dir/'provenance.json').write_text(json.dumps(manifest,indent=2)+'\n')
    return manifest
