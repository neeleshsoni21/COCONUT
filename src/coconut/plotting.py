"""Post-processing plots for COCONUT.

No training or predictions occur in this module. All charts are explicitly
labeled as descriptive or out-of-fold, depending on the supplied inputs.

Requires the optional matplotlib dependency. No seaborn, no network requests.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from pathlib import Path

import numpy as np

from .data import read_ccplus, read_dimers_tsv
from .features import AA_ORDER, CATEGORIES, hex_pairs, pair_counts


def _mpl():
    # Headless image/PDF creation on remote machines and CI.
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import colors
    from matplotlib.collections import LineCollection
    return plt, colors, LineCollection


def _records(path):
    path=Path(path)
    return read_ccplus(path,legacy_trim=False) if path.is_dir() else read_dimers_tsv(path,require_labels=True)


def _save(fig, path, dpi=180):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(path,dpi=dpi,bbox_inches='tight')
    import matplotlib.pyplot as plt
    plt.close(fig)
    return path


def _read_tsv(path, required):
    with Path(path).open(newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        missing=set(required)-set(reader.fieldnames or [])
        if missing:raise ValueError(f'{path}: missing columns {sorted(missing)}')
        rows=list(reader)
    if not rows:raise ValueError(f'{path}: no rows')
    return rows


def plot_alignment(input_tsv, output, *, orientation='both', chain_tsv=None,
                   max_segments=None, dpi=180):
    """Plot existing `scan` TSV windows; AP segments slope down on N->C axes.

    The input may contain only top-N scan results. Never extrapolates unsampled
    window probabilities and never implies a globally optimal alignment.
    """
    required=('orientation','start1','end1','start2','end2','score')
    rows=_read_tsv(input_tsv,required)
    if orientation not in ('both','parallel','antiparallel'):
        raise ValueError('orientation must be both, parallel, or antiparallel')
    if max_segments is not None:
        if max_segments<1:raise ValueError('max_segments must be >= 1')
        rows=rows[:max_segments]
    rows=[r for r in rows if orientation=='both' or r['orientation']==orientation]
    if not rows:raise ValueError('No candidate segments for requested orientation')

    plt,colors,LineCollection=_mpl()
    kinds=('parallel','antiparallel') if orientation=='both' else (orientation,)
    fig,axes=plt.subplots(1,len(kinds),figsize=(7.0*len(kinds),5.7),squeeze=False,
                          layout='constrained')
    norm=colors.Normalize(vmin=0,vmax=1)
    cmap=plt.get_cmap('cool')  # legacy alignment color family
    chain=[]
    if chain_tsv:
        chain=_read_tsv(chain_tsv,required)
    for ax,kind in zip(axes.ravel(),kinds):
        selected=[r for r in rows if r['orientation']==kind]
        if not selected:
            ax.set_title(f'{kind.capitalize()} (no candidates)')
            ax.set_xlabel('Sequence 1 residue index')
            ax.set_ylabel('Sequence 2 residue index')
            continue
        segments=[];scores=[]
        for r in selected:
            x1,x2=int(r['start1']),int(r['end1'])
            y1,y2=int(r['start2']),int(r['end2'])
            if x2<x1 or y2<y1:raise ValueError('Segment end positions must follow start positions')
            segments.append([(x1,y1),(x2,y2)] if kind=='parallel' else [(x1,y2),(x2,y1)])
            val=float(r['score'])
            if not 0<=val<=1: raise ValueError('Segment score must be in [0,1]')
            scores.append(val)
        lc=LineCollection(segments,cmap=cmap,norm=norm,linewidths=2.2,alpha=.85)
        lc.set_array(np.asarray(scores))
        ax.add_collection(lc)
        for r in chain:
            if r['orientation']!=kind:continue
            x1,x2=int(r['start1']),int(r['end1'])
            y1,y2=int(r['start2']),int(r['end2'])
            yy1,yy2=(y1,y2) if kind=='parallel' else (y2,y1)
            ax.plot([x1,x2],[yy1,yy2],color='black',lw=3.5,alpha=.95,ls='--')
        # Stable bounds when some scan output windows do not touch termini.
        xx=[float(pt[0]) for line in segments for pt in line]
        yy=[float(pt[1]) for line in segments for pt in line]
        px=max(2,(max(xx)-min(xx))*.04)
        py=max(2,(max(yy)-min(yy))*.04)
        ax.set_xlim(min(xx)-px,max(xx)+px)
        ax.set_ylim(min(yy)-py,max(yy)+py)
        ax.set_aspect('equal',adjustable='box')
        ax.set_title(f'{kind.capitalize()}: {len(selected)} scored segments')
        ax.set_xlabel('Sequence 1 residue index (N→C)')
        ax.set_ylabel('Sequence 2 residue index (N→C)')
        ax.grid(alpha=.15)
    sm=plt.cm.ScalarMappable(norm=norm,cmap=cmap)
    fig.colorbar(sm,ax=axes.ravel().tolist(),shrink=.8,label='Orientation-class score (not binding affinity)')
    fig.suptitle('COCONUT candidate segment alignments (supplied scan rows)')
    return _save(fig,output,dpi)


def _pair_matrices(records):
    counts={o:{cat:np.zeros((20,20),dtype=int) for cat in CATEGORIES}
            for o in (1,-1)}
    idx={a:i for i,a in enumerate(AA_ORDER)}
    for d in records:
        if d.label not in (1,-1):continue
        for cat,a,b in pair_counts(d,d.label):
            if a in idx and b in idx:
                counts[d.label][cat][idx[a],idx[b]]+=1
    return counts


def plot_heatmaps(data, output_dir, *, fmt='png', dpi=180):
    """Generate descriptive per-heptad pair frequency maps from labeled data.

    These are independently counted from known structural orientations, NOT
    frequencies learned during held-out cross-validation. The same logarithmic
    color scale is applied to all panels for meaningful visual comparison.
    """
    if fmt not in ('png','pdf','svg'):raise ValueError('fmt must be png, pdf or svg')
    records=_records(data)
    counts=_pair_matrices(records)
    panel_types={1:('aa','dd','ag','de','eg'),-1:('ad','ae','dg','ee','gg')}
    outdir=Path(output_dir);outdir.mkdir(parents=True,exist_ok=True)
    plt,colors,_=_mpl()
    norm=colors.LogNorm(vmin=1e-4,vmax=1)
    result=[]
    rows=[]
    for ori,names in panel_types.items():
        fig,axs=plt.subplots(1,5,figsize=(18,4.2),layout='constrained')
        for ax,cat in zip(axs,names):
            count=counts[ori][cat]
            total=int(count.sum())
            prob=count/total if total else np.zeros_like(count,dtype=float)
            view=np.ma.masked_less_equal(prob,0)
            im=ax.imshow(view,origin='lower',interpolation='nearest',cmap='viridis',norm=norm)
            ax.set_title(f'{cat[0]}–{cat[1]} (n={total})')
            ax.set_xticks(np.arange(20));ax.set_xticklabels(list(AA_ORDER),fontsize=6,rotation=90)
            ax.set_yticks(np.arange(20));ax.set_yticklabels(list(AA_ORDER),fontsize=6)
            ax.set_xlabel('Residue on strand 2')
            if ax is axs[0]:ax.set_ylabel('Residue on strand 1')
            for i,a in enumerate(AA_ORDER):
                for j,b in enumerate(AA_ORDER):
                    rows.append({'orientation':'parallel' if ori==1 else 'antiparallel',
                                 'pair_type':cat,'aa1':a,'aa2':b,
                                 'count':int(count[i,j]),'frequency':float(prob[i,j])})
        fig.colorbar(im,ax=list(axs),shrink=.72,label='Within-pair-type frequency (log scale)')
        label='parallel' if ori==1 else 'antiparallel'
        fig.suptitle(f'{label.capitalize()} dimer residue-pair distributions — descriptive CC+ data')
        result.append(_save(fig,outdir/f'{label}_residue_heatmaps.{fmt}',dpi))
    with (outdir/'residue_pair_frequencies.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['orientation','pair_type','aa1','aa2','count','frequency'],delimiter='\t')
        w.writeheader();w.writerows(rows)
    return result


def plot_density(data, output, *, dpi=180):
    """Empirical ADS score distributions; illustrative, NOT held-out accuracy."""
    records=_records(data)
    by_key=defaultdict(list)
    for d in records:
        if d.label in (1,-1):
            for h in hex_pairs(d,d.label):by_key[(d.label,h.kind)].append(h.density)
    plt,_,_=_mpl()
    from scipy.stats import gaussian_kde
    fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    styles={(1,'ada'):('Parallel ada','#e07a69','-'),
            (1,'dad'):('Parallel dad','#c15341','--'),
            (-1,'ada'):('Antiparallel ada','#5d89bc','-'),
            (-1,'dad'):('Antiparallel dad','#2c5d99','--')}
    vals=[x for arr in by_key.values() for x in arr]
    if not vals:raise ValueError('No valid ADS hex pairs found')
    lo,hi=min(vals),max(vals)
    pad=max(1,(hi-lo)*.12)
    grid=np.linspace(lo-pad,hi+pad,350)
    for key,(label,color,ls) in styles.items():
        arr=np.asarray(by_key.get(key,[]),dtype=float)
        if len(arr)<2:continue
        try:
            kde=gaussian_kde(arr,bw_method='scott')
            density=kde(grid)
        except np.linalg.LinAlgError:
            # All values identical: draw histogram, not a fabricated KDE.
            ax.axvline(arr[0],ls=ls,color=color,label=f'{label} (constant; n={len(arr)})')
            continue
        ax.plot(grid,density,ls=ls,color=color,lw=2,label=f'{label} (n={len(arr)})')
    ax.axvline(0,color='grey',lw=.75)
    ax.set_xlabel('Atomic density score (heuristic, arbitrary units)')
    ax.set_ylabel('Estimated density')
    ax.set_title('Coiled-coil ADS distributions — descriptive CC+ data')
    ax.legend(fontsize=9)
    return _save(fig,output,dpi)


def plot_dataset(data, output, *, dpi=180):
    records=_records(data)
    plt,_,_=_mpl()
    fig,ax=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
    colors={1:'#55a69b',-1:'#d88780'}
    names={1:'Parallel',-1:'Antiparallel'}
    for ori in (1,-1):
        subset=[d for d in records if d.label==ori]
        lengths=[len(d.seq1) for d in subset]
        hex_counts=[len(hex_pairs(d,ori)) for d in subset]
        ax[0].hist(lengths,bins=np.arange(0,max(lengths or [1])+5,5),color=colors[ori],
                   alpha=.6,label=f'{names[ori]} (n={len(subset)})')
        ax[1].hist(hex_counts,bins=np.arange(0,max(hex_counts or [1])+2,1),color=colors[ori],
                   alpha=.6,label=names[ori])
    ax[0].set(xlabel='Residues in strand 1',ylabel='Number of dimers',title='Segment length')
    ax[1].set(xlabel='Number of extracted hex pairs',ylabel='Number of dimers',title='Hex-pair counts')
    for a in ax:a.legend(fontsize=8)
    fig.suptitle('COCONUT structural dataset — descriptive distributions')
    return _save(fig,output,dpi)


def plot_validation(oof_tsv, output_dir, *, data=None, fmt='png', dpi=180):
    """Plot existing OUT-OF-FOLD predictions only; no fitting or rescoring."""
    if fmt not in ('png','pdf','svg'):raise ValueError('fmt must be png, pdf or svg')
    rows=_read_tsv(oof_tsv,['id','label','p_parallel'])
    y=np.array([int(r['label']) for r in rows]);p=np.array([float(r['p_parallel']) for r in rows])
    if np.any(~np.isfinite(p)) or np.any((p<0)|(p>1)):
        raise ValueError('p_parallel must be a finite score in [0,1]')
    if not set(y).issubset({-1,1}):raise ValueError('label must be -1 or +1')
    pred=np.where(p>=.5,1,-1)
    from sklearn.metrics import (roc_curve,auc,confusion_matrix,matthews_corrcoef,
                                 accuracy_score,balanced_accuracy_score)
    plt,_,_=_mpl()
    outdir=Path(output_dir);outdir.mkdir(parents=True,exist_ok=True)
    paths=[]
    if len(set(y))==2:
        fpr,tpr,_=roc_curve(y==1,p)
        fig,ax=plt.subplots(figsize=(5,5),layout='constrained')
        ax.plot(fpr,tpr,lw=2,label=f'OOF ROC-AUC = {auc(fpr,tpr):.3f}')
        ax.plot([0,1],[0,1],ls='--',color='grey',lw=1,label='Chance')
        ax.set(xlim=(0,1),ylim=(0,1),xlabel='False positive rate (AP as P)',
               ylabel='True positive rate (parallel)',title='Held-out-fold orientation ROC')
        ax.legend(loc='lower right')
        paths.append(_save(fig,outdir/f'roc_oof.{fmt}',dpi))
    cm=confusion_matrix(y,pred,labels=[-1,1])
    fig,ax=plt.subplots(figsize=(5,4.5),layout='constrained')
    ax.imshow(cm,cmap='Blues')
    for (i,j),v in np.ndenumerate(cm):
        ax.text(j,i,str(v),ha='center',va='center',fontsize=14,
                color='white' if v>np.max(cm)*.55 else 'black')
    ax.set_xticks([0,1],['AP','P']);ax.set_yticks([0,1],['AP','P'])
    ax.set(xlabel='Predicted orientation',ylabel='True orientation',
           title=f'OOF confusion (MCC={matthews_corrcoef(y,pred):.3f})')
    paths.append(_save(fig,outdir/f'confusion_oof.{fmt}',dpi))
    fig,ax=plt.subplots(figsize=(8,4.2),layout='constrained')
    for label,c,caption in ((-1,'#4c8fba','True antiparallel'),(1,'#d87466','True parallel')):
        subset=p[y==label]
        ax.scatter(np.arange(len(subset)),subset,s=9,alpha=.55,color=c,
                   label=f'{caption} (n={len(subset)})')
    ax.axhline(.5,ls='--',lw=1,color='black',label='P classification threshold')
    ax.set(xlabel='Index within each true class',ylabel='P(parallel) class score',
           ylim=(-.04,1.04),title='Out-of-fold orientation-class scores')
    ax.legend(loc='center right',fontsize=8)
    paths.append(_save(fig,outdir/f'probability_oof.{fmt}',dpi))
    if data is not None:
        dmap={d.id:d for d in _records(data)}
        matched=[(len(dmap[r['id']].seq1),int(r['label']),float(r['p_parallel']))
                 for r in rows if r['id'] in dmap]
        if not matched:raise ValueError('No matching IDs between OOF file and --data')
        grouped=defaultdict(list)
        for length,lab,score in matched:
            grouped[length].append((lab==1)==(score>=.5))
        lengths=np.array(sorted(grouped));acc=np.array([np.mean(grouped[k]) for k in lengths])
        counts=np.array([len(grouped[k]) for k in lengths])
        fig,ax=plt.subplots(figsize=(8,4.2),layout='constrained')
        ax.scatter(lengths,acc*100,s=np.clip(counts*6,15,300),alpha=.75)
        ax.set(xlabel='Strand-1 segment length (residues)',ylabel='OOF accuracy (%)',
               ylim=(0,105),title='Orientation accuracy by segment length')
        ax.grid(alpha=.15)
        paths.append(_save(fig,outdir/f'length_accuracy_oof.{fmt}',dpi))
    report={'n':len(rows),'accuracy':float(accuracy_score(y,pred)),
            'balanced_accuracy':float(balanced_accuracy_score(y,pred)),
            'mcc':float(matthews_corrcoef(y,pred)),
            'note':'Derived from supplied out-of-fold scores; never retrained by plotting'}
    import json
    (outdir/'plot_validation_provenance.json').write_text(json.dumps(report,indent=2)+'\n')
    return paths


def plot_importance(input_tsv, output, *, top=20, dpi=180):
    """Plot *previously computed* permutation importances from the CLI output."""
    if top<1: raise ValueError('top must be >= 1')
    rows=_read_tsv(input_tsv,['feature','balanced_accuracy_drop_mean','balanced_accuracy_drop_sd'])
    rows=sorted(rows,key=lambda r:float(r['balanced_accuracy_drop_mean']),reverse=True)[:top]
    names=[r['feature'] for r in rows][::-1]
    vals=np.array([float(r['balanced_accuracy_drop_mean']) for r in rows][::-1])
    errs=np.array([float(r['balanced_accuracy_drop_sd']) for r in rows][::-1])
    plt,_,_=_mpl()
    fig,ax=plt.subplots(figsize=(8,max(4,len(rows)*.33)),layout='constrained')
    ax.barh(names,vals,xerr=errs,color='#668db4',capsize=2)
    ax.axvline(0,color='grey',lw=.9)
    ax.set(xlabel='Balanced accuracy decrease after feature permutation',
           title='Permutation feature importance (supplied evaluation result)')
    return _save(fig,output,dpi)
