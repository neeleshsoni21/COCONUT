"""Plots of COCONUT input data and precomputed predictions.

Requires the optional matplotlib dependency. No seaborn, no network requests.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path
import re

import numpy as np

from .data import read_ccplus, read_dimers_tsv
from .features import AA_ORDER, ADS_PATTERN_NAMES, CATEGORIES, fit_ads_densities, hex_pairs, pair_counts


_PAPER_PLOT_STYLE = {
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans'],
    'pdf.fonttype': 42,
}

# A fixed side-chain grouping for both axes, independent of observed frequencies.
_HEATMAP_RESIDUE_GROUPS = (
    ('Aliphatic', 'AVILM', '#206449'),
    ('Aromatic', 'FYW', '#6B4386'),
    ('Gly / Pro', 'GP', '#6F571D'),
    ('Polar uncharged', 'STCNQ', '#186083'),
    ('Basic', 'HKR', '#A24219'),
    ('Acidic', 'DE', '#993353'),
)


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
    return read_ccplus(path) if path.is_dir() else read_dimers_tsv(path,require_labels=True)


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
    cmap=plt.get_cmap('cool')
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

    Both orientations share a symmetric log scale and a fixed chemical order
    on both axes. The TSV records the underlying frequencies in residue order.
    """
    if fmt not in ('png','pdf','svg'):raise ValueError('fmt must be png, pdf or svg')
    counts = _pair_matrices(_records(data))
    orientations = {1: 'parallel', -1: 'antiparallel'}
    pair_types = {1: ('aa', 'dd', 'ag', 'de', 'eg'), -1: ('ad', 'ae', 'dg', 'ee', 'gg')}
    panel_order = {1: ('aa', 'dd', 'eg', 'ag', 'de'), -1: ('ad', 'ee', 'gg', 'ae', 'dg')}
    contact_pairs = {1: ('a-a, d-d', 'a-g, d-e', 'e-g'), -1: ('a-d', 'a-e, d-g', 'e-e, g-g')}
    outdir = Path(output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    plt, colors, _ = _mpl()

    frequencies = {}
    rows = []
    for orientation, label in orientations.items():
        for pair in pair_types[orientation]:
            count = counts[orientation][pair]
            total = int(count.sum())
            probability = count / total if total else np.zeros_like(count, dtype=float)
            frequencies[orientation, pair] = probability
            for i, aa1 in enumerate(AA_ORDER):
                for j, aa2 in enumerate(AA_ORDER):
                    rows.append({'orientation': label, 'pair_type': pair, 'aa1': aa1, 'aa2': aa2,
                                 'count': int(count[i, j]), 'frequency': float(probability[i, j])})

    peak = max(float(matrix.max()) for matrix in frequencies.values())
    norm = colors.SymLogNorm(linthresh=1e-4, vmin=0, vmax=max(.1, peak))
    residue_order = ''.join(residues for _, residues, _ in _HEATMAP_RESIDUE_GROUPS)
    order = [AA_ORDER.index(residue) for residue in residue_order]
    ticks = np.arange(len(order))
    tick_colors = [color for _, residues, color in _HEATMAP_RESIDUE_GROUPS for _ in residues]
    boundaries = np.cumsum([len(residues) for _, residues, _ in _HEATMAP_RESIDUE_GROUPS])[:-1] - .5
    result = []
    with plt.rc_context(_PAPER_PLOT_STYLE):
        for orientation, label in orientations.items():
            fig, axes = plt.subplots(2, 3, figsize=(9.6, 6.35), layout='constrained')
            for axis, pair in zip(axes.flat, panel_order[orientation]):
                # Transpose so the first heptad is on the horizontal axis.
                grouped = frequencies[orientation, pair][np.ix_(order, order)]
                image = axis.imshow(grouped.T, origin='lower',
                                    interpolation='nearest', cmap='YlGnBu', norm=norm)
                axis.set_xticks(ticks, list(residue_order), fontsize=8)
                axis.set_yticks(ticks, list(residue_order), fontsize=8, rotation=90, va='center')
                for labels in (axis.get_xticklabels(), axis.get_yticklabels()):
                    for tick, color in zip(labels, tick_colors):
                        tick.set_color(color)
                for boundary in boundaries:
                    axis.axvline(boundary, color='#28394A', lw=.5, alpha=.6)
                    axis.axhline(boundary, color='#28394A', lw=.5, alpha=.6)
                axis.set_xlabel(f'Residue at heptad {pair[0]}', fontsize=9, labelpad=3)
                axis.set_ylabel(f'Residue at heptad {pair[1]}', fontsize=9, labelpad=3)
                axis.tick_params(length=2, pad=2)
                for spine in axis.spines.values():
                    spine.set_visible(False)

            key = axes[1, 2]
            key.set_axis_off()
            color_axis = key.inset_axes([.025, .06, .052, .88])
            bar = fig.colorbar(image, cax=color_axis, ticks=[0, 1e-4, 1e-3, 1e-2, .1])
            bar.ax.set_ylabel('Probability', fontsize=9, labelpad=3)
            bar.ax.tick_params(labelsize=8, length=2)
            bar.outline.set_visible(False)
            key.text(.36, .95, 'Residue groups', fontsize=10, fontweight='bold', va='top')
            for i, (group, residues, color) in enumerate(_HEATMAP_RESIDUE_GROUPS):
                key.text(.36, .83 - i*.08, f'{group}  {residues}', fontsize=8.5, color=color, va='top')

            key.text(.36, .27, 'Heptad-pair interactions', fontsize=10, fontweight='bold', va='top')
            contacts = ('Hydrophobic core', 'Core-adjacent', 'Peripheral')
            for y, contact, pairs in zip((.17, .10, .03), contacts, contact_pairs[orientation]):
                key.text(.36, y, f'{contact}  {pairs}', fontsize=8.5, va='top')

            title = 'A   Parallel' if orientation == 1 else 'B   Antiparallel'
            fig.suptitle(f'{title} coiled-coil dimer residue-pair distributions',
                         x=.038, ha='left', fontsize=13)
            result.append(_save(fig, outdir / f'{label}_residue_heatmaps.{fmt}', dpi))

    with (outdir / 'residue_pair_frequencies.tsv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=['orientation', 'pair_type', 'aa1', 'aa2',
                                                  'count', 'frequency'], delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    return result


def _write_ads_ttests(samples, labels, output):
    """Report nominal Welch tests on deduplicated ADS scores and Holm-adjusted p-values."""
    from scipy.stats import ttest_ind_from_stats

    groups = [(orientation, phase) for orientation in (1, -1) for phase in ('ada', 'dad')]
    rows = []
    for left, right in combinations(groups, 2):
        a, b = samples[left], samples[right]
        row = {'group_1': labels[left], 'group_2': labels[right], 'n_1': len(a), 'n_2': len(b),
               'mean_1': float(np.mean(a)) if a else None,
               'mean_2': float(np.mean(b)) if b else None}
        if min(len(a), len(b)) >= 2:
            sd_a, sd_b = np.std(a, ddof=1), np.std(b, ddof=1)
            if sd_a > 0 or sd_b > 0:
                test = ttest_ind_from_stats(row['mean_1'], sd_a, len(a),
                                            row['mean_2'], sd_b, len(b),
                                            equal_var=False, alternative='two-sided')
                row.update(t_statistic=float(test.statistic), p_value=float(test.pvalue))
        rows.append(row)

    tested = sorted((row for row in rows if 'p_value' in row), key=lambda row: row['p_value'])
    adjusted = 0.0
    for index, row in enumerate(tested):
        adjusted = max(adjusted, min(1.0, (len(tested) - index) * row['p_value']))
        row['p_holm'] = adjusted

    table = output.with_name(f'{output.stem}_pairwise_ttests.tsv')
    fields = ['group_1', 'group_2', 'n_1', 'n_2', 'mean_1', 'mean_2',
              't_statistic', 'p_value', 'p_holm']
    with table.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def plot_density(data, output, *, dpi=180):
    """Plot the deduplicated ADS density for each orientation and phase."""
    records = _records(data)
    samples, kdes = fit_ads_densities(records, (d.label for d in records), pool_antiparallel=False)
    plt,_,_=_mpl()
    styles = {
        (-1, 'ada'): ('Antiparallel ada-dad', '#416FB6', '-'),
        (-1, 'dad'): ('Antiparallel dad-ada', '#168C84', '--'),
        (1, 'ada'): ('Parallel ada', '#688429', '-'),
        (1, 'dad'): ('Parallel dad', '#C66749', '-'),
    }
    vals = [value for key in styles for value in samples[key]]
    if not vals:raise ValueError('No valid ADS hex pairs found')
    lo,hi=min(vals),max(vals)
    pad=max(1,(hi-lo)*.12)
    grid=np.linspace(lo-pad,hi+pad,350)
    with plt.rc_context(_PAPER_PLOT_STYLE):
        fig, ax = plt.subplots(figsize=(5, 4), layout='constrained')
        for key, (label, color, linestyle) in styles.items():
            kde = kdes[key]
            if kde is None:
                continue
            density = np.exp(kde.score_samples(grid[:, None]))
            ax.fill_between(grid, density, color=color, alpha=.18, linewidth=0)
            ax.plot(grid, density, color=color, linestyle=linestyle, lw=1.25, label=label)

        ax.set(xlabel='Atomic density score (ADS)', ylabel='Density', title='Atomic density scores',
               xlim=(min(-4, lo), max(4, hi)), ylim=(0, None))
        ax.legend(loc='upper left', frameon=False, fontsize=9)
        output = _save(fig, output, dpi)
    _write_ads_ttests(samples, {key: style[0] for key, style in styles.items()}, output)
    return output


def plot_dataset(data, output, *, dpi=180):
    records=_records(data)
    plt,_,_=_mpl()
    fig,ax=plt.subplots(1,2,figsize=(7,4.5),layout='constrained')
    colors={1:'#55a69b',-1:'#d88780'}
    names={1:'Parallel',-1:'Antiparallel'}
    for ori in (-1, 1):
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


def _importance_label(name):
    packing = re.fullmatch(r'(AP|P)_(a_minus_d_contrast|mean_packing_step|ada_count|dad_count)', name)
    if packing:
        direction, feature = packing.groups()
        orientation = 'antiparallel' if direction == 'AP' else 'parallel'
        label = {
            'a_minus_d_contrast': 'ADS phased packing contrast',
            'mean_packing_step': 'Absolute adjacent packing difference',
            'ada_count': 'Valid ada windows',
            'dad_count': 'Valid dad windows',
        }[feature]
        return f'{label} ({orientation})'

    orientation_score = re.fullmatch(r'(ADS|likelihood)_(AP|P)', name)
    if orientation_score:
        score, direction = orientation_score.groups()
        orientation = 'antiparallel' if direction == 'AP' else 'parallel'
        label = 'ADS KDE likelihood' if score == 'ADS' else 'Combined orientation score'
        return f'{label} ({orientation})'

    pair = re.fullmatch(r'(AP|P)_([ad])_(\d+)', name)
    if pair:
        direction, heptad, slot = pair.groups()
        orientation = 'antiparallel' if direction == 'AP' else 'parallel'
        partner = {'a': 'd', 'd': 'a'}[heptad] if direction == 'AP' else heptad
        return f'Pairwise amino acid frequency ({orientation} {heptad}–{partner}, slot {slot})'
    return name


def plot_importance(input_tsv, output, *, top=20, include_ads=False, dpi=180):
    """Plot *previously computed* permutation importances from the CLI output."""
    if top<1: raise ValueError('top must be >= 1')
    rows=_read_tsv(input_tsv,['feature','balanced_accuracy_drop_mean','balanced_accuracy_drop_sd'])
    rows=sorted(rows,key=lambda r:float(r['balanced_accuracy_drop_mean']),reverse=True)
    grouped = 'n_columns' in rows[0]
    ads_inputs = ('ADS_AP', 'ADS_P', *ADS_PATTERN_NAMES)
    ads_rows = [row for row in rows[top:] if row['feature'] in ads_inputs] if include_ads else []
    selected = rows[:top] + ads_rows

    plt,_,_=_mpl()
    height = max(4.4, len(selected) * (.65 if grouped else .34) + .8)
    fig, ax = plt.subplots(figsize=(10, height), layout='constrained')
    names = [row['feature'] for row in selected]
    labels = ([
        name.replace(' (parallel', '\n(parallel').replace(' (antiparallel', '\n(antiparallel')
        .replace(' via KDE', '\nKDE') for name in names
    ] if grouped else [_importance_label(name) for name in names])
    positions = np.arange(len(labels))
    ax.barh(positions, [float(row['balanced_accuracy_drop_mean']) for row in selected],
            xerr=[float(row['balanced_accuracy_drop_sd']) for row in selected],
            color='#668db4',
            capsize=2)
    ax.set_yticks(positions, labels)
    ax.invert_yaxis()
    ax.axvline(0,color='grey',lw=.9)
    if grouped:
        title = 'Grouped permutation importance'
        if rows[0].get('feature_model') == 'separate_ads':
            baseline = float(rows[0]['baseline_balanced_accuracy'])
            title = f'Grouped importance for the separate-input model\nHeld-out balanced accuracy {baseline:.1%}'
        ax.set(xlabel='Decrease in balanced accuracy after shuffling a feature family',
               title=title)
    else:
        title = 'Individual feature importance'
        if any(row['feature'] in ('ADS_AP', 'ADS_P') for row in rows):
            title += ' for the separate-input model'
        elif any(row['feature'] in ADS_PATTERN_NAMES for row in rows):
            title += ' for COCONUT'
        if ads_rows:
            title += f'\nTop {top} inputs plus ADS inputs outside the cutoff'
        ax.set(xlabel='Decrease in balanced accuracy after shuffling one model input',
               title=title)
    return _save(fig,output,dpi)
