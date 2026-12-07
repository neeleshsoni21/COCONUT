"""Straightforward sequence-pair scoring, PCOIL parsing, and orientation-aware search."""
from __future__ import annotations
from dataclasses import dataclass, asdict
from pathlib import Path
import csv
import numpy as np
from .data import Dimer, is_contiguous
from .training import predict_proba_parallel


PCOILS_WINDOWS = (14, 21, 28)


def predict_pair(model, seq1: str, hep1: str, seq2: str, hep2: str,
                 *, id: str='query', ambiguity: float=0.1) -> dict:
    """Predict orientation of an annotated, equal-length, specified register.

    Not a binding/stability probability, and not necessarily calibrated.
    """
    d=Dimer(id,seq1.upper(),hep1.lower(),seq2.upper(),hep2.lower())
    if len(seq1)!=len(seq2):
        raise ValueError('For predict, align/trim strand sequences to equal lengths')
    if not is_contiguous(d.hep1) or not is_contiguous(d.hep2):
        raise ValueError('Heptad annotations must be continuous a-g repeats')
    p=float(predict_proba_parallel(model,[d])[0])
    label=('parallel' if p>0.5+ambiguity else
           'antiparallel' if p<0.5-ambiguity else 'ambiguous')
    return {'id':id,'orientation':label,'p_parallel':p,'p_antiparallel':1-p,
            'interpretation':'Random Forest orientation class score; not thermodynamic stability'}


@dataclass(frozen=True)
class Residue:
    index: int
    aa: str
    heptad: str
    confidence: float


def load_pcoil(path: str | Path, *, cutoff: float = 0.2,
               pcoils_window: int = 21) -> list[Residue]:
    """Read single-window annotations or a three-window MPI PCOILS ProbList."""
    if pcoils_window not in PCOILS_WINDOWS:
        raise ValueError(f'PCOILS window must be one of {PCOILS_WINDOWS}')
    pcoils_header = ['position', 'residue'] + [f'{field}_{window}' for window in PCOILS_WINDOWS
                                              for field in ('heptad', 'probability')]
    columns = 4
    heptad_column = 2
    in_server_header = False
    first_row = True
    out=[]
    for lineno,line in enumerate(Path(path).read_text(encoding='utf-8-sig').splitlines(),1):
        t=line.split()
        if not t or line.lstrip().startswith('#'):continue
        if first_row:
            first_row = False
            in_server_header = t[0] == 'PCOILS' and len(t) == 2 and t[1].startswith('v')
            if in_server_header or t == pcoils_header:
                columns = len(pcoils_header)
                heptad_column = 2 + 2 * PCOILS_WINDOWS.index(pcoils_window)
                continue
        if in_server_header and not t[0].isdigit():
            continue
        in_server_header = False
        if len(t) < columns or (columns == 8 and len(t) != columns):
            raise ValueError(f'{path}:{lineno}: expected {columns} columns')
        try: pos=int(t[0]);p=float(t[heptad_column + 1])
        except ValueError as e:raise ValueError(f'{path}:{lineno}: invalid numeric field') from e
        heptad=t[heptad_column].lower() if p>=cutoff else '-'
        if len(heptad) != 1 or heptad not in 'abcdefg-':
            raise ValueError(f'{path}:{lineno}: bad heptad')
        out.append(Residue(pos,t[1].upper(),heptad,p))
    if not out:raise ValueError(f'{path}: no Paircoil annotations')
    return sorted(out,key=lambda x:x.index)


def pcoil_windows(residues: list[Residue], *, window: int=18):
    """Sliding windows, starting at a/d, preserving contiguous heptad annotations."""
    if window<11:raise ValueError('window must be >= 11 for heptad features')
    out=[]
    for i in range(len(residues)-window+1):
        v=residues[i:i+window]
        if v[0].heptad not in 'ad':continue
        if any(b.index!=a.index+1 for a,b in zip(v,v[1:])):continue
        h=''.join(a.heptad for a in v)
        if '-' in h or not is_contiguous(h):continue
        out.append((v[0].index,v[-1].index,''.join(a.aa for a in v),h))
    return out


def scan_alignments(model, residues1: list[Residue], residues2: list[Residue],
                    *, window: int=18, max_candidates: int=10000,
                    top: int=20, batch_size: int=256) -> list[dict]:
    """Score overlapping sliding windows in BOTH orientation hypotheses.

    Output is a ranked list of candidates; no assertion of binding or a
    globally optimal graph-based alignment. All data are oriented N->C.
    """
    w1=pcoil_windows(residues1,window=window)
    w2=pcoil_windows(residues2,window=window)
    count=len(w1)*len(w2)
    if count>max_candidates:
        raise ValueError(f'{count} candidate pairs exceed max_candidates={max_candidates}; '
                         'increase this limit or restrict the input regions')
    found=[]
    for i in range(0,len(w1),max(1,batch_size//max(1,len(w2)))):
        ds=[];metadata=[]
        for a in w1[i:i+max(1,batch_size//max(1,len(w2)))]:
            for b in w2:
                d=Dimer(f'{a[0]}:{a[1]}|{b[0]}:{b[1]}',a[2],a[3],b[2],b[3])
                ds.append(d);metadata.append((a,b))
        if not ds:continue
        probs=predict_proba_parallel(model,ds)
        for p,(a,b) in zip(probs,metadata):
            for ori,score in (('parallel',float(p)),('antiparallel',float(1-p))):
                found.append({'orientation':ori,'start1':a[0],'end1':a[1],
                              'start2':b[0],'end2':b[1],
                              'score':score,'p_parallel':float(p),
                              'seq1':a[2],'hep1':a[3],'seq2':b[2],'hep2':b[3]})
    return sorted(found,key=lambda r:(-r['score'],r['start1'],r['start2']))[:top]


def chain_alignments(rows: list[dict], *, orientation: str='parallel',
                     gap_penalty: float=0.01) -> list[dict]:
    """Choose an ordered, non-overlapping, orientation-consistent chain.

    Select a chain from the supplied windows by maximizing the summed scores
    with a penalty for unequal gaps between the strands.
    """
    selected=[r for r in rows if r['orientation']==orientation]
    selected.sort(key=lambda r:(r['end1'],r['end2']))
    if not selected:return []
    dp=[float(r['score']) for r in selected]
    prev=[None]*len(selected)
    for i,r in enumerate(selected):
        for j in range(i):
            p=selected[j]
            sequential2=(p['end2']<r['start2'] if orientation=='parallel'
                         else r['end2']<p['start2'])
            if p['end1']<r['start1'] and sequential2:
                gap1=r['start1']-p['end1']-1
                gap2=(r['start2']-p['end2']-1 if orientation=='parallel'
                      else p['start2']-r['end2']-1)
                s=dp[j]+float(r['score'])-gap_penalty*abs(gap1-gap2)
                if s>dp[i]:dp[i],prev[i]=s,j
    k=int(np.argmax(dp));chain=[]
    while k is not None:
        chain.append(selected[k]);k=prev[k]
    return list(reversed(chain))


def write_alignment_tsv(rows: list[dict], path: str | Path):
    fields=['orientation','start1','end1','start2','end2','score','p_parallel',
            'seq1','hep1','seq2','hep2']
    with Path(path).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,delimiter='\t');writer.writeheader()
        writer.writerows([{k:d.get(k,'') for k in fields} for d in rows])
