"""Auditable, C-alpha-only Kabsch superposition and RMSD.

Residue selection is explicit. Comparing by chain order is supported only when
sequences/atom mapping are independently verified by the researcher.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np


def read_ca_coords(path: str|Path, chain: str|None=None) -> tuple[list[tuple], np.ndarray]:
    ids=[];coords=[];seen=set()
    for line in Path(path).read_text().splitlines():
        if not line.startswith(('ATOM  ','HETATM')):continue
        if line[12:16].strip()!='CA':continue
        if line[16] not in (' ','A'):continue
        if chain is not None and line[21]!=chain:continue
        key=(line[21],line[22:27].strip())
        if key in seen:continue
        try: xyz=[float(line[x:x+8]) for x in (30,38,46)]
        except ValueError:continue
        ids.append(key);coords.append(xyz);seen.add(key)
    if not coords:raise ValueError(f'No CA atoms found in {path} chain={chain}')
    return ids,np.array(coords,dtype=float)


def kabsch_rmsd(reference: np.ndarray, predicted: np.ndarray) -> tuple[float,np.ndarray]:
    """Rigid-body least-squares fit; returns RMSD and aligned model coordinates."""
    ref=np.asarray(reference,dtype=float);pred=np.asarray(predicted,dtype=float)
    if ref.shape!=pred.shape or ref.ndim!=2 or ref.shape[1]!=3:
        raise ValueError('Reference and model must have identical (n,3) arrays')
    if len(ref)<3:raise ValueError('Need at least three matching C-alpha atoms')
    cr=ref.mean(axis=0);cp=pred.mean(axis=0)
    centered=pred-cp;target=ref-cr
    U,_,Vt=np.linalg.svd(centered.T@target)
    sign=np.linalg.det(U@Vt)
    correction=np.diag([1.,1.,1. if sign>=0 else -1.])
    rotation=U@correction@Vt
    aligned=centered@rotation+cr
    rmsd=np.sqrt(np.mean(np.sum((aligned-ref)**2,axis=1)))
    return float(rmsd),aligned


def compare_pdb_ca(reference: str|Path, model: str|Path,
                   *, reference_chain: str|None=None, model_chain: str|None=None,
                   by_order: bool=False):
    ids1,xyz1=read_ca_coords(reference,chain=reference_chain)
    ids2,xyz2=read_ca_coords(model,chain=model_chain)
    if by_order:
        if len(xyz1)!=len(xyz2):
            raise ValueError('by-order needs equal CA counts; select matching chains/regions')
        ref,mod=xyz1,xyz2
    else:
        # PDB chain IDs might differ; compare positions (including insertion
        # code) on selected chains, never silently match sequence order.
        index={ident[1]:i for i,ident in enumerate(ids2)}
        matched=[(i,index[r[1]]) for i,r in enumerate(ids1) if r[1] in index]
        if len(matched)<3:raise ValueError('Less than three residue-number matches. '
                                            'Check chain IDs or use --by-order with verified sequences.')
        ref=np.array([xyz1[i] for i,_ in matched]);mod=np.array([xyz2[j] for _,j in matched])
    rmsd,_=kabsch_rmsd(ref,mod)
    return {'ca_rmsd_angstrom':rmsd,'n_ca_atoms':len(ref),
            'matching':'by-order' if by_order else 'residue-number intersection',
            'reference_chain':reference_chain,'model_chain':model_chain}
