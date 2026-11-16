"""Parametric Crick-style coiled-coil C-alpha locus from historical COCONUT.

Supports parallel, idealized n-stranded assemblies only. No experimental
side-chain/atom model, loop prediction, relaxation or fitting is implied.
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import math
import numpy as np
from .data import AA

THREE={'A':'ALA','C':'CYS','D':'ASP','E':'GLU','F':'PHE','G':'GLY',
       'H':'HIS','I':'ILE','K':'LYS','L':'LEU','M':'MET','N':'ASN',
       'P':'PRO','Q':'GLN','R':'ARG','S':'SER','T':'THR','V':'VAL',
       'W':'TRP','Y':'TYR'}

@dataclass(frozen=True)
class CoiledCoilParameters:
    strands: int=2
    radius_major: float=4.8
    pitch: float=-170.0
    rise: float=1.495
    radius_minor: float=2.1
    periodicity: float=3.5
    interface_angle: float=24.0
    register: str='a'

    def __post_init__(self):
        if not 2<=self.strands<=26: raise ValueError('number of strands must be 2-26')
        if self.register not in 'abcdefg':raise ValueError('register must be a-g')
        if any(v<=0 for v in (self.radius_major,self.radius_minor,self.rise,self.periodicity)):
            raise ValueError('radii, rise, periodicity must be positive')
        if self.pitch==0:raise ValueError('pitch cannot be zero')

    @classmethod
    def from_legacy_par(cls,path: str|Path):
        names={'NumStrand':'strands','Radius_Major_Helix':'radius_major',
               'Pitch':'pitch','h':'rise','Radius_Minor_Helix':'radius_minor',
               'Periodicity':'periodicity','Interface_angle':'interface_angle',
               'Register':'register'}
        kwargs={}
        for line in Path(path).read_text().splitlines():
            text=line.split('#',1)[0].strip()
            if not text or '=' not in text:continue
            key,val=[t.strip() for t in text.split('=',1)]
            if key in names:
                attr=names[key]
                kwargs[attr]=(val if attr=='register' else
                              int(val) if attr=='strands' else float(val))
        return cls(**kwargs)


def build_ca_model(sequences: list[str],params: CoiledCoilParameters) -> list[np.ndarray]:
    """Generate parallel helix coordinates, one (N,3) array per strand.

    All input strands run N->C and are equal length. Antiparallel geometry
    is *not* implemented: do not swap N/C order to pretend it is physical.
    """
    if len(sequences)!=params.strands:
        raise ValueError(f'{params.strands} sequences required')
    lengths={len(s) for s in sequences}
    if len(lengths)!=1 or not all(lengths):
        raise ValueError('All strands must have equal, nonzero lengths')
    if any(c not in AA for s in sequences for c in s):
        raise ValueError('Only 20 standard amino acids supported in PDB model')
    t=np.arange(len(sequences[0]),dtype=float)
    alpha=np.deg2rad(params.interface_angle/2)
    w0=2*math.pi*params.rise/params.pitch
    w1=2*math.pi/params.periodicity
    delta_a=math.pi-math.pi/7
    shift='abcdefg'.index(params.register)
    register_phase=shift*(4*math.pi/7)-delta_a
    out=[]
    for strand in range(params.strands):
        psi=2*math.pi*strand/params.strands
        angle=w0*t+psi
        theta=w1*t+register_phase
        x=(params.radius_major*np.cos(angle)
           +params.radius_minor*np.cos(angle)*np.cos(theta)
           -params.radius_minor*np.cos(alpha)*np.sin(angle)*np.sin(theta))
        y=(params.radius_major*np.sin(angle)
           +params.radius_minor*np.sin(angle)*np.cos(theta)
           +params.radius_minor*np.cos(alpha)*np.cos(angle)*np.sin(theta))
        # matches v2's unphased minor-helix z offset
        z=params.rise*t-params.radius_minor*np.sin(alpha)*np.sin(w1*t)
        out.append(np.column_stack((x,y,z)))
    return out


def write_ca_pdb(path: str|Path, sequences: list[str], coordinates: list[np.ndarray],
                 *, start_residue: int=1) -> None:
    if len(sequences)!=len(coordinates):raise ValueError('seq/coordinate count mismatch')
    with Path(path).open('w') as f:
        f.write('REMARK   1 COCONUT-NG IDEALIZED C-ALPHA-ONLY PARALLEL MODEL\n')
        f.write('REMARK   2 NO ALL-ATOM ENERGY MINIMIZATION OR STRUCTURE VALIDATION\n')
        serial=0
        for i,(seq,xyz) in enumerate(zip(sequences,coordinates)):
            if len(seq)!=len(xyz):raise ValueError('seq/coordinate length mismatch')
            chain='ABCDEFGHIJKLMNOPQRSTUVWXYZ'[i]
            for j,(aa,point) in enumerate(zip(seq,xyz)):
                serial+=1
                x,y,z=[float(t) for t in point]
                f.write(f'ATOM  {serial:5d}   CA {THREE[aa]:>3} {chain}{j+start_residue:4d}    '
                        f'{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}           C\n')
            f.write('TER\n')
        f.write('END\n')
