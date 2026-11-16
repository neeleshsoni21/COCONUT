"""Validated CC+ legacy dataset loading and the public TSV interchange format."""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import csv
from collections import OrderedDict

AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
HEPTADS = "abcdefg"

@dataclass(frozen=True)
class Dimer:
    """Strand sequences and heptads must both run N to C (even for antiparallel).

    label: 1 parallel, -1 antiparallel, None for prediction.  A structural
    dataset's second strand must NOT be pre-reversed; the feature engine
    reverses physical correspondence when evaluating antiparallel hypotheses.
    """
    id: str
    seq1: str
    hep1: str
    seq2: str
    hep2: str
    label: int | None = None
    group: str | None = None

    def __post_init__(self):
        for s,h in ((self.seq1,self.hep1),(self.seq2,self.hep2)):
            if not s or len(s) != len(h):
                raise ValueError(f"{self.id}: sequence/heptad lengths must match and be nonzero")
            if any(c not in AA and c != 'X' for c in s):
                raise ValueError(f"{self.id}: unsupported residue in {s!r}")
            if any(c not in HEPTADS for c in h):
                raise ValueError(f"{self.id}: heptads must contain a-g only")
        if self.label not in (1, -1, None):
            raise ValueError("label must be +1 (parallel), -1 (antiparallel), or None")

    @property
    def pdb_group(self) -> str:
        return self.group or self.id.split("_")[0]


def is_contiguous(heptads: str) -> bool:
    return all((HEPTADS.index(a)+1)%7 == HEPTADS.index(b)
               for a,b in zip(heptads,heptads[1:]))


def _trim_like_v2(rec: Dimer) -> Dimer:
    """Keep legacy terminal trimming for apples-to-apples dataset inclusion.

    IMPORTANT: historical trimming uses known label and is therefore
    appropriate only for the *structural input dataset*, not for blind input.
    """
    a,b,c,d = rec.seq1,rec.hep1,rec.seq2,rec.hep2
    if b[0] == 'a' and b[-1] != 'd':
        if rec.label == 1: a,b,c,d = a[:-4],b[:-4],c[:-4],d[:-4]
        else: a,b,c,d = a[:-4],b[:-4],c[4:],d[4:]
    elif b[0] == 'd' and b[-1] != 'a':
        if rec.label == 1: a,b,c,d = a[:-3],b[:-3],c[:-3],d[:-3]
        else: a,b,c,d = a[:-3],b[:-3],c[3:],d[3:]
    return Dimer(rec.id,a,b,c,d,rec.label,rec.group)


def read_ccplus(directory: str | Path, *, max_redundancy: float = 35,
                min_length: int = 11, max_length: int = 100,
                legacy_trim: bool = False) -> list[Dimer]:
    """Read bundled eight CC+ legacy two-strand files (sequence identity cutoff).

    Records represent two adjacent source lines; follows v2's first-two per
    <pdb>_<coiledcoilID> grouping and duplicate-key merge precedence.
    """
    directory=Path(directory)
    if not directory.is_dir(): raise FileNotFoundError(directory)
    collected: OrderedDict[str,Dimer] = OrderedDict()
    for orientation in ("parallel", "antiparallel"):
        entries: OrderedDict[str, list[tuple[str,str]]] = OrderedDict()
        for pairing in ("homo_SC","homo_DC","hete_SC","hete_DC"):
            path=directory/f"{orientation}_dimers_redundant_{pairing}.txt"
            if not path.exists(): raise FileNotFoundError(path)
            local: OrderedDict[str,list[tuple[str,str]]] = OrderedDict()
            for lineno,line in enumerate(path.read_text().splitlines(),1):
                if not line.strip() or line.startswith('#'): continue
                row=line.split('\t')
                if len(row)<5: raise ValueError(f"{path}:{lineno}: five columns expected")
                try: redundancy=float(row[4].strip('%'))
                except ValueError: raise ValueError(f"{path}:{lineno}: bad redundancy") from None
                if redundancy>max_redundancy: continue
                ident='_'.join(row[0].split('_')[:2])
                if len(local.get(ident,[]))<2:
                    local.setdefault(ident,[]).append((row[2].strip(),row[3].strip()))
            entries.update(local)  # matches legacy dict merge precedence
        label=1 if orientation=="parallel" else -1
        for ident,parts in entries.items():
            if len(parts)!=2: continue
            (s1,h1),(s2,h2)=parts
            if not min_length<=len(s1)<=max_length or not min_length<=len(s2)<=max_length:
                continue
            if len(s1)!=len(s2) or not is_contiguous(h1) or not is_contiguous(h2):
                continue
            if any(s[i]=='X' for s,h in parts for i,t in enumerate(h) if t in 'adeg'):
                continue
            rec=Dimer(ident,s1,h1,s2,h2,label,ident.split('_')[0])
            if legacy_trim: rec=_trim_like_v2(rec)
            # legacy P and AP merges are keyed by id; AP overwrites P if same key
            collected[ident]=rec
    return list(collected.values())


def read_dimers_tsv(path: str | Path, *, require_labels: bool = False) -> list[Dimer]:
    """Input TSV header: id seq1 hep1 seq2 hep2 [label] [group]."""
    out=[]
    with Path(path).open(newline='') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            label=row.get('label','').strip().lower()
            y={'parallel':1,'p':1,'1':1,'antiparallel':-1,'ap':-1,'-1':-1,'':None}.get(label,'invalid')
            if y=='invalid': raise ValueError(f"Invalid label {label!r}")
            if require_labels and y is None: raise ValueError(f"Missing label for {row.get('id')}")
            out.append(Dimer(row['id'],row['seq1'].upper(),row['hep1'].lower(),
                             row['seq2'].upper(),row['hep2'].lower(),y,
                             row.get('group') or None))
    if not out: raise ValueError('No dimers found')
    return out


def write_dimers_tsv(dimers: list[Dimer], path: str | Path) -> None:
    with Path(path).open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['id','seq1','hep1','seq2','hep2','label','group'])
        for d in dimers:
            w.writerow([d.id,d.seq1,d.hep1,d.seq2,d.hep2,d.label or '',d.pdb_group])
