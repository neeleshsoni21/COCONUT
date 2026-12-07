"""Conservative, *ungapped* sequence-similarity components for paired coiled coils.

This is not a general protein-homology detector or MMseqs2 replacement. Each
coiled-coil chain is a short contiguous helix; we test ungapped overlap identity
with a coverage constraint. A pair of dimers are linked if ANY strand is similar,
plus all records from the same original PDB are linked. Transitive components
are inseparable in cross-validation. See the validation commands in README.md.
"""
from __future__ import annotations
from collections import defaultdict, Counter
from dataclasses import dataclass
from math import ceil
from typing import Iterable
from .data import Dimer


class _UnionFind:
    def __init__(self, n: int):
        self.parent = list(range(n))
        self.size = [1]*n
    def find(self,x: int) -> int:
        while self.parent[x]!=x:
            self.parent[x]=self.parent[self.parent[x]]
            x=self.parent[x]
        return x
    def union(self,a:int,b:int) -> bool:
        a,b=self.find(a),self.find(b)
        if a==b:return False
        if self.size[a]<self.size[b]:a,b=b,a
        self.parent[b]=a;self.size[a]+=self.size[b]
        return True


def overlaps_at_identity(a: str, b: str, *, identity: float=.70,
                         coverage: float=.80, min_aligned: int=11) -> bool:
    """Is any ungapped overlap long enough and identical enough?

    Coverage is aligned overlap / shorter-sequence length, not union length.
    Terminal overhangs are permitted; internal indels are NOT recognized.
    """
    if not (0 < identity <= 1) or not (0 < coverage <= 1) or min_aligned < 1:
        raise ValueError('identity and coverage must be in (0,1], min_aligned >= 1')
    a=a.upper();b=b.upper();m,n=len(a),len(b)
    required=max(min_aligned,ceil(coverage*min(m,n)))
    if required>min(m,n):return False
    # A shift of b relative to a. Iteration starts at the longest overlaps.
    for shift in range(-n+required,m-required+1):
        ai=max(0,shift);bi=max(0,-shift)
        overlap=min(m-ai,n-bi)
        if overlap<required:continue
        min_matches=ceil(identity*overlap-1e-12)
        matches=0
        for k in range(overlap):
            if a[ai+k]==b[bi+k]:
                matches+=1
            elif matches+overlap-k-1<min_matches:
                break
        if matches>=min_matches:return True
    return False


def _seed_length(identity: float, min_aligned: int, max_length: int=100) -> int:
    """Choose provably lossless exact-kmer seed for an ungapped identity test.

    A length-L alignment with no run of k matches can have at most
    L-ceil((L-k+1)/k) matches. Verify for *every* possible L >= min_aligned.
    For low identity thresholds, k=1: slow but still exhaustive.
    """
    # Check finite lengths needed for the bundled CC+ sequences (<=100).
    for k in (4,3,2):
        if all(ceil(identity*length-1e-12) >
               length - (length // k) for length in range(min_aligned,max_length+1)):
            return k
    return 1


@dataclass
class SequenceClusters:
    ids: list[str]
    summary: dict
    evidence: dict


def cluster_dimers(records: list[Dimer], *, identity: float=.70,
                   coverage: float=.80, min_aligned: int=11) -> SequenceClusters:
    """Link records by any-strand similarity, PDB ID, or supplied group.

    Exact-kmer candidate generation is lossless for the selected identity and
    overlap thresholds up to max 100 residues, per `_seed_length`.
    """
    if not records:raise ValueError('No dimers supplied')
    if not (0<identity<=1) or not (0<coverage<=1) or min_aligned<1:
        raise ValueError('Invalid identity / coverage / min_aligned')
    uf=_UnionFind(len(records))
    pdb_first={}
    group_first={}
    pdb_links=0
    group_links=0
    for i,d in enumerate(records):
        prefix=d.id.split('_',1)[0]
        is_pdb_id=len(prefix)==4 and prefix[0].isdigit() and prefix.isalnum()
        name=prefix.lower() if is_pdb_id else d.pdb_group
        pdb_links+=int(uf.union(i,pdb_first.setdefault(name,i)))
        if d.group:
            group_links+=int(uf.union(i,group_first.setdefault(d.group,i)))
    seq_to_record=defaultdict(list)
    for i,d in enumerate(records):
        for s in (d.seq1,d.seq2):seq_to_record[s].append(i)
    unique_seqs=sorted(seq_to_record)
    exact_links=0
    for _,refs in seq_to_record.items():
        first=refs[0]
        for other in refs[1:]:exact_links+=int(uf.union(first,other))
    k=_seed_length(identity,min_aligned,max(map(len,unique_seqs)))
    index=defaultdict(list)
    for i,s in enumerate(unique_seqs):
        if len(s)<min_aligned:continue
        for mer in set(s[j:j+k] for j in range(len(s)-k+1)):
            index[mer].append(i)
    candidates=set()
    for bucket in index.values():
        for t,i in enumerate(bucket):
            for j in bucket[t+1:]:candidates.add((i,j))
    similar_pairs=0;similar_links=0;tested=0
    for i,j in sorted(candidates):
        a,b=unique_seqs[i],unique_seqs[j]
        if a==b:continue
        if min(len(a),len(b))<min_aligned:continue
        tested+=1
        if overlaps_at_identity(a,b,identity=identity,coverage=coverage,
                                min_aligned=min_aligned):
            similar_pairs+=1
            one=seq_to_record[a][0];two=seq_to_record[b][0]
            similar_links+=int(uf.union(one,two))
    components=defaultdict(list)
    for i in range(len(records)):components[uf.find(i)].append(i)
    # Stable IDs irrespective of internal union/find root order.
    by_comp={root:'seq_' + min(records[i].id for i in member).replace('/','_')
             for root,member in components.items()}
    ids=[by_comp[uf.find(i)] for i in range(len(records))]
    sizes=sorted((len(x) for x in components.values()),reverse=True)
    group_classes=Counter()
    for member in components.values():
        labels={records[i].label for i in member}
        group_classes['mixed' if len(labels)>1 else str(next(iter(labels)))]+=1
    summary={'n_dimers':len(records),'n_pdbs':len(pdb_first),
             'n_unique_strand_sequences':len(unique_seqs),
             'identity':identity,'coverage_shorter':coverage,
             'minimum_aligned_residues':min_aligned,
             'method':'ungapped overlap identity; transitive components; both strands and PDB-linked',
             'seed_kmer_length':k,'n_candidate_pairs':len(candidates),
             'n_pairs_tested':tested,'n_similar_sequence_pairs':similar_pairs,
             'n_clusters':len(components), 'largest_cluster':sizes[0],
             'top_cluster_sizes':sizes[:15],
             'n_clusters_with_mixed_labels':group_classes.get('mixed',0),
             'pdb_unions':pdb_links,'supplied_group_unions':group_links,
             'exact_sequence_unions':exact_links,
             'similarity_unions':similar_links}
    return SequenceClusters(ids,summary,{'component_sizes':sizes})


def holdout_cluster_audit(train: list[Dimer], test: list[Dimer], **kwargs) -> dict:
    """Count holdout dimers linked to training by the sequence grouping rules."""
    records=list(train)+list(test)
    result=cluster_dimers(records,**kwargs)
    train_set=set(result.ids[:len(train)])
    leaked=[d.id for d,c in zip(test,result.ids[len(train):]) if c in train_set]
    return {'train_n':len(train),'holdout_n':len(test),
            'holdout_dimers_linked_to_training':len(leaked),
            'holdout_fraction_linked':len(leaked)/len(test) if test else None,
            'holdout_linked_ids':leaked,
            'clustering':result.summary,
            'warning':'This audit only detects the defined ungapped overlap criterion, not all homology.'}
