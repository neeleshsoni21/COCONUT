"""Heptad-pair frequency and atomic-density features for orientation prediction.

The transformer learns its statistics from its training input and uses
log-likelihoods for the atomic-density scores.
"""
from __future__ import annotations
from collections import defaultdict
from dataclasses import dataclass
import math
import numpy as np
from scipy.special import logsumexp
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.neighbors import KernelDensity
from .data import Dimer, AA

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
CATEGORIES = ("aa","dd","ad","ag","de","ae","dg","ee","gg","eg")
ATOMIC_SCORE = {'A':1,'C':3.5,'D':3,'E':2,'F':3,'G':0,'H':3,
                'I':3.25,'K':2,'L':2.5,'M':2.5,'N':3,'P':4,'Q':2,
                'R':2,'S':2,'T':3,'V':3,'W':3,'Y':3,'X':1,'-':1}

@dataclass(frozen=True)
class HexPair:
    kind: str  # 'ada' or 'dad', based on helix 1 core positions
    core1: str
    core2: str
    edge1: str
    edge2: str

    @property
    def density(self) -> float:
        a = [ATOMIC_SCORE[t] for t in self.core1]
        b = [ATOMIC_SCORE[t] for t in self.core2]
        return float(a[1]+b[1]-(a[0]+b[0]+a[2]+b[2])/2)


def hex_pairs(d: Dimer, orientation: int) -> list[HexPair]:
    """Enumerate overlapping 'ada' and 'dad' three-core-site windows.

    The input sequences remain N->C. Physical second-strand indices are
    reversed for antiparallel geometry.
    """
    if orientation not in (1,-1): raise ValueError('orientation must be 1 or -1')
    s1,h1,s2,h2 = d.seq1,d.hep1,d.seq2,d.hep2
    if orientation==-1:
        # Bound each strand by its first and last core heptad positions.
        ix1=[i for i,c in enumerate(h1) if c in 'ad']
        ix2=[i for i,c in enumerate(h2) if c in 'ad']
        if not ix1 or not ix2: return []
        s1,h1=s1[ix1[0]:ix1[-1]+1],h1[ix1[0]:ix1[-1]+1]
        s2,h2=s2[ix2[0]:ix2[-1]+1],h2[ix2[0]:ix2[-1]+1]
    # Require equal windows so physical correspondence is unambiguous.
    if len(s1)!=len(s2): return []
    n=len(s1)
    core_indices=[i for i,h in enumerate(h1) if h in 'ad']
    out=[]
    for p,q,r in zip(core_indices,core_indices[1:],core_indices[2:]):
        kind=h1[p]+h1[q]+h1[r]
        if kind not in ('ada','dad'): continue
        i1=(p,q,r)
        i2=i1 if orientation==1 else tuple(n-1-i for i in i1)
        expected=(h1[p],h1[q],h1[r]) if orientation==1 else tuple(
            {'a':'d','d':'a'}[h1[i]] for i in i1)
        if any(h2[j]!=want for j,want in zip(i2,expected)):
            continue
        edge1 = (p-1,q+1,r-1) if kind=='ada' else (p+1,q-1,r+1)
        edge2 = edge1 if orientation==1 else tuple(n-1-i for i in edge1)
        def extract(seq,indices):
            return ''.join(seq[i] if 0<=i<len(seq) else '-' for i in indices)
        out.append(HexPair(kind,extract(s1,i1),extract(s2,i2),
                           extract(s1,edge1),extract(s2,edge2)))
    return out


def core_pairs(d: Dimer, orientation: int):
    """Yield oriented (category, aa1, aa2) core pairs for either hypothesis."""
    if len(d.seq1)!=len(d.seq2): return
    n=len(d.seq1)
    for i in range(n):
        j=i if orientation==1 else n-i-1
        h,k=d.hep1[i],d.hep2[j]
        if orientation==1 and h==k and h in 'ad':
            yield h+h,d.seq1[i],d.seq2[j]
        elif orientation==-1 and (h,k) in (('a','d'),('d','a')):
            if h=='a': yield 'ad',d.seq1[i],d.seq2[j]
            else: yield 'ad',d.seq2[j],d.seq1[i]


def pair_counts(d: Dimer, label: int):
    """Yield core and edge residue pairs by directional heptad category."""
    s1,h1,s2,h2=d.seq1,d.hep1,d.seq2,d.hep2
    if len(s1)!=len(s2): return
    n=len(s1)
    def valid(cat,a,b):
        if a in AA and b in AA: yield cat,a,b
    if label==1:
        for i in range(n):
            if s1[i] not in AA or s2[i] not in AA: continue
            if h1[i]=='a' and h2[i]=='a':
                yield from valid('aa',s1[i],s2[i])
                if i>=1:
                    yield from valid('ag',s1[i],s2[i-1])
                    yield from valid('ag',s2[i],s1[i-1])
                if i>=3: yield from valid('eg',s2[i-3],s1[i-1])
                if i>=1 and i+4<n: yield from valid('eg',s2[i+4],s1[i-1])
            if h1[i]=='d' and h2[i]=='d':
                yield from valid('dd',s1[i],s2[i])
                if i+1<n:
                    yield from valid('de',s1[i],s2[i+1])
                    yield from valid('de',s2[i],s1[i+1])
                if i+3<n: yield from valid('eg',s1[i+1],s2[i+3])
                if i>=4 and i+1<n: yield from valid('eg',s1[i+1],s2[i-4])
    else:
        idx1=[i for i,v in enumerate(h1) if v in 'ad']
        idx2=[i for i,v in enumerate(h2) if v in 'ad']
        if not idx1 or not idx2:return
        s1=s1[idx1[0]:idx1[-1]+1]; h1=h1[idx1[0]:idx1[-1]+1]
        s2=s2[idx2[0]:idx2[-1]+1]; h2=h2[idx2[0]:idx2[-1]+1]
        if len(s1)!=len(s2):return
        n=len(s1)
        for i in range(n):
            j=n-i-1
            if s1[i] not in AA or s2[j] not in AA:continue
            if h1[i]=='a' and h2[j]=='d':
                yield from valid('ad',s1[i],s2[j])
                if i>=1: yield from valid('dg',s2[j],s1[i-1])
                if j+1<n: yield from valid('ae',s1[i],s2[j+1])
                if i>=1 and j+3<n: yield from valid('gg',s1[i-1],s2[j+3])
                if i>=1 and j>=4: yield from valid('gg',s1[i-1],s2[j-4])
            if h1[i]=='d' and h2[j]=='a':
                yield from valid('ad',s2[j],s1[i])
                if i+1<n: yield from valid('ae',s2[j],s1[i+1])
                if j>=1: yield from valid('dg',s1[i],s2[j-1])
                if j>=3 and i+1<n: yield from valid('ee',s1[i+1],s2[j-3])
                if i+1<n and j+4<n: yield from valid('ee',s1[i+1],s2[j+4])


ADS_WINDOW_NAMES = ('AP_ada_count', 'AP_dad_count', 'P_ada_count', 'P_dad_count')
ADS_PATTERN_NAMES = ('AP_a_minus_d_contrast', 'AP_mean_packing_step',
                     'P_a_minus_d_contrast', 'P_mean_packing_step')


def ads_window_features(dimers, *, include_pattern):
    """Count valid hexes and optionally measure phased contrast and packing uniformity."""
    rows = []
    for dimer in dimers:
        counts, pattern = [], []
        for orientation in (-1, 1):
            windows = hex_pairs(dimer, orientation)
            ada = sum(window.kind == 'ada' for window in windows)
            counts.extend((ada, len(windows) - ada))
            if not include_pattern:
                continue
            if not windows:
                pattern.extend((0., 0.))
                continue
            # In 'dad' windows the center is an a contact, and in 'ada' it is a d contact.
            contrast = [(1 if window.kind == 'dad' else -1) * window.density for window in windows]
            steps = []
            for window in windows:
                first, center, last = [ATOMIC_SCORE[a] + ATOMIC_SCORE[b]
                                       for a, b in zip(window.core1, window.core2)]
                steps.append((abs(center - first) + abs(center - last)) / 2)
            pattern.extend((np.mean(contrast), np.mean(steps)))
        rows.append(counts + pattern)
    width = len(ADS_WINDOW_NAMES) + (len(ADS_PATTERN_NAMES) if include_pattern else 0)
    return np.asarray(rows, dtype=float).reshape(-1, width)


def fit_ads_densities(dimers, labels, *, pool_antiparallel=True):
    """Fit ADS densities to distinct hex pairs within each orientation and phase."""
    samples = {(orientation, kind): [] for orientation in (1, -1) for kind in ('ada', 'dad')}
    seen = {key: set() for key in samples}
    for dimer, label in zip(dimers, labels):
        orientation = int(label)
        for window in hex_pairs(dimer, orientation):
            group = (orientation, window.kind)
            key = tuple(sorted((window.core1 + window.edge1, window.core2 + window.edge2)))
            if key in seen[group]:
                continue
            seen[group].add(key)
            samples[group].append(window.density)

    if pool_antiparallel:
        # Exchanging the antiparallel strands interchanges ada and dad at the same contacts.
        pooled = samples[-1, 'ada'] + samples[-1, 'dad']
        samples[-1, 'ada'] = samples[-1, 'dad'] = pooled

    kdes = {}
    for key, values in samples.items():
        kdes[key] = None
        if len(values) >= 2:
            arr = np.asarray(values, dtype=float).reshape(-1, 1)
            kdes[key] = KernelDensity(kernel='gaussian', bandwidth='scott').fit(arr)
    return samples, kdes


class CoiledCoilFeatures(BaseEstimator, TransformerMixin):
    """Fit supervised coiled-coil distributions, then transform sequence pairs.

    This sklearn transformer MUST be nested inside Pipeline and cross-validation
    so fit() cannot inspect validation structures. The default 122 inputs
    include two orientation scores, 112 position-specific frequencies, and
    eight ADS packing and window-count features.
    """
    # Defaults for loaded transformers saved before these options were stored.
    pool_antiparallel_ads = True
    include_ads_pattern = False

    def __init__(self, slots: int = 28, smoothing: float = 1e-20, use_kde_likelihood: bool = True,
                 pool_antiparallel_ads: bool = True, include_ads_pattern: bool = True):
        self.slots=slots
        self.smoothing=smoothing
        self.use_kde_likelihood=use_kde_likelihood
        self.pool_antiparallel_ads=pool_antiparallel_ads
        self.include_ads_pattern=include_ads_pattern

    def fit(self, X, y=None):
        data=list(X)
        if y is None:
            y=[d.label for d in data]
        if len(y)!=len(data) or any(int(v) not in (1,-1) for v in y):
            raise ValueError('fit requires known parallel/antiparallel labels')
        if self.slots<1 or self.smoothing<=0:
            raise ValueError('slots must be positive and smoothing > 0')
        self.categories_=CATEGORIES
        self.counts_={cat:defaultdict(float) for cat in CATEGORIES}
        from collections import Counter
        counts=Counter(int(a) for a in y)
        # Use equal orientation priors for the feature likelihoods.
        self.priors_={1:0.5,-1:0.5}
        for d,cl in zip(data,y):
            cl=int(cl)
            for cat,a,b in pair_counts(d,cl):
                self.counts_[cat][(a,b)]+=1.
        self.frequencies_={}
        for cat in CATEGORIES:
            freq=self.counts_[cat]
            total=sum(freq.values())
            denom=total+400*self.smoothing
            self.frequencies_[cat]={(a,b):(freq.get((a,b),0.)+self.smoothing)/denom
                                    for a in AA_ORDER for b in AA_ORDER}
            if cat in ('aa','dd','ee','gg','eg'):
                # Sum both directions off the diagonal for symmetric pairs.
                src=self.frequencies_[cat].copy()
                for a in AA_ORDER:
                    for b in AA_ORDER:
                        if a!=b:self.frequencies_[cat][(a,b)]=src[(a,b)]+src[(b,a)]
        density, self.kde_ = fit_ads_densities(data, y, pool_antiparallel=self.pool_antiparallel_ads)
        self.training_stats_={'dimers':len(data),'parallel':counts[1],
                              'antiparallel':counts[-1],
                              'unique_hexes':{f'{cl}_{k}':len(v) for (cl,k),v in density.items()}}
        return self

    def _freq(self,cat,a,b):
        if a not in AA or b not in AA:return 1e-8
        return self.frequencies_[cat][(a,b)]

    def _hex_edge_values(self,h,orientation):
        a,b,c,d=h.core1,h.core2,h.edge1,h.edge2
        if orientation==1 and h.kind=='ada':
            return [self._freq('de',a[1],d[1]),self._freq('de',b[1],c[1])]
        if orientation==1:
            return [self._freq('ag',a[1],d[1]),self._freq('ag',b[1],c[1])]
        if h.kind=='ada':
            return [self._freq('dg',a[1],d[1]),self._freq('ae',b[1],c[1])]
        return [self._freq('ae',a[1],d[1]),self._freq('dg',b[1],c[1])]

    def _log_scores(self,d,orientation):
        values=[[],[]]
        for cat,a,b in core_pairs(d,orientation):
            if orientation==1:values[0 if cat=='aa' else 1].append(self._freq(cat,a,b))
        if orientation==-1:
            n=len(d.seq1)
            for i in range(n):
                j=n-i-1
                if d.hep1[i]=='a' and d.hep2[j]=='d':
                    values[0].append(self._freq('ad',d.seq1[i],d.seq2[j]))
                elif d.hep1[i]=='d' and d.hep2[j]=='a':
                    values[1].append(self._freq('ad',d.seq2[j],d.seq1[i]))
        terms=values[0]+values[1]
        hexes=hex_pairs(d,orientation)
        for h in hexes:
            terms.extend(self._hex_edge_values(h,orientation))
            kde=self.kde_[(orientation,h.kind)]
            if kde is not None and getattr(self, "use_kde_likelihood", True):
                terms.append(math.exp(float(kde.score_samples([[h.density]])[0])))
        if not terms or not hexes:
            return -10000.0,values
        return sum(math.log(max(x,1e-300)) for x in terms),values

    def transform(self, X):
        if not hasattr(self,'frequencies_'):
            raise RuntimeError('fit transformer before transform')
        if self.include_ads_pattern:
            X = list(X)
        rows=[]
        for d in X:
            ap,vals_ap=self._log_scores(d,-1)
            pa,vals_pa=self._log_scores(d,1)
            lp=math.log(self.priors_[1])+pa
            la=math.log(self.priors_[-1])+ap
            posterior=np.exp(np.array([la,lp])-logsumexp([la,lp]))
            # A 0.5 value is explicitly neutral when neither hypothesis
            # yields a hex-pair; avoid false certainty from missing evidence.
            if ap<=-10000 and pa<=-10000: posterior[:]=0.5
            def padded(v):
                return (v[:self.slots]+[0.0]*max(self.slots-len(v),0))
            row=list(posterior)+padded(vals_pa[0])+padded(vals_pa[1])+\
                padded(vals_ap[0])+padded(vals_ap[1])
            rows.append(row)
        features = np.array(rows,dtype=float).reshape(-1,2+4*self.slots)
        if self.include_ads_pattern:
            return np.column_stack((features, ads_window_features(X, include_pattern=True)))
        return features

    def get_feature_names_out(self,input_features=None):
        names = ['likelihood_AP','likelihood_P'] + [f'{cl}_{pos}_{i}' for cl,pos in
                 [('P','a'),('P','d'),('AP','a'),('AP','d')] for i in range(self.slots)]
        if self.include_ads_pattern:
            names.extend((*ADS_WINDOW_NAMES, *ADS_PATTERN_NAMES))
        return np.array(names,dtype=object)
