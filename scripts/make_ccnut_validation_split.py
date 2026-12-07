#!/usr/bin/env python3
"""Create a grouped train/held-out split for COCONUT.

This is an INTERNAL hold-out split, NOT a truly external dataset.
Supply a TSV made by `python run.py prepare`. Pass `--clusters` with the
output of `python run.py cluster` to keep sequence clusters together.

Example:
  python scripts/make_ccnut_validation_split.py \
    --input results/holdout/all_dimers.tsv --clusters results/holdout/clusters.tsv \
    --out-dir results/holdout \
    --test-size 0.2 --seed 42
"""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

from sklearn.model_selection import GroupShuffleSplit

COLUMNS = ('id', 'seq1', 'hep1', 'seq2', 'hep2', 'label', 'group')


def read_rows(path: Path):
    with path.open(newline='', encoding='utf-8') as file:
        reader = csv.DictReader(file, delimiter='\t')
        if reader.fieldnames is None or not set(COLUMNS).issubset(reader.fieldnames):
            raise ValueError(f'Expected tab-delimited columns: {", ".join(COLUMNS)}')
        rows = list(reader)
    if not rows:
        raise ValueError('Empty input table')
    ids = [r['id'].strip() for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError('Duplicate IDs in input dataset')
    for r in rows:
        if r['label'].strip().lower() not in {'parallel', 'antiparallel', '1', '-1', 'p', 'ap'}:
            raise ValueError(f"Bad orientation label for {r['id']}: {r['label']!r}")
        if not r['group'].strip():
            raise ValueError(f"Missing group for {r['id']}")
        if len(r['seq1']) != len(r['hep1']) or len(r['seq2']) != len(r['hep2']):
            raise ValueError(f"Sequence/heptad length mismatch for {r['id']}")
        if len(r['seq1']) != len(r['seq2']):
            raise ValueError(f"Two strands must have equal length: {r['id']}")
    return rows


def count_labels(rows):
    labels = [('parallel' if r['label'].strip().lower() in {'parallel', '1', 'p'}
               else 'antiparallel') for r in rows]
    return Counter(labels)


def read_cluster_groups(path, records):
    groups = {}
    with path.open(newline='', encoding='utf-8') as file:
        reader = csv.DictReader(file, delimiter='\t')
        if not {'id', 'sequence_cluster'}.issubset(reader.fieldnames or ()):
            raise ValueError('Expected id and sequence_cluster columns from run.py cluster')
        for row in reader:
            identifier, group = row['id'], row['sequence_cluster']
            if identifier in groups or not group or not group.strip():
                raise ValueError(f'Invalid cluster assignment for {identifier!r}')
            groups[identifier] = group
    if groups.keys() != {row['id'] for row in records}:
        raise ValueError('The cluster assignments must cover exactly the input dimer IDs')
    return [groups[row['id']] for row in records]


def write_rows(path, rows):
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS, delimiter='\t')
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row[c] for c in COLUMNS})


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input', required=True, type=Path)
    ap.add_argument('--clusters', type=Path, help='optional TSV output from run.py cluster')
    ap.add_argument('--out-dir', default=Path('data/heldout_split'), type=Path)
    ap.add_argument('--test-size', type=float, default=0.20)
    ap.add_argument('--seed', type=int, default=42)
    args = ap.parse_args()
    if not 0.05 <= args.test_size <= 0.5:
        ap.error('--test-size must be between 0.05 and 0.5')
    records = read_rows(args.input)
    groups = (read_cluster_groups(args.clusters, records) if args.clusters
              else [r['group'].strip() for r in records])
    split = GroupShuffleSplit(n_splits=1, test_size=args.test_size, random_state=args.seed)
    train_indices, test_indices = next(split.split(records, groups=groups))
    train = [records[i] for i in train_indices]
    test = [records[i] for i in test_indices]
    train_groups = {groups[i] for i in train_indices}
    test_groups = {groups[i] for i in test_indices}
    assert not train_groups.intersection(test_groups)
    if len(count_labels(train)) < 2 or len(count_labels(test)) < 2:
        raise RuntimeError('A split contains only one orientation class. Try another --seed.')
    args.out_dir.mkdir(parents=True, exist_ok=True)
    train_path = args.out_dir / 'train_dimers.tsv'
    test_path = args.out_dir / ('heldout_dimers.tsv' if args.clusters else 'external_validation.tsv')
    manifest = args.input.with_name(args.input.name + '.provenance.json')
    provenance = json.loads(manifest.read_text()) if manifest.is_file() else None
    for path, subset in ((train_path, train), (test_path, test)):
        write_rows(path, subset)
        sidecar = path.with_name(path.name + '.provenance.json')
        if provenance is None:
            sidecar.unlink(missing_ok=True)
        else:
            sidecar.write_text(json.dumps({**provenance, 'split_from': str(args.input),
                                           'n_dimers': len(subset)}, indent=2) + '\n')
    print('Internal holdout from the supplied dataset.')
    print(f'Training: {train_path} | {len(train)} dimers | {len(train_groups)} groups | {dict(count_labels(train))}')
    print(f'Held-out: {test_path} | {len(test)} dimers | {len(test_groups)} groups | {dict(count_labels(test))}')
    print('Overlapping groups: 0')
    print(f'Train on {train_path.name}, then evaluate the saved model on {test_path.name}.')


if __name__ == '__main__':
    main()
