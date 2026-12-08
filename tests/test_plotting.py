"""Plotting never fits/scorers model; it only reads existing data/TSV."""
from pathlib import Path
import csv
import numpy as np
import pytest

pytest.importorskip('matplotlib')
from matplotlib.colors import SymLogNorm
from scipy.stats import ttest_ind
from coconut import plotting
from coconut.plotting import (plot_alignment, plot_heatmaps, plot_density,
                              plot_dataset, plot_validation, plot_importance)
from coconut.cli import build_parser
from coconut.data import read_ccplus
from coconut.features import CoiledCoilFeatures, fit_ads_densities

ROOT=Path(__file__).resolve().parents[1]


def test_importance_labels_each_input_and_keeps_ads_visible(tmp_path, monkeypatch):
    source = tmp_path / 'importance.tsv'
    source.write_text(
        'feature\tbalanced_accuracy_drop_mean\tbalanced_accuracy_drop_sd\n'
        'AP_d_0\t0.07\t0.01\nAP_a_1\t0.06\t0.01\n'
        'P_d_2\t0.05\t0.01\n'
        'ADS_AP\t0.01\t0.01\nADS_P\t0.00\t0.01\n'
    )
    figures = []
    save = plotting._save

    def capture(fig, output, dpi):
        figures.append(fig)
        return save(fig, output, dpi)

    monkeypatch.setattr(plotting, '_save', capture)
    plot_importance(source, tmp_path / 'importance.svg', top=2, include_ads=True)
    axis, = figures[0].axes
    assert [label.get_text() for label in axis.get_yticklabels()] == [
        'Pairwise amino acid frequency (antiparallel d–a, slot 0)',
        'Pairwise amino acid frequency (antiparallel a–d, slot 1)',
        'ADS KDE likelihood (antiparallel)',
        'ADS KDE likelihood (parallel)',
    ]
    assert len(axis.patches) == 4
    assert len({bar.get_facecolor() for bar in axis.patches}) == 1


def test_plot_subcommands_and_alignment(tmp_path):
    p=build_parser()
    assert p.parse_args(['plot','alignment','--input','x.tsv','--out','x.png']).plot_type=='alignment'
    t=tmp_path/'windows.tsv'
    with t.open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(['orientation','start1','end1','start2','end2','score'])
        writer.writerow(['parallel',10,27,20,37,.95])
        writer.writerow(['antiparallel',10,27,20,37,.05])
    out=plot_alignment(t,tmp_path/'alignment.png')
    assert out.exists() and out.stat().st_size>2000
    with pytest.raises(ValueError,match='score'):
        bad=tmp_path/'bad.tsv'
        bad.write_text('orientation\tstart1\tend1\tstart2\tend2\tscore\nparallel\t10\t27\t20\t37\t100\n')
        plot_alignment(bad,tmp_path/'bad.png')


def test_dataset_plots(tmp_path, monkeypatch):
    figures = {}
    save = plotting._save

    def capture(fig, output, dpi):
        figures[Path(output).stem] = fig
        return save(fig, output, dpi)

    monkeypatch.setattr(plotting, '_save', capture)
    data=ROOT/'data/ccplus_legacy'
    for output in (plot_dataset(data,tmp_path/'dataset.png'),
                   plot_density(data,tmp_path/'density.png'),
                   *plot_heatmaps(data,tmp_path/'heatmaps')):
        assert output.exists() and output.stat().st_size>2000
    for axis in figures['dataset'].axes:
        assert [bars.patches[0].get_label().split(' (')[0] for bars in axis.containers] == [
            'Antiparallel', 'Parallel',
        ]

    with (tmp_path/'heatmaps'/'residue_pair_frequencies.tsv').open() as stream:
        frequencies = {(row['orientation'], row['pair_type'], row['aa1'], row['aa2']): float(row['frequency'])
                       for row in csv.DictReader(stream, delimiter='\t')}

    density = figures['density'].axes[0]
    assert len(density.collections) == 4
    assert [text.get_text() for text in density.get_legend().get_texts()] == [
        'Antiparallel ada-dad', 'Antiparallel dad-ada', 'Parallel ada', 'Parallel dad',
    ]
    records = read_ccplus(data)
    features = CoiledCoilFeatures(pool_antiparallel_ads=False).fit(records)
    groups = ((-1, 'ada'), (-1, 'dad'), (1, 'ada'), (1, 'dad'))
    for line, key in zip(density.lines, groups, strict=True):
        expected = np.exp(features.kde_[key].score_samples(line.get_xdata()[:, None]))
        np.testing.assert_allclose(line.get_ydata(), expected)

    with (tmp_path / 'density_pairwise_ttests.tsv').open() as stream:
        comparisons = list(csv.DictReader(stream, delimiter='\t'))
    assert len(comparisons) == 6
    assert len({frozenset([row['group_1'], row['group_2']]) for row in comparisons}) == 6
    samples, _ = fit_ads_densities(records, [d.label for d in records], pool_antiparallel=False)
    by_label = {line.get_label(): samples[key] for line, key in zip(density.lines, groups, strict=True)}
    for row in comparisons:
        a, b = by_label[row['group_1']], by_label[row['group_2']]
        expected = ttest_ind(a, b, equal_var=False)
        assert (int(row['n_1']), int(row['n_2'])) == (len(a), len(b))
        np.testing.assert_allclose(float(row['t_statistic']), expected.statistic, rtol=1e-12)
        np.testing.assert_allclose(float(row['p_value']), expected.pvalue, rtol=1e-12, atol=0)
    ordered = sorted(comparisons, key=lambda row: float(row['p_value']))
    raw = np.array([float(row['p_value']) for row in ordered])
    adjusted = np.minimum(1, np.maximum.accumulate(np.arange(6, 0, -1) * raw))
    np.testing.assert_allclose([float(row['p_holm']) for row in ordered], adjusted, rtol=1e-12, atol=0)

    norms = []
    residue_order = 'AVILMFYWGPSTCNQHKRDE'
    for orientation, pairs in [('parallel', ('aa', 'dd', 'eg', 'ag', 'de')),
                               ('antiparallel', ('ad', 'ee', 'gg', 'ae', 'dg'))]:
        figure = figures[f'{orientation}_residue_heatmaps']
        panels = [axis for axis in figure.axes if axis.images]
        assert len(panels) == 5
        for axis, pair in zip(panels, pairs):
            assert axis.get_xlabel() == f'Residue at heptad {pair[0]}'
            assert axis.get_ylabel() == f'Residue at heptad {pair[1]}'
            assert ''.join(t.get_text() for t in axis.get_xticklabels()) == residue_order
            assert ''.join(t.get_text() for t in axis.get_yticklabels()) == residue_order
            assert len(axis.lines) == 10  # Five chemical boundaries on each axis.
            image = axis.images[0]
            assert image.get_cmap().name == 'YlGnBu'
            assert image.get_array().tolist() == [
                [frequencies[orientation, pair, aa1, aa2] for aa1 in residue_order]
                for aa2 in residue_order
            ]
            norms.append(image.norm)
    assert isinstance(norms[0], SymLogNorm) and norms[0].linthresh == 1e-4
    assert all(norm is norms[0] for norm in norms)


def test_validation_and_importance(tmp_path):
    oof=tmp_path/'oof.tsv'
    oof.write_text('id\tlabel\tp_parallel\n1a_0\t-1\t0.1\n1b_0\t1\t0.9\n1c_0\t1\t0.3\n1d_0\t-1\t0.6\n')
    output=plot_validation(oof,tmp_path/'validation')
    assert len(output)==3
    assert all(x.exists() for x in output)
    assert (tmp_path/'validation'/'plot_validation_provenance.json').exists()
    importance=tmp_path/'importance.tsv'
    importance.write_text('feature\tbalanced_accuracy_drop_mean\tbalanced_accuracy_drop_sd\nf1\t0.05\t0.01\nf2\t0.02\t0.005\n')
    assert plot_importance(importance,tmp_path/'importance.png').exists()
