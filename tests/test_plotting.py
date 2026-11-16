"""Plotting never fits/scorers model; it only reads existing data/TSV."""
from pathlib import Path
import csv
import pytest

pytest.importorskip('matplotlib')
from coconut.plotting import (plot_alignment, plot_heatmaps, plot_density,
                              plot_dataset, plot_validation, plot_importance)
from coconut.cli import build_parser

ROOT=Path(__file__).resolve().parents[1]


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


def test_dataset_plots(tmp_path):
    data=ROOT/'data/ccplus_legacy'
    for output in (plot_dataset(data,tmp_path/'dataset.png'),
                   plot_density(data,tmp_path/'density.png'),
                   *plot_heatmaps(data,tmp_path/'heatmaps')):
        assert output.exists() and output.stat().st_size>2000
    assert (tmp_path/'heatmaps'/'residue_pair_frequencies.tsv').exists()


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
