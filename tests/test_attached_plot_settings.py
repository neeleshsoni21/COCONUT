"""Regression tests against settings in the user's original CoconutClass.py."""
import numpy as np
import pytest

matplotlib = pytest.importorskip('matplotlib')
pytest.importorskip('seaborn')
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm, to_rgba
from coconut.manuscript_plots import (
    AA, attached_plot_style, attached_heatmap_figure,
    attached_dataset_figure,
)


def test_attached_heatmap_style():
    with attached_plot_style():
        fig=attached_heatmap_figure(np.full((20,20),0.02),'aa')
        ax=fig.axes[0]
        assert np.allclose(fig.get_size_inches(),(6.4,4.8))
        assert isinstance(ax.collections[0].norm,SymLogNorm)
        assert ax.collections[0].norm.linthresh==0.0001
        assert ax.get_xlabel()=='Residue at Heptad a'
        assert ax.get_ylabel()=='Residue at Heptad a'
        assert [x.get_text() for x in ax.get_xticklabels()]==list(AA)
        assert [x.get_text() for x in ax.get_yticklabels()]==list(AA[::-1])
        assert plt.rcParams['font.size']==14
        assert plt.rcParams['font.sans-serif'][0]=='Arial'
        plt.close(fig)


def test_attached_histogram_style():
    with attached_plot_style():
        fig=attached_dataset_figure([[12,16,20],[11,15,19],[1,3,5],[2,4,6]])
        assert np.allclose(fig.get_size_inches(),(8,4))
        assert len(fig.axes)==2
        assert fig.axes[0].get_xlim()==(0.,40.)
        assert fig.axes[1].get_xlim()==(0.,20.)
        assert fig.axes[0].get_title()=='Residue Distributions in CoiledCoils'
        assert fig.axes[1].get_title()=='Hexpair Distributions in CoiledCoils'
        assert fig.axes[0].get_xlabel()=='Number of Residues in Dimers'
        assert fig.axes[1].get_xlabel()=='Number of Hex-pairs in Dimers'
        for ax in fig.axes:
            colors={tuple(round(z,5) for z in patch.get_facecolor()[:3]) for patch in ax.patches}
            assert tuple(round(z,5) for z in to_rgba('salmon')[:3]) in colors
            assert tuple(round(z,5) for z in to_rgba('teal')[:3]) in colors
        plt.close(fig)
