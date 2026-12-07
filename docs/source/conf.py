"""Sphinx configuration for the COCONUT source checkout."""

from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'src'))

project = 'COCONUT'
copyright = '2024, Neelesh Soni'
author = 'Neelesh Soni'
release = import_module('coconut').__version__

extensions = ['sphinx.ext.autodoc', 'sphinx.ext.napoleon']
autodoc_default_options = {'members': True, 'show-inheritance': True}

html_theme = 'sphinx_rtd_theme'
