# Sphinx configuration for the Southern Ocean GEM documentation (Read the Docs: .readthedocs.yaml).
# Build locally from the repository root:
#   pip install -r docs/requirements.txt && sphinx-build -b html docs docs/_build/html
# The pages are the Markdown files in docs/ (MyST), the API reference from the sogem docstrings and the
# notebooks in notebooks/ (copied to docs/_notebooks at build time, rendered with their stored outputs).
import os
import shutil
import sys

DOCS = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(DOCS)
sys.path.insert(0, os.path.join(ROOT, 'src'))

# notebooks live outside the Sphinx source folder: copy them in (git-ignored)
_nb = os.path.join(DOCS, '_notebooks')
shutil.rmtree(_nb, ignore_errors=True)
shutil.copytree(os.path.join(ROOT, 'notebooks'), _nb, ignore=shutil.ignore_patterns('.ipynb_checkpoints', 'README.md', 'wip'))

project = 'Southern Ocean GEM'
author = 'Southern Ocean GEM working group'
copyright = '2026, University of Tasmania and the Southern Ocean GEM contributors'
release = version = '0.1-dev'

extensions = [
    'myst_nb',                      # MyST Markdown + notebooks (nbsphinx breaks same-page #anchor links in .md)
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',
    'sphinx.ext.mathjax',
    'sphinx.ext.viewcode',
]
root_doc = 'index'
exclude_patterns = ['_build', 'README.md', 'inventory.md', '**.ipynb_checkpoints']

# MyST: GitHub-style heading anchors, so the links in manual.md work on GitHub and here
myst_heading_anchors = 3
myst_enable_extensions = ['dollarmath', 'colon_fence']

# API reference: heavy or not-on-PyPI dependencies are not needed to read the docstrings
autodoc_mock_imports = ['oceanpy', 'gsw', 'joblib', 'netCDF4', 'matplotlib', 'cartopy']
autodoc_member_order = 'bysource'
autodoc_default_options = {'members': True, 'undoc-members': False}

nb_execution_mode = 'off'        # notebooks need the data on gadi: show the stored outputs

html_theme = 'sphinx_rtd_theme'
html_theme_options = {'navigation_depth': 3}
html_title = 'Southern Ocean GEM'
