# docs/

Documentation, published on Read the Docs (configuration: `../.readthedocs.yaml`, `conf.py`):

- `manual.md`: theory, methods, pipeline and functions; keep it current with every code change.
- `api.md`: API reference from the `sogem` docstrings.
- `notebooks.md`: the notebooks in `../notebooks/`, shown with their stored outputs.
- `time-varying-gem.md`: design of the time-varying GEM (seasonal and climatological components), decisions,
  test results and open items (development notes).
- `inventory.md`: inventory of code to port from oceanpy and VelaGEM (not published).

Build locally from the repository root:

    pip install -r docs/requirements.txt
    sphinx-build -b html docs docs/_build/html
