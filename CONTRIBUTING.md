# Contributing to Southern Ocean GEM

Thanks for your interest! This repository is run by a community working group improving the
Gravest Empirical Mode (GEM) in the Southern Ocean towards a circumpolar, time-varying product.
Contributions of code, data pointers, validation and ideas are all welcome.

## Joining the working group

- Open an issue titled **"Join working group: <your name>"** with your institution and the
  improvement item(s) you are interested in (see section 1 of the [README](README.md)).
- Active contributors are listed in the README under *Working group*.

## Proposing an improvement

1. Open an issue describing the improvement, its motivation (papers, figures), the data it
   needs and how it would be validated.
2. Link it to an existing README item (1.1, 1.2, ...) or propose a new one.
3. Discuss with the group before larger pieces of work so efforts are not duplicated.

## Making a change

1. Fork the repository (or create a branch if you have write access):
   `git checkout -b <item>-<short-description>`, e.g. `1.1-monthly-gem`.
2. Install the package in editable mode: `pip install -e .`
3. Put reusable code in `src/sogem/`, exploration and figures in `notebooks/`,
   method notes in `docs/`. See the folder READMEs.
4. **Do not commit data.** Large files (`*.nc`, `*.zarr`, ...) are ignored by git; describe
   where they live in [data/README.md](data/README.md).
5. Clear large notebook outputs before committing.
6. Open a pull request referencing the issue. At least one other working-group member
   reviews before merging.

## Conventions

- Python, with `xarray` for gridded data and TEOS-10 (`gsw`) for seawater properties.
- Document units and sign conventions in docstrings.
- Cite the source of every dataset and method (DOI where possible).

## Credit

Contributions are acknowledged in the README and in releases of the GEM product.
Authorship on papers and data releases is agreed within the working group.
