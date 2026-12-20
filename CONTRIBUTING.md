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
5. Notebooks are shown on Read the Docs with their stored outputs (they need the data on gadi, so the
   docs do not run them). Keep the outputs to figures and short tables; clear large data outputs.
6. Open a pull request referencing the issue. At least one other working-group member
   reviews before merging.

## Conventions

- Python, with `xarray` for gridded data and TEOS-10 (`gsw`) for seawater properties.
- Document units and sign conventions in docstrings.
- Cite the source of every dataset and method (DOI where possible).
- Update [docs/manual.md](docs/manual.md) with every change to the method or the code; it is published
  on Read the Docs together with the API reference from the docstrings.

### NetCDF output: CF conventions

Every netCDF file the pipeline writes follows the [CF conventions](https://cfconventions.org/), so it
can be read by standard tools (xarray, Panoply, ncview, THREDDS).

- **Variable attributes.** Every variable has `long_name` and `units`, plus a `standard_name` where the
  quantity is in the [CF standard name table](https://cfconventions.org/Data/cf-standard-names/current/build/cf-standard-name-table.html).
  Do not invent a `standard_name`: a quantity without one (e.g. the GEM index D) gets `long_name` and
  `units` only.
- **Generic quantities** (CT, SA, ADT, D, N², geostrophic velocities, ...) take their attributes from
  `oceanpy.tools.netcdf.var_attrs` via `retrieve_attrs`:

  ```python
  from oceanpy.tools.netcdf import retrieve_attrs
  attrs = retrieve_attrs(['CT', 'SA', 'D'])
  for v in ('CT', 'SA', 'D'):
      ds[v].attrs.update(attrs[v])
  ```

  Add a missing generic quantity to `var_attrs` in oceanpy rather than writing its attributes here.
  Attributes of quantities specific to this GEM (lookup-table coefficients, front D, coverage) are set
  in `sogem`.
- **Units** are explicit [UDUNITS](https://docs.unidata.ucar.edu/udunits/current/) strings in the units
  the data are stored in, not necessarily the CF canonical units: `degC`, `g kg-1`, `m`, `dbar`, `m s-1`.
- **Coordinates**: `longitude` (`degrees_east`, −180 to 180), `latitude` (`degrees_north`), `pressure`
  (`dbar`, `positive: down`), `time` (CF time units, e.g. `days since 1950-01-01`, written by xarray).
  Name dimensions after their coordinates.
- **Global attributes**: `Conventions` (e.g. `CF-1.8`), `title`, `version` (the product version from
  `params.yaml`), `source` (input data), `history` (script and creation time), `references` (DOIs, this
  repository) and `created`.
- **Missing values**: NaN with `_FillValue` (xarray's default for floats); no magic numbers such as −999.
- Check a new output with a CF checker (e.g. [cfchecker](https://github.com/cedadev/cf-checker) or
  [compliance-checker](https://github.com/ioos/compliance-checker)) before a release.

## Credit

Contributions are acknowledged in the README and in releases of the GEM product.
Authorship on papers and data releases is agreed within the working group.
