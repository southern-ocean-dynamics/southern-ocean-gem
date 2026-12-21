# Contributing to Southern Ocean GEM

Thanks for your interest! This repository is run by a community working group improving the
Gravest Empirical Mode (GEM) in the Southern Ocean towards a circumpolar, time-varying product.
Contributions of code, data pointers, validation and ideas are all welcome.

## Joining the working group

Anyone working on the Southern Ocean GEM, its data or its applications is welcome.

1. **Say hello.** Open an issue titled **"Join working group: <your name>"** with your institution and the
   improvement item(s) you would like to work on ([README](README.md), section 1). For a new idea, propose
   an item in the same issue.
2. **Add yourself** to the *Working group* table in the README (name, institution, items) in a pull
   request. If you write code, also add yourself to [CITATION.cff](CITATION.cff) (see *Credit*).
3. **Get access** to what you need:
   - **GitHub:** ask in your issue for write access to the repository (organisation
     `southern-ocean-dynamics`), so you can push branches instead of working from a fork.
   - **NCI gadi** (to run the pipeline or use the shared data): the data and products are in
     `/g/data/ik11/observations/southern-ocean-gem/` ([data/README.md](data/README.md)). Request
     membership of project `ik11` on [my.nci.org.au](https://my.nci.org.au); compute runs under your own
     NCI project (`$PROJECT`, or `project` in `scripts/params.local.yaml`).
   - **Without gadi:** the method, code and notebooks are documented on
     [Read the Docs](https://southern-ocean-gem.readthedocs.io); the data products will be released with a DOI.
4. **Pick a task** in the pinned issue [#2 Southern Ocean GEM tasks: sign up here](https://github.com/southern-ocean-dynamics/southern-ocean-gem/issues/2): put your GitHub
   handle behind it (or comment), and tick it off with a link to the pull request when done.

## Bringing your own code

This repository is the shared place to bring the GEM codes of different researchers together. Existing code is
welcome as it is: add it in a pull request under `contrib/<project>/` with a short README (what it does,
inputs, outputs, reference paper). We then merge parts of it into the shared pipeline step by step.

## Proposing an improvement

1. Open an issue describing the improvement, its motivation (papers, figures), the data it
   needs and how it would be validated.
2. Link it to an existing README item (1.1, 1.2, ...) or propose a new one.
3. Discuss with the group before larger pieces of work so efforts are not duplicated.

## Making a change

1. Create a branch (or fork the repository if you do not have write access):
   `git checkout -b <item>-<short-description>`, e.g. `1.2-monthly-gem`.
2. Install:
   - on gadi, use the `conda/analysis3` module and install the package into a virtual environment on top
     of it (`pip install -e .`, with [oceanpy](https://github.com/janjaapmeijer/OceanPy) from GitHub; set
     `venv` in your `scripts/params.local.yaml`, which also holds your NCI `project`; not in git);
   - elsewhere, `pip install -e .` installs `sogem` with its dependencies, oceanpy included.
3. Put reusable code in `src/sogem/` (generic, dataset-independent functions in oceanpy), the pipeline in
   `scripts/`, exploration and figures in `notebooks/` (named by README item, e.g. `1.2_...ipynb`) and method
   notes in `docs/`. See the folder READMEs.
4. **Run tests of the pipeline under your own version name.** A small parameter file with `base: params.yaml`
   and its own `version` (and `profiles_from` to reuse existing profiles) writes to its own folders and
   leaves the shared versions alone:
   `SOGEM_PARAMS=$PWD/params_<yours>.yaml bash submit.sh 02` (manual, section 10).
5. **Do not commit data.** Large files (`*.nc`, `*.zarr`, ...) are ignored by git; describe
   where they live in [data/README.md](data/README.md).
6. Notebooks are shown on Read the Docs with their stored outputs (they need the data on gadi, so the
   docs do not run them). Keep the outputs to figures and short tables; clear large data outputs.
7. Update [docs/manual.md](docs/manual.md) with the change, and check that the docs still build
   (`sphinx-build -b html docs docs/_build/html`, [docs/README.md](docs/README.md)).
8. Open a pull request referencing the issue. At least one other working-group member
   reviews before merging.

## Conventions

- Python, with `xarray` for gridded data and TEOS-10 (`gsw`) for seawater properties.
- Document units and sign conventions in docstrings.
- Cite the source of every dataset and method (DOI where possible).
- The manual ([docs/manual.md](docs/manual.md)) is kept current with every change to the method or the
  code; it is published on Read the Docs together with the API reference from the docstrings.

### NetCDF output: CF conventions

Every netCDF file the pipeline writes follows the [CF conventions](https://cfconventions.org/), so it
can be read by standard tools (xarray, Panoply, ncview, THREDDS).

- **Variable attributes.** Every variable has `long_name` and `units`, plus a `standard_name` where the
  quantity is in the [CF standard name table](https://cfconventions.org/Data/cf-standard-names/current/build/cf-standard-name-table.html).
  Do not invent a `standard_name`: a quantity without one (e.g. the GEM index D) gets `long_name` and
  `units` only.
- **Where the attributes come from.** Two tables, merged by `sogem.var_attrs.cf_attrs`:
  - `oceanpy.tools.netcdf.var_attrs`: generic quantities any project writes (CT, SA, ADT, dynamic height,
    N², geostrophic velocities, ...);
  - `sogem.var_attrs.VAR_ATTRS` ([src/sogem/var_attrs.py](src/sogem/var_attrs.py)): quantities only this GEM
    writes (lookup-table coefficients, coverage, domain fronts, the ADT → D fit, evaluation misfits) and
    sogem's own names or definitions of generic quantities (`adt`, `mld`, `depth`, the GEM index `D`). Where
    both define a variable, the sogem entry wins.

  ```python
  from sogem.var_attrs import apply_cf_attrs, cf_attrs
  ds = apply_cf_attrs(ds)                         # every variable and coordinate with an entry
  ds['CT'].attrs = cf_attrs('CT_coef')            # a variable stored under another name
  ```

  A new output variable gets an entry in `VAR_ATTRS`, following the same CF rules, rather than attributes
  written inline in a script. A quantity that other projects would also write (not GEM-specific) belongs in
  oceanpy's `var_attrs` instead.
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

## License

Code contributions are licensed under the [Apache License 2.0](LICENSE), like the rest of the
repository. Released data products are licensed under CC BY 4.0 (see the README).

## Credit

- **Code authors** add themselves to `authors` in [CITATION.cff](CITATION.cff) in their first pull request:
  `given-names`, `family-names`, `affiliation` and, if you have one, `orcid`. GitHub's "Cite this
  repository" and the Zenodo DOI of each release are made from this file. Check it is still valid with
  `cffconvert --validate` (`pip install cffconvert`).
- **Ideas, data and advice** without code are acknowledged in the README (*Working group*) and in the
  release notes. Copyright follows authorship of the code, but every contribution is credited.
- Authorship on papers and data releases is agreed within the working group.
