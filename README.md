# Southern Ocean Gravest Empirical Mode

Southern Ocean GEM is the repository for a collaborative community working on improving the
Gravest Empirical Mode (GEM) in the Southern Ocean. The aim is a **circumpolar** GEM product that
goes beyond the classic steady-state GEM, for example by making the GEM **time-varying** to better
capture the seasonal variability in the mixed layer and the thermocline.

## Working group

| Name | Institution | Interests (README item) |
|------|-------------|-------------------------|
| Jan Jaap Meijer | IMAS, University of Tasmania | 1.2, 1.6, 1.7 |

The working group has just started and everyone working on the Southern Ocean GEM is welcome: bring your
code, data, validation or ideas. This repository is the shared place to bring the different codes together.
Want to join or propose an improvement? See [CONTRIBUTING.md](CONTRIBUTING.md) and pick a task in
[issue #2](https://github.com/southern-ocean-dynamics/southern-ocean-gem/issues/2).

## Repository layout

```
src/sogem/    Python package with the GEM code (pip install -e .)
scripts/      pipeline steps (00_download-data.py, ...), run on gadi via PBS
notebooks/    exploration, validation and figures, named by improvement item
docs/         method notes and design decisions
data/         NOT in git: local mount point; see data/README.md for where data live
figs/         figures used in this README / docs
contrib/      existing code from working-group members, added as is, to be merged step by step
```

## Running the pipeline (NCI gadi)

Settings are in [scripts/params.yaml](scripts/params.yaml) (data folder, product version, per-step options).
Personal settings go in `scripts/params.local.yaml` (not in git), e.g. your NCI project (default: `$PROJECT`)
and a python venv with `sogem` and oceanpy:

```yaml
project: ab12
venv: /g/data/ab12/<user>/sogem_venv
```

The method choices that are still under discussion are parameters in `params.yaml`, not fixed in the code, so
they can be tested and changed: the domain fronts (`gem.domain`), the index levels (`gem.p_surf`, `gem.p_ref`),
the longitude windows (`gem.lon_width`, `gem.lon_width_deep`), the seasonal and trend terms and the fit years. Run a test under your own `version` name (CONTRIBUTING.md).

Each step is submitted as a PBS job from `scripts/`:

```bash
cd scripts
bash submit.sh 00            # download raw data: one copyq job per source (ssh, argo, cchdo, wod, gebco)
bash submit.sh 01            # collect + QC + merge profiles (compute node)
bash submit.sh "00 01"       # both: step 01 starts when all downloads have succeeded
```

| Step | Script | Output | Log |
|------|--------|--------|-----|
| 00 | `00_download-data.py` | `<datadir>/raw/<source>/` | `<datadir>/raw/logs/00_download_<source>.stdout` |
| 01 | `01_collect-profiles.py` | `<datadir>/interim/<version>/profiles.nc` | `<datadir>/interim/<version>/01_collect-profiles.stdout` |
| 02 | `02_build-gem.py`: seasonal upper + static deep GEM, one index ([docs/seasonal-gem.md](docs/seasonal-gem.md)) | `<datadir>/processed/<version>/sogem_lut.nc`, `<datadir>/interim/<version>/gem_index.nc` | `<datadir>/processed/<version>/02_build-gem.stdout` |
| 03 | `03_validate-gem.py`: cross-validation, MLD, steric height, blend check | `<datadir>/processed/<version>/validation/report.md` | `<datadir>/processed/<version>/03_validate-gem.stdout` |
| 04 | `04_product.py`: daily CT, SA, D and geostrophic / gradient-wind velocities from ADT for the regions in `params.yaml` | `<datadir>/processed/<version>/products/<region>/` | `<datadir>/processed/<version>/04_product.stdout` |
| 05 | `05_evaluate-product.py`: one product month against that month's profiles (GEM, WOA23), maps | `<datadir>/processed/<version>/products/<region>/evaluation_<month>/` | `<datadir>/processed/<version>/05_evaluate-product.stdout` |

Theory, methods and the `sogem` functions: [docs/manual.md](docs/manual.md).

Follow a job with `tail -f <log>`. Downloads are incremental: rerunning `bash submit.sh 00` updates the
raw data (new Argo profiles, latest SSH) and skips files that are up to date. SSH needs a Copernicus
Marine account (`python3 -c "import copernicusmarine; copernicusmarine.login()"`, once).

## Circumpolar product (v0.1)

Daily CT and SA on 0.25° from DUACS ADT, between the southern boundary of the ACC (SB, ADT −1.11 m; Park et al. 2019)
and ADT 0.60 m (north of the northern boundary), with a seasonal upper GEM (0–1500 dbar) and a static deep GEM
in 20° longitude windows. Method and choices: [docs/manual.md](docs/manual.md),
[docs/seasonal-gem.md](docs/seasonal-gem.md).

**Independent test, March 2024.** The GEM below (`v0.1-ho2024`) is fitted to the profiles of 2000–2023
only. Its March 2024 product is compared with the 1411 Argo and CTD profiles of that month inside the domain.
These profiles were not used in the fit. Figures from
[notebooks/1.2_circumpolar-month.ipynb](notebooks/1.2_circumpolar-month.ipynb), the full report from step 05.

![ADT in the domain, March 2024, with the Park & Durand (2019) fronts](figs/circumpolar_domain.png)

![GEM CT at 100, 500 and 1000 dbar, March 2024 mean](figs/circumpolar_CT.png)

Also: [SA](figs/circumpolar_SA.png), [mixed-layer depth](figs/circumpolar_mld.png).

| CT rms (°C), dbar | GEM seasonal | GEM static | WOA23 March (2005–2014) |
|---|---:|---:|---:|
| 0–50 | 1.40 | 1.87 | 1.15 |
| 50–100 | 1.19 | 1.51 | 1.18 |
| 100–200 | 0.89 | 0.97 | 1.13 |
| 300–500 | 0.56 | 0.59 | 0.82 |
| 500–800 | 0.32 | 0.35 | 0.53 |
| 1000–1500 | 0.13 | 0.13 | 0.17 |

Below 100 dbar the GEM beats the WOA23 monthly climatology by 20–40% because it follows the fronts and eddies
seen in ADT. In the top 100 dbar the seasonal terms cut the static GEM's misfit by about a quarter, but the
climatology is still better at 0–50 dbar. Salinity follows the same pattern (SA rms 0.07 vs 0.10 g/kg at
300–500 dbar).

![CT misfit at the independent profiles, and GEM minus WOA23](figs/circumpolar_misfit.png)

## License

- **Code** (`src/`, `scripts/`, `notebooks/`): [Apache License 2.0](LICENSE), the same as
  [oceanpy](https://github.com/janjaapmeijer/OceanPy). Contributions are accepted under the same license
  (Apache-2.0, section 5).
- **Data products** (lookup tables and gridded fields, when released): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
  Cite the release DOI and acknowledge the input data:
  - sea level: "Generated using E.U. Copernicus Marine Service information", with the DOI of the DUACS
    product;
  - Argo: "These data were collected and made freely available by the International Argo Program and the
    national programs that contribute to it", with the Argo DOI (https://doi.org/10.17882/42182);
  - ship CTD: CCHDO and the World Ocean Database;
  - bathymetry: GEBCO.

## TODO list

The full task list, where you can sign up for a task, is the pinned issue
[#2 Southern Ocean GEM tasks: sign up here](https://github.com/southern-ocean-dynamics/southern-ocean-gem/issues/2).

- make Working Group with people that actively contribute and improve GEM
- build infrastructure to separate code (GitHub) from data and make data easy accessible
- make pipeline so that with each new version latest SSH and Argo/ CTD data is incorporated

## 1. Suggested Improvements

### 1.1 Update data to present day

Wyatt, Roach and Bindoff

SatGEM-2 ([Wyatt et al. 2026](https://doi.org/10.1029/2025JC023852)) extends the satGEM of
[Meijers et al. (2011)](https://doi.org/10.1175/2010JTECHO790.1) to daily full-depth temperature, salinity and
density fields for 1993–2023.

### 1.2 Improve upper ocean temperature variability

Resolve the seasonal cycle in the mixed layer and thermocline with a time-varying GEM
(e.g. GEM lookup tables as a function of SSH *and* time of year).

![Figure 5 of Swart et al. 2010](figs/Fig5_Swart_etal_2010.png) \
[Swart et al. 2010](https://doi.org/10.1029/2009JC005299)

Bindoff and Roach will work on developing this

### 1.3 Adding BGC and other tracers

Circumpolarly developed by [Wyatt et al. (in prep.)]
Roach and Bindoff help and continue

### 1.4 Overlaying SWOT tracks

[Thompson et al. 2026](https://doi.org/10.1038/s43247-026-03673-y) \
Tranchant, Nelson, Wyatt, Meijer

### 1.5 Add geostrophic, gradient wind, vertical and ageostrophic velocities (VelaGEM)

Meijer and Phillips

Geostrophic (`ug`, `vg`) and gradient-wind (`ugw`, `vgw`) velocities are now in the step 04 products, computed with
oceanpy `GeostrophicVelocity` and `GradientWindVelocity` as in VelaGEM. The dynamic height anomaly is referenced to
the surface ($p_\mathrm{ref}$ = 0) and integrated downwards; its baroclinic shear is added to the surface
geostrophic velocity from ADT
([Meijer et al. 2022](https://doi.org/10.1175/JPO-D-21-0049.1); [Meijer et al. 2025](https://doi.org/10.1175/JPO-D-25-0016.1);
manual, sections 2 and 8). Rossby number and divergence of the gradient wind in the SOFE region:
[notebooks/1.5_velocities.ipynb](notebooks/1.5_velocities.ipynb) (also circumpolar). Still to do: circumpolar velocities in
the main product, and vertical and ageostrophic velocities (VelaGEM omega equation).

### 1.6 Adding hotspot regions with VelaGEM (SWIR, Kerguelen Plateau, SEIR/ MR, East Antarctic Rise, Drake Passage)

Meijer and Phillips

### 1.7 Multi-index GEM (ie. OBP and D)

Meijer and Phillips
