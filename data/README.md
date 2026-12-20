# data/

Data are **not** stored in git. This folder is a local mount point / symlink target only; set
`SOGEM_DATA=/path/to/shared/data` to use a shared location instead.

| Folder       | Contents                                                     |
|--------------|--------------------------------------------------------------|
| `raw/`       | Downloaded inputs as received, written by `scripts/00_download-data.py` |
| `interim/`   | Cleaned / quality-controlled profiles, collocated SSH        |
| `processed/` | GEM products (lookup tables, gridded fields), versioned      |

Shared location (NCI): `/g/data/ik11/observations/southern-ocean-gem/` (group ik11, group-writable).
Public release: TODO (e.g. Zenodo / THREDDS), each release tagged with the code version
that produced it.

## Raw data sources (`scripts/00_download-data.py`)

Everything south of 30°S by default (`--lat-max`). Sizes are estimates from December 2026.

| `raw/` folder | Source | Access | Size | Use |
|---------------|--------|--------|------|-----|
| `ssh/` | CMEMS DUACS L4 0.125° daily: `SEALEVEL_GLO_PHY_L4_MY_008_047` (1993 to ~6 months ago), then `..._NRT_008_046` | `copernicusmarine` (free account, run `copernicusmarine login` once) | ~2.2 GB / year (6 MB/day, 480×2880 grid); on gadi only 2024 onwards (~7 GB): 1993–2023 is read in place from the ACCESS-NRI copy in av17 (`download.ssh_local`, same release 202411) | ADT for the GEM index; `ugos`, `vgos` |
| `argo/` | Argo GDAC (AWS S3 copy; Ifremer / USGODAE mirrors optional), per-float `<wmo>_prof.nc`, profile index, greylist | open | ~20 GB (≈6,300 floats, ≈950k profiles) | core T/S; Deep Argo selected later by depth; `--bgc` adds `Sprof` (item 1.2) |
| `cchdo/` | CCHDO GO-SHIP / WOCE / repeat CTD, CF netCDF, + `cruises.csv` (expocode, line, dates) | open API | ~0.6 GB (≈230 cruises) | reference-quality full-depth CTD; `--bottle` for BGC |
| `wod/ctd/` | NOAA World Ocean Database ship CTD, yearly ragged arrays cut south of 30°S | open | ~0.3–0.7 GB / year global before cutting | national programs not in CCHDO (duplicates removed in the collect step) |
| `wod/apb/` | WOD animal-borne profilers (seal CTDs) | open | ~50 MB / year global | winter and under-ice profiles: seasonal mixed layer (item 1.1) |
| `meop/` | MEOP-CTD seal data, [doi:10.17882/45461](https://doi.org/10.17882/45461) | open; pass the release zip URL (`--url`) | few GB | more complete and better calibrated than WOD APB |
| `gebco/` | GEBCO 2024 global grid (ice surface elevation), cut south of 25°S | open (CEDA) | 7.5 GB download; on gadi none: read in place from av17 (`download.gebco_local`) | bathymetry / masks |

Not automated (yet): SOCCOM float snapshots (BGC Argo is already in the GDAC with `--bgc`),
GLODAPv2 merged bottle product (item 1.2), CSIRO / IMOS voyage CTDs not submitted to CCHDO,
Southern Ocean gliders (WOD `gld`, use `--instruments ctd apb gld`).

For each dataset, cite the source and record the access date; the download script writes indices
(`argo/index_*.csv.gz`, `cchdo/cruises.csv`) that list exactly which files were used.
