"""
Step 00: download the raw input data for the circumpolar Southern Ocean GEM.

Everything goes to <datadir>/raw/<source>/ (defaults from params.yaml; datadir null: $SOGEM_DATA, else
<repo>/data), as
received from the provider, so the next step (collect + QC) can run offline. Downloads are
incremental: files that are already up to date are skipped, so the same command can be rerun to
update a data set (e.g. before each new GEM version).

Gadi compute nodes have no internet: run this on a login node (short downloads) or in the copyq
queue: `bash submit.sh 00` submits one copyq job per source (log: <datadir>/raw/logs/00_download_<source>.stdout).

    python3 00_download-data.py ssh   --start 1993 --end 2026   # CMEMS DUACS L4 ADT, sla, ugos, vgos
    python3 00_download-data.py argo                            # Argo GDAC float files (core; --bgc: also Sprof)
    python3 00_download-data.py cchdo                           # GO-SHIP / WOCE / repeat CTD (CF netCDF); --bottle
    python3 00_download-data.py wod   --start 1980 --end 2025   # World Ocean Database CTD + seal (APB) casts
    python3 00_download-data.py gebco                           # GEBCO 2024 grid, cut south of --lat-max
    python3 00_download-data.py meop  --url <SEANOE zip URL>    # MEOP-CTD seal data (release URL changes)
    python3 00_download-data.py all                             # ssh, argo, cchdo, wod, gebco with defaults

Sources:
  ssh    Copernicus Marine SEALEVEL_GLO_PHY_L4_MY_008_047 (multi-year, delayed time) and, after its last
         date, SEALEVEL_GLO_PHY_L4_NRT_008_046 (near real time). Needs a free Copernicus Marine account:
         run `copernicusmarine login` once (credentials stay in ~/.copernicusmarine, not in this repo).
         One file per product and year; NRT files are deleted once the MY product covers them.
         Dates already in download.ssh_local (on gadi: the ACCESS-NRI copy in av17, 1993-2023) are not
         downloaded; later steps read those files in place (raw/ssh/local_source.txt records the path).
  argo   Argo GDAC (default: the AWS S3 copy; --gdac ifremer|usgodae for the other mirrors). Uses the
         profile index to find floats with profiles south of --lat-max, then downloads <wmo>_prof.nc
         per float (all of its profiles); re-downloads a float when the index shows newer profiles.
         Deep Argo floats are included and are selected later by profile depth.
  cchdo  CCHDO (cchdo.ucsd.edu) API: CTD files (CF netCDF) of every cruise whose track reaches south of
         --lat-max; GO-SHIP reference quality. File hashes are checked, so updated files are refetched.
  wod    NOAA World Ocean Database yearly ragged-array files (wod_<instr>_<year>.nc), cut to casts south
         of --lat-max. Instruments: ctd (ship CTDs from national programs that are not in CCHDO) and
         apb (animal-borne profilers, i.e. seal CTDs: winter and under-ice coverage).
  gebco  GEBCO 2024 global grid (ice surface elevation, 7.5 GB), cut south of --lat-max + 5 degrees.
         Skipped when download.gebco_local exists (on gadi: the av17 copy, read in place).
  meop   MEOP-CTD (seanoe.org, doi:10.17882/45461): the most complete seal CTD collection; pass the
         zip URL of the current release from the SEANOE page.
"""
import argparse
import concurrent.futures as cf
import datetime as dt
import glob
import hashlib
import os
import sys
import time
import zipfile

import numpy as np
import pandas as pd
import requests


SSH_DATASETS = {
    'my':  'cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1D',
    'nrt': 'cmems_obs-sl_glo_phy-ssh_nrt_allsat-l4-duacs-0.125deg_P1D',
}
SSH_VARIABLES = ['adt', 'sla', 'ugos', 'vgos', 'flag_ice']

ARGO_GDAC = {
    'aws':     'https://argo-gdac-sandbox.s3.eu-west-3.amazonaws.com/pub',
    'ifremer': 'https://data-argo.ifremer.fr',
    'usgodae': 'https://usgodae.org/pub/outgoing/argo',
}
CCHDO = 'https://cchdo.ucsd.edu'
WOD = 'https://www.ncei.noaa.gov/data/oceans/ncei/wod'
GEBCO = ('https://dap.ceda.ac.uk/bodc/gebco/global/gebco_2024/ice_surface_elevation/netcdf/'
         'GEBCO_2024_CF.nc')

USER_AGENT = {'User-Agent': 'southern-ocean-gem downloader (python-requests)'}


# --------------------------------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------------------------------

def log(msg):
    print(f"[{dt.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)


def fetch(url, path, retries=3, timeout=120, chunk=2**20):
    """Stream url to path (via path.part, so an interrupted download never looks complete)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    for attempt in range(1, retries + 1):
        try:
            with requests.get(url, stream=True, timeout=timeout, headers=USER_AGENT) as r:
                r.raise_for_status()
                with open(path + '.part', 'wb') as f:
                    for block in r.iter_content(chunk):
                        f.write(block)
            os.replace(path + '.part', path)
            return path
        except requests.RequestException as err:
            status = getattr(getattr(err, 'response', None), 'status_code', None)
            if attempt == retries or (status is not None and 400 <= status < 500):
                raise
            log(f"  retry {attempt}/{retries - 1} for {url} ({err})")
            time.sleep(10 * attempt)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()


def years(start, end):
    return range(int(start), int(end) + 1)


# --------------------------------------------------------------------------------------------------
# SSH: Copernicus Marine DUACS L4
# --------------------------------------------------------------------------------------------------

def _ssh_time_range(dataset_id):
    import copernicusmarine
    info = copernicusmarine.describe(dataset_id=dataset_id, disable_progress_bar=True)
    for product in info.products:
        for dataset in product.datasets:
            for part in dataset.versions[-1].parts:
                for service in part.services:
                    for var in service.variables:
                        for coord in var.coordinates:
                            if coord.coordinate_id == 'time':
                                t0, t1 = (pd.to_datetime(v, unit='ms') for v in
                                          (coord.minimum_value, coord.maximum_value))
                                return t0.normalize(), t1.normalize()
    raise RuntimeError(f"no time axis found for {dataset_id}")


def ssh_local_range(local):
    """First and last date of an existing copy of the daily DUACS files (<local>/<year>/<month>/
    dt_global_allsat_phy_l4_<YYYYMMDD>_<production date>.nc), checking that no day is missing."""
    files = glob.glob(os.path.join(local, '*', '*', 'dt_global_allsat_phy_l4_*.nc'))
    if not files:
        raise FileNotFoundError(f"no dt_global_allsat_phy_l4_*.nc files in {local}")
    dates = pd.to_datetime(sorted(os.path.basename(f).split('_')[-2] for f in files))
    missing = pd.date_range(dates[0], dates[-1]).difference(dates)
    if len(missing):
        raise RuntimeError(f"{local}: {len(missing)} days missing, e.g. {missing[0]:%Y-%m-%d}")
    return dates[0], dates[-1]


def download_ssh(outdir, start, end, lat_max, local=None, variables=SSH_VARIABLES, compression=1):
    """Download SSH for start..end, except the dates already in the local copy (read in place later)."""
    import copernicusmarine
    outdir = os.path.join(outdir, 'ssh')
    os.makedirs(outdir, exist_ok=True)
    after = pd.Timestamp('1900-01-01')
    if local:
        l0, l1 = ssh_local_range(local)
        after = l1 + pd.Timedelta(days=1)
        log(f"SSH: using {l0:%Y-%m-%d} to {l1:%Y-%m-%d} in place from {local}")
        with open(os.path.join(outdir, 'local_source.txt'), 'w') as f:
            f.write(f"{local}\n{l0:%Y-%m-%d} {l1:%Y-%m-%d}\n")
    ranges = {k: _ssh_time_range(v) for k, v in SSH_DATASETS.items()}
    my_end = ranges['my'][1]
    log(f"SSH: MY {ranges['my'][0]:%Y-%m-%d} to {my_end:%Y-%m-%d}, "
        f"NRT {ranges['nrt'][0]:%Y-%m-%d} to {ranges['nrt'][1]:%Y-%m-%d}; downloading from {max(after, pd.Timestamp(f'{start}-01-01')):%Y-%m-%d}")

    for year in years(start, end):
        y0, y1 = max(pd.Timestamp(f'{year}-01-01'), after), pd.Timestamp(f'{year}-12-31')
        for product, (p0, p1) in ranges.items():
            if product == 'nrt':
                p0 = max(p0, my_end + pd.Timedelta(days=1))      # NRT only after the MY product
            t0, t1 = max(y0, p0), min(y1, p1)
            if t0 > t1:
                continue
            name = f'cmems-ssh_{product}_{t0:%Y%m%d}-{t1:%Y%m%d}_s{-90}_n{lat_max:g}.nc'
            path = os.path.join(outdir, name)
            if os.path.exists(path):
                log(f"  exists: {name}")
                continue
            log(f"  downloading {name}")
            copernicusmarine.subset(
                dataset_id=SSH_DATASETS[product], variables=variables,
                minimum_latitude=-90, maximum_latitude=lat_max,
                minimum_longitude=-180, maximum_longitude=180,
                start_datetime=f'{t0:%Y-%m-%d}T00:00:00', end_datetime=f'{t1:%Y-%m-%d}T00:00:00',
                output_directory=outdir, output_filename=name,
                netcdf_compression_level=compression, disable_progress_bar=True)
            os.chmod(path, 0o664)                  # copernicusmarine writes owner-only files; the data are shared
            _ssh_remove_superseded(outdir, year, my_end)


def _ssh_remove_superseded(outdir, year, my_end):
    """Remove partial-year files of the same product that a longer file now covers, and NRT files
    whose dates are covered by the MY product."""
    files = sorted(glob.glob(os.path.join(outdir, f'cmems-ssh_*_{year}????-*.nc')))
    spans = []
    for f in files:
        product, dates = os.path.basename(f).split('_')[1:3]
        t0, t1 = (pd.Timestamp(d) for d in dates.split('-'))
        spans.append((f, product, t0, t1))
    for f, product, t0, t1 in spans:
        covered = any(p == product and s0 <= t0 and s1 >= t1 and g != f for g, p, s0, s1 in spans)
        if covered or (product == 'nrt' and t0 <= my_end):
            log(f"  removing superseded {os.path.basename(f)}")
            os.remove(f)


# --------------------------------------------------------------------------------------------------
# Argo: GDAC float files
# --------------------------------------------------------------------------------------------------

def download_argo(outdir, lat_max, gdac='aws', bgc=False, workers=8):
    root = ARGO_GDAC[gdac]
    outdir = os.path.join(outdir, 'argo')
    idx_path = os.path.join(outdir, 'ar_index_global_prof.txt.gz')
    idx_url = f'{root}/idx/ar_index_global_prof.txt.gz' if gdac == 'aws' else f'{root}/ar_index_global_prof.txt.gz'
    log(f"Argo: index from {idx_url}")
    fetch(idx_url, idx_path)
    grey_url = idx_url.replace('ar_index_global_prof.txt.gz', 'ar_greylist.txt')
    fetch(grey_url, os.path.join(outdir, 'ar_greylist.txt'))

    idx = pd.read_csv(idx_path, comment='#', dtype={'date': str, 'date_update': str})
    idx = idx[idx.latitude < lat_max]
    parts = idx.file.str.split('/')
    idx = idx.assign(dac=parts.str[0], wmo=parts.str[1])
    idx.to_csv(os.path.join(outdir, f'index_s{-90}_n{lat_max:g}.csv.gz'), index=False)
    floats = (idx.groupby(['dac', 'wmo']).date_update.max()
              .reset_index().itertuples(index=False))
    floats = list(floats)
    log(f"Argo: {len(idx)} profiles south of {lat_max} from {len(floats)} floats")

    kinds = ['prof'] + (['Sprof'] if bgc else [])

    def get(fl):
        dac, wmo, updated = fl
        updated = pd.Timestamp(updated).timestamp()
        out = []
        for kind in kinds:
            name = f'{wmo}_{kind}.nc'
            path = os.path.join(outdir, 'dac', dac, wmo, name)
            if os.path.exists(path) and os.path.getmtime(path) >= updated:
                out.append('skip')
                continue
            try:
                fetch(f'{root}/dac/{dac}/{wmo}/{name}', path)
                out.append('new')
            except requests.HTTPError as err:
                # floats without BGC sensors have no Sprof file
                out.append('missing' if err.response.status_code == 404 else f'error {err}')
        return wmo, out

    counts = {}
    with cf.ThreadPoolExecutor(workers) as pool:
        for i, (wmo, out) in enumerate(pool.map(get, floats), 1):
            for o in out:
                counts[o] = counts.get(o, 0) + 1
                if o.startswith('error'):
                    log(f"  {wmo}: {o}")
            if i % 250 == 0 or i == len(floats):
                log(f"  {i}/{len(floats)} floats  {counts}")


# --------------------------------------------------------------------------------------------------
# CCHDO: GO-SHIP / WOCE / repeat hydrography CTD
# --------------------------------------------------------------------------------------------------

def download_cchdo(outdir, lat_max, bottle=False):
    outdir = os.path.join(outdir, 'cchdo')
    os.makedirs(outdir, exist_ok=True)
    log("CCHDO: reading cruise and file lists")
    cruises = {c['id']: c for c in requests.get(f'{CCHDO}/api/v1/cruise/all', timeout=300,
                                                headers=USER_AGENT).json()}
    files = requests.get(f'{CCHDO}/api/v1/file/all', timeout=300, headers=USER_AGENT).json()

    def south(cid):
        track = cruises.get(cid, {}).get('geometry', {}).get('track', {}).get('coordinates') or []
        return bool(track) and min(p[1] for p in track) < lat_max

    types = ['ctd'] + (['bottle'] if bottle else [])
    sel = [f for f in files
           if f.get('role') == 'dataset' and f.get('data_format') == 'cf_netcdf'
           and f.get('data_type') in types and any(south(c) for c in f.get('cruises', []))]
    log(f"CCHDO: {len(sel)} {'/'.join(types)} files from cruises south of {lat_max} "
        f"({sum(f['file_size'] for f in sel) / 1e9:.2f} GB)")

    meta = []
    for f in sel:
        cruise = cruises[f['cruises'][0]]
        path = os.path.join(outdir, f['data_type'], f['file_name'])
        meta.append({'file': os.path.relpath(path, outdir), 'expocode': cruise['expocode'],
                     'start': cruise.get('startDate'), 'end': cruise.get('endDate'),
                     'lines': ','.join(cruise.get('collections', {}).get('woce_lines', [])),
                     'programs': ','.join(cruise.get('collections', {}).get('programs', [])),
                     'country': cruise.get('country'), 'sha256': f['file_hash']})
        if os.path.exists(path) and sha256(path) == f['file_hash']:
            continue
        log(f"  {cruise['expocode']} {meta[-1]['lines']}: {f['file_name']}")
        fetch(CCHDO + f['file_path'], path)
    pd.DataFrame(meta).to_csv(os.path.join(outdir, 'cruises.csv'), index=False)
    log(f"CCHDO: done, cruise list in {os.path.join(outdir, 'cruises.csv')}")


# --------------------------------------------------------------------------------------------------
# WOD: World Ocean Database ragged arrays
# --------------------------------------------------------------------------------------------------

def _subset_ragged(src, dst, lat_max):
    """Keep the casts south of lat_max in a WOD contiguous ragged-array file."""
    import xarray as xr
    ds = xr.open_dataset(src, decode_times=False, mask_and_scale=False)
    keep = ds['lat'].values < lat_max
    out = ds.isel(casts=keep)
    for dim in [d for d in ds.dims if d.endswith('_obs')]:
        var = dim[:-len('_obs')]
        rows = ds[f'{var}_row_size'].values.astype('int64')
        fill = ds[f'{var}_row_size'].attrs.get('_FillValue')
        rows = np.where((rows < 0) | (rows == fill) if fill is not None else rows < 0, 0, rows)
        start = np.concatenate([[0], np.cumsum(rows)[:-1]])
        obs = np.concatenate([np.arange(s, s + n) for s, n in zip(start[keep], rows[keep])] or
                             [np.array([], dtype='int64')])
        out = out.isel({dim: obs})
    out.attrs['history'] = (out.attrs.get('history', '') +
                            f"\n{dt.datetime.now():%Y-%m-%d}: casts south of {lat_max} (00_download-data.py)")
    # the source file's chunking is invalid for the (shorter, possibly empty) subset arrays: keep only the type
    enc = {}
    for v in out.variables:
        keep_enc = {k: out[v].encoding[k] for k in ('dtype', '_FillValue') if k in out[v].encoding}
        out[v].encoding = {}
        if v not in out.dims:
            enc[v] = dict(keep_enc, zlib=out[v].size > 0, complevel=1) if out[v].dtype.kind != 'S' else keep_enc
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    out.to_netcdf(dst + '.part', encoding=enc)
    os.replace(dst + '.part', dst)
    ds.close()
    return int(keep.sum()), int(keep.size)


def download_wod(outdir, start, end, lat_max, instruments=('ctd', 'apb'), keep_global=False):
    outdir = os.path.join(outdir, 'wod')
    for year in years(start, end):
        for instr in instruments:
            name = f'wod_{instr}_{year}.nc'
            dst = os.path.join(outdir, instr, name.replace('.nc', f'_s-90_n{lat_max:g}.nc'))
            if os.path.exists(dst):
                continue
            src = os.path.join(outdir, 'global', name)
            if not os.path.exists(src):
                try:
                    fetch(f'{WOD}/{year}/{name}', src, timeout=600)
                except requests.HTTPError as err:
                    if err.response.status_code == 404:      # no casts of this type in this year
                        continue
                    raise
            n, total = _subset_ragged(src, dst, lat_max)
            log(f"  {name}: {n} of {total} casts south of {lat_max}")
            if not keep_global:
                os.remove(src)


# --------------------------------------------------------------------------------------------------
# GEBCO and MEOP
# --------------------------------------------------------------------------------------------------

def download_gebco(outdir, lat_max, keep_global=False, local=None):
    import xarray as xr
    outdir = os.path.join(outdir, 'gebco')
    if local and os.path.exists(local):
        log(f"GEBCO: using {local} in place, nothing downloaded")
        return
    lat_cut = lat_max + 5
    dst = os.path.join(outdir, f'gebco_2024_s-90_n{lat_cut:g}.nc')
    if os.path.exists(dst):
        log(f"GEBCO: exists: {dst}")
        return
    src = os.path.join(outdir, os.path.basename(GEBCO))
    if not os.path.exists(src):
        log("GEBCO: downloading global grid (7.5 GB)")
        fetch(GEBCO, src, timeout=600)
    with xr.open_dataset(src) as ds:
        ds.sel(lat=slice(-90, lat_cut)).to_netcdf(
            dst, encoding={'elevation': {'zlib': True, 'complevel': 1}})
    log(f"GEBCO: saved {dst}")
    if not keep_global:
        os.remove(src)


def download_meop(outdir, url):
    outdir = os.path.join(outdir, 'meop')
    path = os.path.join(outdir, os.path.basename(url.split('?')[0]) or 'meop.zip')
    log(f"MEOP: downloading {url}")
    fetch(url, path, timeout=600)
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            z.extractall(outdir)
        log(f"MEOP: extracted to {outdir}")


# --------------------------------------------------------------------------------------------------

def main():
    from config import get_config
    cfg = get_config()
    dl = cfg.get('download', {})

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('source', choices=['ssh', 'argo', 'cchdo', 'wod', 'gebco', 'meop', 'all'],
                        help="'all': the sources listed in params.yaml (download.sources)")
    parser.add_argument('--datadir', default=cfg['dirs']['data'],
                        help='data root; files go to <datadir>/raw/<source>/ (default: params.yaml datadir, '
                             '$SOGEM_DATA or <repo>/data)')
    parser.add_argument('--lat-max', type=float, default=cfg.get('lat_max', -30), help='northern limit')
    parser.add_argument('--start', type=int, help='first year (default: params.yaml ssh_start / wod_start)')
    parser.add_argument('--end', type=int, default=dl.get('end') or dt.date.today().year, help='last year')
    parser.add_argument('--gdac', choices=list(ARGO_GDAC), default=dl.get('argo_gdac', 'aws'), help='Argo GDAC mirror')
    parser.add_argument('--bgc', action='store_true', default=dl.get('argo_bgc', False),
                        help='argo: also download BGC synthetic (Sprof) files')
    parser.add_argument('--bottle', action='store_true', default=dl.get('cchdo_bottle', False),
                        help='cchdo: also download bottle files')
    parser.add_argument('--instruments', nargs='+', default=dl.get('wod_instruments', ['ctd', 'apb']),
                        help='wod instrument codes')
    parser.add_argument('--keep-global', action='store_true', help='wod/gebco: keep the global files')
    parser.add_argument('--url', default=dl.get('meop_url'), help='meop: zip URL of the MEOP-CTD release')
    parser.add_argument('--workers', type=int, default=8, help='argo: parallel downloads')
    parser.add_argument('--download-all', action='store_true',
                        help='ssh/gebco: ignore the local copies (ssh_local, gebco_local) and download everything')
    args = parser.parse_args()

    raw = os.path.join(args.datadir, 'raw')
    log(f"{args.source}: writing to {raw} (parameters: {cfg['params_file']})")
    sources = dl.get('sources', ['ssh', 'argo', 'cchdo', 'wod', 'gebco']) if args.source == 'all' else [args.source]
    failed = []
    for source in sources:
        t0 = time.time()
        try:
            if source == 'ssh':
                download_ssh(raw, args.start or dl.get('ssh_start', 1993), args.end, args.lat_max,
                             local=None if args.download_all else dl.get('ssh_local'))
            elif source == 'argo':
                download_argo(raw, args.lat_max, args.gdac, args.bgc, args.workers)
            elif source == 'cchdo':
                download_cchdo(raw, args.lat_max, args.bottle)
            elif source == 'wod':
                download_wod(raw, args.start or dl.get('wod_start', 1980), args.end, args.lat_max,
                             args.instruments, args.keep_global)
            elif source == 'gebco':
                download_gebco(raw, args.lat_max, args.keep_global,
                               local=None if args.download_all else dl.get('gebco_local'))
            elif source == 'meop':
                if not args.url:
                    parser.error('meop needs --url or download.meop_url in params.yaml '
                                 '(zip of the current release on https://www.seanoe.org/data/00343/45461/)')
                download_meop(raw, args.url)
            log(f"{source}: done in {(time.time() - t0) / 60:.1f} min")
        except Exception as err:
            log(f"{source}: FAILED ({type(err).__name__}: {err})")
            failed.append(source)
    if failed:
        sys.exit(f"failed: {', '.join(failed)}")


if __name__ == '__main__':
    main()
