"""
Step 01: collect, quality-control and merge the hydrographic profiles the GEM is built from.

Reads the raw downloads of step 00 (offline, compute node) and puts every profile south of lat_max on one
pressure grid (collect.grid: 2 dbar to 2000 dbar, 10 dbar below), with in-situ temperature t, practical salinity SP,
Absolute Salinity SA and Conservative Temperature CT (TEOS-10).

Per source (params.yaml collect.sources):
  argo     Argo GDAC <wmo>_prof.nc: data mode in argo_modes, primary sampling, JULD/POSITION QC 1/2/5/8,
           PRES/TEMP/PSAL_ADJUSTED with *_ADJUSTED_QC in argo_qc (as in VelaGEM step 00)
  cchdo    CCHDO CF netCDF CTD: WOCE flags in cchdo_qc for pressure, temperature and salinity
  wod_ctd  World Ocean Database ship CTD, wod_apb: seal CTD; WOD flag 0 (accepted) for the cast and every
           level, depth converted to pressure (gsw.p_from_z)
  meop     MEOP-CTD (Argo format files, *_prof.nc); read with the Argo reader, all data modes (untested)
Every profile: interpolated linearly to the pressure grid (collect.grid) between good samples at most
raw_gap dbar apart (per source; no extrapolation) and truncated at its first wider gap, so profiles have
no interior gaps; kept when its first good level is at most p_surf and its last at least p_reach.

Duplicates: profiles of different sources within dup_km and dup_hours are the same cast (e.g. a GO-SHIP
cast in CCHDO and in WOD); the one of the source listed first in collect.sources is kept.

Output (<datadir>/interim/<version>/):
  profiles_<source>.nc       per source, before removing duplicates
  profiles.nc                all sources merged, duplicates removed: dims (profile, pressure),
                             coords time, longitude, latitude, source, platform, cast, p_top, p_bottom
  duplicates.csv             the removed profiles and the profile they duplicate
"""
import glob
import os
import time

import gsw
import numpy as np
import pandas as pd
import xarray as xr
from joblib import Parallel, delayed
from scipy.spatial import cKDTree

from config import get_config, header, log, print_config, timed

ARGO_POS_QC = (b'1', b'2', b'5', b'8')     # JULD_QC / POSITION_QC: good, probably good, changed, interpolated
NCPUS = int(os.environ.get('PBS_NCPUS', 4))     # PBS job: all cpus; login node: 4


# --------------------------------------------------------------------------------------------------
# common: raw profile -> pressure grid
# --------------------------------------------------------------------------------------------------

def pressure_grid(segments):
    """Pressure grid from [start, end, step] segments, e.g. [[0, 2000, 2], [2000, 6000, 10]]."""
    return np.unique(np.concatenate([np.arange(a, b + d / 2, d) for a, b, d in segments])).astype('float64')


def to_grid(p, t, s, grid, raw_gap):
    """Linear interpolation of t, s(p) to the grid between good samples at most raw_gap apart. The profile
    ends at its first wider gap (everything below is dropped), so a profile never has interior gaps."""
    ok = np.isfinite(p) & np.isfinite(t) & np.isfinite(s)
    if ok.sum() < 2:
        return None
    p, order = np.unique(p[ok], return_index=True)
    t, s = t[ok][order], s[ok][order]
    wide = np.where(np.diff(p) > raw_gap)[0]
    if len(wide):
        p, t, s = p[:wide[0] + 1], t[:wide[0] + 1], s[:wide[0] + 1]
    if len(p) < 2:
        return None
    T = np.interp(grid, p, t, left=np.nan, right=np.nan)
    S = np.interp(grid, p, s, left=np.nan, right=np.nan)
    return T.astype('float32'), S.astype('float32')


def _flag(da):
    """Argo char flags as a bytes array (b' ' where missing)."""
    v = da.values
    return v.astype('S1') if v.dtype.kind in 'SUO' else v


def _str(v):
    v = v.decode() if isinstance(v, bytes) else str(v)
    return v.strip()


def _records_to_dataset(records, grid, source):
    if not records:
        return None
    ds = xr.Dataset(
        {'t': (('profile', 'pressure'), np.stack([r['t'] for r in records])),
         'SP': (('profile', 'pressure'), np.stack([r['SP'] for r in records]))},
        coords={'pressure': ('pressure', grid),
                'time': ('profile', np.array([r['time'] for r in records], dtype='datetime64[ns]')),
                'longitude': ('profile', np.array([r['lon'] for r in records], dtype='float64')),
                'latitude': ('profile', np.array([r['lat'] for r in records], dtype='float64')),
                'platform': ('profile', np.array([r['platform'] for r in records], dtype=str)),
                'cast': ('profile', np.array([r['cast'] for r in records], dtype=str))})
    ds = ds.assign_coords(source=('profile', np.full(ds.sizes['profile'], source)))
    return ds


# --------------------------------------------------------------------------------------------------
# readers: one raw file -> list of records {t, SP, time, lon, lat, platform, cast} + counts
# --------------------------------------------------------------------------------------------------

def read_argo_file(path, grid, lat_max, raw_gap, modes, qc, all_modes=False):
    ds = xr.open_dataset(path)
    count = dict(profiles=ds.sizes['N_PROF'], selected=0)
    mode = np.ones(ds.sizes['N_PROF'], bool) if all_modes else np.isin(_flag(ds.DATA_MODE), [m.encode() for m in modes])
    primary = (np.char.startswith(ds.VERTICAL_SAMPLING_SCHEME.values.astype(str), 'Primary')
               if 'VERTICAL_SAMPLING_SCHEME' in ds else np.ones_like(mode))
    posqc = np.isin(_flag(ds.JULD_QC), ARGO_POS_QC) & np.isin(_flag(ds.POSITION_QC), ARGO_POS_QC)
    lon, lat = ds.LONGITUDE.values, ds.LATITUDE.values
    sel = np.where(mode & primary & posqc & (lat < lat_max) & np.isfinite(lon))[0]
    qc = [str(q).encode() for q in qc]
    p, t, s = ds.PRES_ADJUSTED.values, ds.TEMP_ADJUSTED.values, ds.PSAL_ADJUSTED.values
    good = (np.isin(_flag(ds.PRES_ADJUSTED_QC), qc) & np.isin(_flag(ds.TEMP_ADJUSTED_QC), qc) &
            np.isin(_flag(ds.PSAL_ADJUSTED_QC), qc))
    platform = _str(ds.PLATFORM_NUMBER.values[0])
    records = []
    for i in sel:
        k = good[i]
        out = to_grid(p[i, k], t[i, k], s[i, k], grid, raw_gap)
        if out is None:
            continue
        records.append(dict(t=out[0], SP=out[1], time=ds.JULD.values[i], lon=lon[i], lat=lat[i],
                            platform=platform, cast=f"{platform}_{int(ds.CYCLE_NUMBER.values[i]):03d}"))
    ds.close()
    count['selected'] = len(records)
    return records, count


def read_cchdo_file(path, grid, lat_max, raw_gap, qc):
    ds = xr.open_dataset(path)
    count = dict(profiles=ds.sizes['N_PROF'], selected=0)

    def good(var):
        flags = ds[f'{var}_qc'].values if f'{var}_qc' in ds else np.full(ds[var].shape, np.nan)
        return np.isin(flags, qc) | np.isnan(flags)          # no flag given: accept finite values
    if 'ctd_salinity' not in ds or 'ctd_temperature' not in ds:
        return [], count
    p, t, s = ds.pressure.values, ds.ctd_temperature.values, ds.ctd_salinity.values
    ok = good('pressure') & good('ctd_temperature') & good('ctd_salinity')
    records = []
    for i in np.where(ds.latitude.values < lat_max)[0]:
        out = to_grid(p[i, ok[i]], t[i, ok[i]], s[i, ok[i]], grid, raw_gap)
        if out is None:
            continue
        expo = _str(ds.expocode.values[i])
        records.append(dict(t=out[0], SP=out[1], time=ds.time.values[i], lon=float(ds.longitude.values[i]),
                            lat=float(ds.latitude.values[i]), platform=expo,
                            cast=f"{expo}_{_str(ds.station.values[i])}_{int(ds.cast.values[i])}"))
    ds.close()
    count['selected'] = len(records)
    return records, count


def read_wod_file(path, grid, lat_max, raw_gap, instrument):
    ds = xr.open_dataset(path)
    n = ds.sizes['casts']
    count = dict(profiles=n, selected=0)
    if 'Salinity' not in ds or 'Temperature' not in ds:
        return [], count

    def ragged(var):
        rows = ds[f'{var}_row_size'].fillna(0).values.astype('int64')
        start = np.concatenate([[0], np.cumsum(rows)[:-1]])
        return rows, start
    rz, sz = ragged('z')
    rt, st = ragged('Temperature')
    rs, ss = ragged('Salinity')
    z, zf = ds.z.values, ds.z_WODflag.values
    T, Tf = ds.Temperature.values, ds.Temperature_WODflag.values
    S, Sf = ds.Salinity.values, ds.Salinity_WODflag.values
    pT = ds.Temperature_WODprofileflag.fillna(0).values
    pS = ds.Salinity_WODprofileflag.fillna(0).values
    lat, lon, time_ = ds.lat.values, ds.lon.values, ds.time.values
    cruise = ds.WOD_cruise_identifier.values
    uid = ds.wod_unique_cast.values
    records = []
    for i in range(n):
        # Temperature and Salinity share the z levels of the cast (row size equal to z, or 0 when absent)
        if lat[i] >= lat_max or rt[i] != rz[i] or rs[i] != rz[i] or rz[i] < 2 or pT[i] != 0 or pS[i] != 0:
            continue
        zi = z[sz[i]:sz[i] + rz[i]]
        ok = (zf[sz[i]:sz[i] + rz[i]] == 0) & (Tf[st[i]:st[i] + rt[i]] == 0) & (Sf[ss[i]:ss[i] + rs[i]] == 0)
        p = gsw.p_from_z(-zi.astype('float64'), lat[i])
        out = to_grid(p[ok], T[st[i]:st[i] + rt[i]][ok].astype('float64'),
                      S[ss[i]:ss[i] + rs[i]][ok].astype('float64'), grid, raw_gap)
        if out is None:
            continue
        cr = _str(b''.join(cruise[i]) if cruise.ndim == 2 else cruise[i])
        records.append(dict(t=out[0], SP=out[1], time=time_[i], lon=float(lon[i]), lat=float(lat[i]),
                            platform=cr or instrument, cast=f"wod_{int(uid[i])}"))
    ds.close()
    count['selected'] = len(records)
    return records, count


def collect_source(source, cfg, grid):
    c = cfg['collect']
    raw = cfg['dirs']['raw']
    lat_max = cfg['lat_max']
    gap = c['raw_gap'][source] if isinstance(c['raw_gap'], dict) else c['raw_gap']
    if source == 'argo':
        files = sorted(glob.glob(os.path.join(raw, 'argo', 'dac', '*', '*', '*_prof.nc')))
        job = lambda f: read_argo_file(f, grid, lat_max, gap, c['argo_modes'], c['argo_qc'])
    elif source == 'meop':
        files = sorted(glob.glob(os.path.join(raw, 'meop', '**', '*_prof.nc'), recursive=True))
        job = lambda f: read_argo_file(f, grid, lat_max, gap, c['argo_modes'], c['argo_qc'], all_modes=True)
    elif source == 'cchdo':
        files = sorted(glob.glob(os.path.join(raw, 'cchdo', 'ctd', '*.nc')))
        job = lambda f: read_cchdo_file(f, grid, lat_max, gap, c['cchdo_qc'])
    elif source.startswith('wod_'):
        instr = source.split('_', 1)[1]
        files = sorted(glob.glob(os.path.join(raw, 'wod', instr, f'wod_{instr}_*.nc')))
        job = lambda f: read_wod_file(f, grid, lat_max, gap, instr)
    else:
        raise ValueError(f"unknown source {source}")
    if not files:
        log(f"  {source}: no raw files found, skipped (download with: bash submit.sh 00)")
        return None

    results = Parallel(n_jobs=min(NCPUS, len(files)), batch_size=8)(delayed(job)(f) for f in files)
    records = [r for recs, _ in results for r in recs]
    total = {k: sum(cnt[k] for _, cnt in results) for k in results[0][1]}
    log(f"  {source}: {len(files)} files, {total['profiles']} profiles read, {total['selected']} pass QC")
    return _records_to_dataset(records, grid, source)


# --------------------------------------------------------------------------------------------------
# profile selection, TEOS-10, duplicates
# --------------------------------------------------------------------------------------------------

def finish(ds, p_surf, p_reach):
    valid = (np.isfinite(ds.t) & np.isfinite(ds.SP)).values
    has = valid.any(axis=1)
    p = ds.pressure.values
    p_top = np.where(has, p[np.argmax(valid, axis=1)], np.nan)
    p_bot = np.where(has, p[len(p) - 1 - np.argmax(valid[:, ::-1], axis=1)], np.nan)
    keep = has & (p_top <= p_surf) & (p_bot >= p_reach)
    ds = ds.assign_coords(p_top=('profile', p_top), p_bottom=('profile', p_bot)).isel(profile=keep)
    ds = ds.assign_coords(longitude=((ds.longitude + 180) % 360) - 180)
    P = ds.pressure.broadcast_like(ds.t)
    SA = gsw.SA_from_SP(ds.SP, P, ds.longitude, ds.latitude)
    ds['SA'] = SA.astype('float32').where(np.isfinite(ds.SP))
    ds['CT'] = gsw.CT_from_t(ds.SA, ds.t, P).astype('float32')
    attrs = {'t': ('sea_water_temperature', 'degC', 'in-situ temperature (ITS-90)'),
             'SP': ('sea_water_practical_salinity', '1', 'practical salinity'),
             'SA': ('sea_water_absolute_salinity', 'g kg-1', 'Absolute Salinity (TEOS-10)'),
             'CT': ('sea_water_conservative_temperature', 'degC', 'Conservative Temperature (TEOS-10)')}
    for v, (std, units, long) in attrs.items():
        ds[v].attrs = dict(standard_name=std, units=units, long_name=long)
    ds['pressure'].attrs = dict(standard_name='sea_water_pressure', units='dbar')
    return ds, int(has.sum() - keep.sum())


def find_duplicates(ds, sources, dup_km, dup_hours):
    """Index of profiles to drop: a profile of a lower-priority source within dup_km and dup_hours of one
    of a higher-priority source. Distance in (x, y, z, scaled time) space, then checked exactly."""
    R = 6371.0
    lat, lon = np.deg2rad(ds.latitude.values), np.deg2rad(ds.longitude.values)
    hours = (ds.time.values - np.datetime64('1950-01-01')) / np.timedelta64(1, 'h')
    xyz = np.c_[R * np.cos(lat) * np.cos(lon), R * np.cos(lat) * np.sin(lon), R * np.sin(lat),
                hours * dup_km / dup_hours]          # time scaled: dup_hours <-> dup_km
    pairs = cKDTree(xyz).query_pairs(dup_km * np.sqrt(2), output_type='ndarray')
    if len(pairs) == 0:
        return pd.DataFrame(columns=['drop', 'keep'])
    rank = pd.Series(range(len(sources)), index=sources)[ds.source.values].values
    i, j = pairs[:, 0], pairs[:, 1]
    dist = np.linalg.norm(xyz[i, :3] - xyz[j, :3], axis=1)
    close = (dist <= dup_km) & (np.abs(hours[i] - hours[j]) <= dup_hours) & (rank[i] != rank[j])
    i, j = i[close], j[close]
    drop = np.where(rank[i] > rank[j], i, j)
    keep = np.where(rank[i] > rank[j], j, i)
    return pd.DataFrame({'drop': drop, 'keep': keep}).drop_duplicates('drop')


def _argo_access_date(cfg):
    """Date of the Argo profile index used by step 00 (its file time)."""
    files = glob.glob(os.path.join(cfg['dirs']['raw'], 'argo', 'index_*.csv.gz'))
    return pd.Timestamp(os.path.getmtime(max(files, key=os.path.getmtime)), unit='s').strftime('%Y-%m-%d') if files else 'unknown'


def save(ds, path):
    enc = {v: {'zlib': True, 'complevel': 1, 'chunksizes': (min(ds.sizes['profile'], 1000), ds.sizes['pressure'])}
           for v in ['t', 'SP', 'SA', 'CT'] if v in ds}
    ds.to_netcdf(path + '.part', encoding=enc)
    os.replace(path + '.part', path)


# --------------------------------------------------------------------------------------------------

def main():
    t_start = time.time()
    cfg = get_config()
    c = cfg['collect']
    header(f"Southern Ocean GEM | step 01: collect profiles | version {cfg['version']}")
    print_config(cfg, ['collect'])
    outdir = cfg['dirs']['interim']
    os.makedirs(outdir, exist_ok=True)
    grid = pressure_grid(c['grid'])
    log(f"pressure grid: {len(grid)} levels, {grid[0]:g} to {grid[-1]:g} dbar ({c['grid']}); {NCPUS} processes")

    header("READ AND QC PER SOURCE")
    datasets = []
    for source in c['sources']:
        with timed(source):
            ds = collect_source(source, cfg, grid)
            if ds is None:
                continue
            ds, n_short = finish(ds, c['p_surf'], c['p_reach'])
            log(f"  {source}: {ds.sizes['profile']} profiles kept ({n_short} too short: first level > "
                f"{c['p_surf']} or last < {c['p_reach']} dbar)")
            save(ds, os.path.join(outdir, f'profiles_{source}.nc'))
            datasets.append(ds)
    assert datasets, "no profiles from any source"

    header("MERGE AND REMOVE DUPLICATES")
    with timed("merge"):
        ds = xr.concat(datasets, dim='profile')
        dup = find_duplicates(ds, c['sources'], c['dup_km'], c['dup_hours'])
        if len(dup):
            table = pd.DataFrame({
                'drop_source': ds.source.values[dup['drop']], 'drop_cast': ds.cast.values[dup['drop']],
                'keep_source': ds.source.values[dup['keep']], 'keep_cast': ds.cast.values[dup['keep']]})
            table.to_csv(os.path.join(outdir, 'duplicates.csv'), index=False)
            log("duplicates removed per source pair:\n" +
                table.groupby(['drop_source', 'keep_source']).size().to_string())
        keep = np.setdiff1d(np.arange(ds.sizes['profile']), dup['drop'].values)
        ds = ds.isel(profile=keep).sortby('time')
        ds = ds.drop_vars('profile', errors='ignore')
        ds.attrs = {'title': 'Southern Ocean GEM input profiles', 'version': cfg['version'],
                    'history': f"{pd.Timestamp.now(tz='UTC'):%Y-%m-%dT%H:%M:%SZ} scripts/01_collect-profiles.py",
                    'sources': ', '.join(c['sources']), 'lat_max': cfg['lat_max'],
                    'argo_gdac': f"{cfg['download'].get('argo_gdac', 'aws')} mirror of the Argo GDAC, accessed "
                                 f"{_argo_access_date(cfg)}",
                    'argo_doi': f"https://doi.org/{c.get('argo_snapshot', '10.17882/42182')} (nearest monthly snapshot)",
                    'raw_gap': str(c['raw_gap'])}
        save(ds, os.path.join(outdir, 'profiles.nc'))

    header("SUMMARY")
    src = pd.Series(ds.source.values)
    deep = pd.Series(ds.source.values[ds.p_bottom.values >= 2000])
    winter = pd.Series(ds.source.values[pd.DatetimeIndex(ds.time.values).month.isin([6, 7, 8, 9])])
    print(pd.DataFrame({'profiles': src.value_counts(), 'reach 2000 dbar': deep.value_counts(),
                        'Jun-Sep': winter.value_counts()}).fillna(0).astype(int).to_string(), flush=True)
    log(f"saved {ds.sizes['profile']} profiles: {os.path.join(outdir, 'profiles.nc')}")
    log(f"total time {(time.time() - t_start) / 60:.1f} min")


if __name__ == '__main__':
    main()
