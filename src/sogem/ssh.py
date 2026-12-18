"""
SSH (DUACS L4 ADT) at profile times and positions.

Daily fields come from two places (see scripts/00_download-data.py):
  - an existing copy read in place (download.ssh_local: av17, one global file per day,
    <local>/<year>/<month>/dt_global_allsat_phy_l4_<YYYYMMDD>_<production>.nc), and
  - the downloaded files <raw>/ssh/cmems-ssh_<my|nrt>_<YYYYMMDD>-<YYYYMMDD>_s-90_n<lat>.nc (south of lat_max).
The downloaded files take precedence where both exist.

    days = ssh_days(cfg)                                     # date -> (file, time index)
    adt, ice = collocate(days, time, lon, lat, lat_max)      # bilinear in space, linear in time
"""
import glob
import os

import netCDF4
import numpy as np
from joblib import Parallel, delayed

# no xarray/pandas at module level: the joblib workers import this module, and importing xarray (with its
# backend plugins) in 28 processes at once from the conda container took minutes


def ssh_days(cfg):
    """dict: day (numpy datetime64[D]) -> (path, index along time) for every available daily ADT field."""
    days = {}
    local = cfg.get('download', {}).get('ssh_local')
    if local and os.path.isdir(local):
        for f in glob.glob(os.path.join(local, '*', '*', 'dt_global_allsat_phy_l4_*.nc')):
            d = os.path.basename(f).split('_')[-2]
            days[np.datetime64(f'{d[:4]}-{d[4:6]}-{d[6:8]}', 'D')] = (f, 0)
    for f in sorted(glob.glob(os.path.join(cfg['dirs']['raw'], 'ssh', 'cmems-ssh_*.nc'))):
        with netCDF4.Dataset(f) as nc:
            t = netCDF4.num2date(nc['time'][:], nc['time'].units, only_use_cftime_datetimes=False,
                                 only_use_python_datetimes=True)
            for k, tt in enumerate(t):
                days[np.datetime64(tt, 'D')] = (f, k)
    return days


def _load(path, k, lat_max):
    """ADT and flag_ice of one day south of lat_max + 1 (latitude ascending, longitude -180..180)."""
    with netCDF4.Dataset(path) as nc:
        lat = nc['latitude'][:].data.astype('float64')
        j = np.where(lat <= lat_max + 1)[0]
        lon = nc['longitude'][:].data.astype('float64')
        adt = nc['adt'][k, j[0]:j[-1] + 1, :].astype('float64').filled(np.nan)
        ice = (nc['flag_ice'][k, j[0]:j[-1] + 1, :].astype('float64').filled(0) if 'flag_ice' in nc.variables
               else np.zeros_like(adt))
    return lat[j[0]:j[-1] + 1], lon, adt, ice


def _bilinear(lat_g, lon_g, field, lat, lon):
    """Bilinear interpolation on a regular grid, periodic in longitude; NaN if any corner is NaN."""
    dlat, dlon = lat_g[1] - lat_g[0], lon_g[1] - lon_g[0]
    y = (lat - lat_g[0]) / dlat
    x = ((lon - lon_g[0]) % 360) / dlon
    j0 = np.clip(np.floor(y).astype(int), 0, len(lat_g) - 2)
    i0 = np.floor(x).astype(int) % len(lon_g)
    i1 = (i0 + 1) % len(lon_g)
    wy, wx = y - j0, x - np.floor(x)
    return ((1 - wy) * ((1 - wx) * field[j0, i0] + wx * field[j0, i1]) +
            wy * ((1 - wx) * field[j0 + 1, i0] + wx * field[j0 + 1, i1]))


def _collocate_chunk(days, day_list, groups, time, lon, lat, lat_max):
    out = []
    cache = {}
    for d in day_list:
        idx = groups[d]
        fields = []
        for dd in (d, d + np.timedelta64(1, 'D')):
            if dd not in cache:
                cache = {k: v for k, v in cache.items() if k >= d}           # keep memory bounded
                cache[dd] = _load(*days[dd], lat_max) if dd in days else None
            fields.append(cache[dd])
        frac = (time[idx] - d) / np.timedelta64(1, 'D')                      # fields valid at 00:00 UTC
        vals = []
        for v in (2, 3):
            a = [np.full(len(idx), np.nan) if f is None else _bilinear(f[0], f[1], f[v], lat[idx], lon[idx])
                 for f in fields]
            vals.append((1 - frac) * a[0] + frac * a[1])
        out.append((idx, vals[0], vals[1]))
    return out


def collocate(days, time, lon, lat, lat_max=-30, n_jobs=4):
    """ADT (m) and flag_ice (0-1, interpolated) at each profile; NaN where no field is available."""
    time = np.asarray(time, 'datetime64[ns]')
    lon, lat = np.asarray(lon, 'float64'), np.asarray(lat, 'float64')
    day = time.astype('datetime64[D]')
    order = np.argsort(day, kind='stable')
    u, start = np.unique(day[order], return_index=True)
    groups = {d: idx for d, idx in zip(u, np.split(order, start[1:])) if d in days}
    day_list = sorted(groups)
    adt, ice = np.full(len(time), np.nan), np.full(len(time), np.nan)
    if not day_list:
        return adt, ice
    chunks = np.array_split(np.array(day_list), max(1, min(len(day_list), n_jobs * 2)))
    res = Parallel(n_jobs=n_jobs)(delayed(_collocate_chunk)(days, list(c), {d: groups[d] for d in c},
                                                            time, lon, lat, lat_max) for c in chunks if len(c))
    for part in res:
        for idx, a, f in part:
            adt[idx], ice[idx] = a, f
    return adt, ice
