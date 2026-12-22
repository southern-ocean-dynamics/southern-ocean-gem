"""
GEM fields from SSH: daily ADT -> D (sogem.index) -> CT, SA (time, pressure, latitude, longitude) from the
lookup table (sogem.gem). Used by scripts/04_product.py and by other code (e.g. VelaGEM):

    lut = xr.open_dataset('sogem_lut.nc')
    adt = load_adt(cfg, '2024-01-01', '2024-01-31', west=135, east=165, south=-60, north=-45)
    ds = gem_from_adt(lut, adt, pressure=np.arange(0, 2001, 10))

gem_from_adt takes any ADT DataArray with dims (time, latitude, longitude) and a datetime time coordinate,
so it also works on ADT that was read or regridded elsewhere.

    ds = velocities(ds)              # + geostrophic (ug, vg) and gradient-wind (ugw, vgw) velocities

velocities uses oceanpy as VelaGEM does (velagem/src/03_gradient-wind.py): the dynamic height anomaly of the GEM
fields referenced to the surface (oceanpy dyn_hght_anomaly, p_ref = 0) gives the baroclinic shear, which is
added to the surface geostrophic velocity from ADT (oceanpy GeostrophicVelocity, combined mode); the
gradient-wind velocity corrects it for the curvature of the streamlines (GradientWindVelocity; Holton 2004).
References: Meijers et al. (2011, JTECH 28, 548-568); Meijer et al. (2022, JPO 52, 1073-1089; 2025, JPO 55,
2377-2399).
"""
import os

import gsw
import netCDF4
import numpy as np
import pandas as pd
import xarray as xr

from . import fronts, ssh
from .gem import evaluate
from .index import index_from_adt


def lon_select(lon, west, east):
    """Indices of lon (any convention) in [west, east] going east (west > east crosses the date line;
    east == west, e.g. -180 and 180: all), ordered from west to east, and the longitudes continuous from
    west (may exceed 180)."""
    rel = (np.asarray(lon, 'float64') - west) % 360
    span = (east - west) % 360 or 360
    k = np.where(rel < span if span == 360 else rel <= span)[0]
    k = k[np.argsort(rel[k])]
    return k, west + rel[k]


def load_adt(cfg, start, end, west=-180, east=180, south=-90, north=None, stride=1):
    """Daily DUACS ADT and flag_ice (time, latitude, longitude) for a region and period from the av17 copy
    and the raw/ssh downloads (sogem.ssh.ssh_days). stride: keep every stride-th grid point (1 = 0.125°)."""
    north = cfg['lat_max'] if north is None else north
    days = ssh.ssh_days(cfg)
    want = pd.date_range(start, end, freq='D').values.astype('datetime64[D]')
    missing = [d for d in want if d not in days]
    if missing:
        raise ValueError(f"{len(missing)} days without ADT, first {missing[0]}")
    adt, ice = [], []
    for d in want:
        lat, lon, a, f = ssh._load(*days[d], north)
        j = np.where((lat >= south) & (lat <= north))[0][::stride]
        i, lon_out = lon_select(lon, west, east)
        i, lon_out = i[::stride], lon_out[::stride]
        adt.append(a[np.ix_(j, i)].astype('float32'))
        ice.append(f[np.ix_(j, i)].astype('float32'))
    coords = {'time': want.astype('datetime64[ns]'), 'latitude': lat[j], 'longitude': lon_out}
    dims = ('time', 'latitude', 'longitude')
    return xr.Dataset({'adt': (dims, np.stack(adt), dict(units='m', long_name='DUACS L4 absolute dynamic topography')),
                       'flag_ice': (dims, np.stack(ice), dict(long_name='DUACS flag_ice'))}, coords=coords)


def bathymetry_grid(gebco, lat_max, cache=None, res=0.125):
    """Ocean depth (m, positive down; 0 on land) on the DUACS 0.125° grid south of lat_max + 1: mean GEBCO
    elevation per 0.125° cell (the 15" GEBCO grid has 30 x 30 points per cell). Saved to / read from cache."""
    if cache and os.path.exists(cache):
        return xr.open_dataarray(cache).load()
    n = int(round(res * 240))                                         # GEBCO points per cell
    nlat = int(np.ceil((lat_max + 1 + 90) / res))
    lat = -90 + res * (np.arange(nlat) + 0.5)
    lon = -180 + res * (np.arange(int(360 / res)) + 0.5)
    depth = np.zeros((nlat, len(lon)), 'float32')
    with netCDF4.Dataset(gebco) as nc:
        for j0 in range(0, nlat, 40):                                 # 40 cell rows at a time
            j1 = min(nlat, j0 + 40)
            e = nc['elevation'][j0 * n:j1 * n, :].astype('float32')
            m = e.reshape(j1 - j0, n, len(lon), n).mean(axis=(1, 3))
            depth[j0:j1] = np.maximum(-m, 0)
    da = xr.DataArray(depth, coords={'latitude': lat, 'longitude': lon}, dims=('latitude', 'longitude'), name='depth',
                      attrs=dict(units='m', long_name=f'ocean depth, mean GEBCO elevation per {res}° cell',
                                 source=os.path.basename(gebco)))
    if cache:
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        tmp = f'{cache}.part{os.getpid()}'                           # unique: two jobs may build it at once
        da.to_netcdf(tmp)
        os.replace(tmp, cache)
    return da


def depth_on(bathy, lat, lon):
    """Depth of a bathymetry_grid at grid-cell centres lat, lon (1-D, any longitude convention): (lat, lon)."""
    res = float(bathy.latitude[1] - bathy.latitude[0])
    j = np.round((np.asarray(lat) - bathy.latitude.values[0]) / res).astype(int)
    i = np.round(((np.asarray(lon) - bathy.longitude.values[0]) % 360) / res).astype(int) % bathy.sizes['longitude']
    return bathy.values[np.ix_(j, i)]


def adt_fit_from_lut(lut):
    """The ADT -> D fit stored in the lookup table, in the form sogem.index.index_from_adt expects."""
    return {'centres': lut.longitude.values, 'coef': lut.adt_coef.values,
            'nharm': (lut.sizes['adt_term'] - 2) // 2}


def gem_from_adt(lut, adt, pressure=None, flag_ice=None, seasonal=True, trend=True, domain=True,
                 variables=('CT', 'SA'), depth=None, domain_run=2.0):
    """CT, SA (time, pressure, latitude, longitude) and D (time, latitude, longitude) from ADT.

    adt: DataArray (time, latitude, longitude), or a Dataset with 'adt' (and 'flag_ice'); pressure: levels
    (dbar) of the lookup table to return (default all); flag_ice: NaN where > 0 (default: the Dataset's
    flag_ice if present); seasonal: seasonal terms in ADT -> D and in the GEM (False: annual mean);
    trend: evaluate the trend term at the actual year (False: the reference year); domain: NaN outside the
    fronts stored in the table, and (domain_run, degrees latitude) south of the first stretch of that length
    below the southern front D / north of the first stretch above the northern front D along each meridian (sogem.fronts.
    domain_columns; the cut latitudes a running median over domain_run degrees of longitude; needs a regular
    latitude grid, None: D test only); depth: ocean depth (m, positive down) on the (latitude, longitude) grid of
    adt, NaN below the seafloor (pressure from depth with gsw.p_from_z)."""
    if isinstance(adt, xr.Dataset):
        flag_ice = adt.get('flag_ice') if flag_ice is None else flag_ice
        adt = adt['adt']
    adt = adt.transpose('time', 'latitude', 'longitude')
    lt = lut if pressure is None else lut.sel(pressure=np.asarray(pressure, 'float64'))
    if not seasonal:
        lt = lt.sel(term=[t for t in lt.term.values if t in ('mean', 'trend')])
    t = pd.DatetimeIndex(adt.time.values)
    doy = (t.dayofyear - 1 + (t.hour * 3600 + t.minute * 60 + t.second) / 86400).values
    year = (t.year + (t.dayofyear - 0.5) / 365.25).values
    lat2, lon2 = np.meshgrid(adt.latitude.values, adt.longitude.values, indexing='ij')
    lonf = ((lon2.ravel() + 180) % 360) - 180
    fit = adt_fit_from_lut(lut)
    if not seasonal:
        fit = dict(fit, coef=np.where(np.arange(fit['coef'].shape[1]) >= 2, 0, fit['coef']))
    nt, ny, nx = adt.shape
    npr = lt.sizes['pressure']
    out = {v: np.full((nt, npr, ny, nx), np.nan, 'float32') for v in variables}
    Dout = np.full((nt, ny, nx), np.nan, 'float32')
    below = None
    if depth is not None:
        pb = gsw.p_from_z(-np.asarray(depth, 'float64'), lat2)                      # seafloor pressure (lat, lon)
        below = lt.pressure.values[:, None, None] > pb[None]
    for k in range(nt):
        a = adt.values[k].ravel().astype('float64')
        if flag_ice is not None:
            a = np.where(np.asarray(flag_ice)[k].ravel() > 0, np.nan, a)
        D = index_from_adt(fit, a, np.full(a.size, doy[k]), lonf)
        Dout[k] = D.reshape(ny, nx)
        if domain and domain_run and 'front_D' in lut and ny > 1:
            lon1 = lonf.reshape(ny, nx)[0]
            ds_, dn_ = (fronts.at_lon(lut.front_D.sel(front=s).values, lut.longitude.values, lon1) for s in ('south', 'north'))
            inside = fronts.domain_columns(Dout[k], adt.latitude.values, ds_, dn_, domain_run,
                                           lon=adt.longitude.values, lon_run=domain_run)
            D = np.where(inside.ravel(), D, np.nan)
        res = evaluate(lt, D, np.full(a.size, doy[k]), lonf, year=np.full(a.size, year[k]) if trend else None,
                       variables=variables, domain=domain)
        for v, r in zip(variables, res):
            out[v][k] = r.T.reshape(npr, ny, nx)
            if below is not None:
                out[v][k][below] = np.nan
    coords = {'time': adt.time.values, 'pressure': lt.pressure.values, 'latitude': adt.latitude.values,
              'longitude': adt.longitude.values}
    ds = xr.Dataset({v: (('time', 'pressure', 'latitude', 'longitude'), out[v], dict(lut[v].attrs))
                     for v in variables}, coords=coords)
    for v in variables:
        ds[v].attrs['long_name'] = {'CT': 'Conservative Temperature', 'SA': 'Absolute Salinity'}.get(v, v)
    ds['D'] = (('time', 'latitude', 'longitude'), Dout,
               dict(units='m', long_name=f"GEM index from ADT ({lut.attrs.get('index', 'D')})"))
    ds['adt'] = adt.astype('float32')
    ds['pressure'].attrs = dict(units='dbar', positive='down')
    if depth is not None:
        ds['depth'] = (('latitude', 'longitude'), np.asarray(depth, 'float32'), dict(units='m', long_name='ocean depth'))
    ds.attrs = dict(source=f"Southern Ocean GEM {lut.attrs.get('version', '')} lookup table "
                           f"(code {lut.attrs.get('code_version', '')})",
                    seasonal=str(seasonal), trend=str(trend), domain=str(domain))
    return ds


VELOCITIES = ('ug', 'vg', 'ugw', 'vgw')


def velocities(ds, variables=VELOCITIES, smooth=None, pressure=None):
    """ds (from gem_from_adt: CT, SA (time, pressure, latitude, longitude) and adt) with geostrophic (ug, vg) and
    gradient-wind (ugw, vgw) velocities (m/s) added, NaN where CT is NaN (outside the domain, below the seafloor).

    Geostrophic: surface velocity from ADT plus the baroclinic shear of the dynamic height anomaly referenced to
    the surface, deltaD(p; 0) (oceanpy.obs.velocity.dyn_hght_anomaly with p_ref = 0, i.e.
    gsw.geo_strf_dyn_height). Gradient wind: the geostrophic speed corrected for the curvature of the streamlines
    (oceanpy GradientWindVelocity). smooth: passed to oceanpy's StreamFunction (None: no smoothing). Gradients on
    the WGS84 ellipsoid; the edges of a region use one-sided differences, a circumpolar grid (longitudes covering
    360°) is padded periodically so the gradients are continuous across its seam. pressure: return the velocities
    on these levels (and 0 dbar) only (deltaD still integrates the full column; saves memory for maps), as a new
    dataset with the velocities and adt."""
    import contextlib
    import io
    import oceanpy as op
    from oceanpy.obs.velocity import dyn_hght_anomaly
    from .var_attrs import cf_attrs
    lon = ds['longitude'].values
    dlon = float(np.median(np.diff(lon)))
    npad = 4 if lon[-1] - lon[0] + dlon > 360 - 1e-6 else 0              # circumpolar: wrap a few columns
    full = ds
    if npad:
        west = ds.isel(longitude=slice(-npad, None)).assign_coords(longitude=lon[-npad:] - 360)
        east = ds.isel(longitude=slice(0, npad)).assign_coords(longitude=lon[:npad] + 360)
        ds = xr.concat([west, ds, east], 'longitude', data_vars='minimal', coords='minimal', compat='override')
    dims = ds['CT'].dims
    with contextlib.redirect_stdout(io.StringIO()):                     # dyn_hght_anomaly prints its p_ref
        deltaD = dyn_hght_anomaly(ds, variables=('CT', 'SA', 'pressure'),
                                  coordinates=('longitude', 'latitude', 'pressure'), p_ref=0).deltaD
    deltaD = deltaD.transpose(*dims)
    if pressure is not None:
        # the shear is referenced to the shallowest level given (oceanpy combined mode), so keep the surface
        sel = dict(pressure=np.union1d([0.0], np.asarray(pressure, 'float64')))
        deltaD = deltaD.sel(sel)
        ds = ds.sel(sel)
        full = full.sel(sel)[['adt']]
    grid = op.Grid({'X': 'longitude', 'Y': 'latitude'}, proj='wgs84')
    gw = op.GradientWindVelocity(grid, adt=ds['adt'], deltaD=deltaD, smooth=smooth)
    out = {**gw.geostrophic.compute(verbose=False)[['ug', 'vg']], **gw.compute(verbose=False)[['ugw', 'vgw']]}
    wet = np.isfinite(ds['CT'])
    for v in variables:
        x = out[v].transpose(*ds['CT'].dims).where(wet).astype('float32')
        full[v] = x.isel(longitude=slice(npad, x.sizes['longitude'] - npad)).assign_coords(longitude=lon) if npad else x
        full[v].attrs = cf_attrs(v)
    return full
