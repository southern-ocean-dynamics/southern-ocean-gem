"""
Step 05: evaluate a month of a step 04 product against the profiles of that month, and make maps.

The product is sampled at each profile (nearest grid point, the profile's day) and compared with:
  - GEM seasonal: the product (ADT -> D with seasonal terms -> seasonal GEM);
  - GEM static: the annual-mean GEM (+ trend) at the same D;
  - WOA23: the monthly climatology of that month (2005-2014 'B5C2' and all years 'decav'; to 1500 m).
Use a held-out version (e.g. params_holdout-2024.yaml: GEM fitted to 2000-2023) so the profiles are independent.

Input:  <datadir>/processed/<version>/products/<region>/sogem_<region>_<month>.nc (step 04), sogem_lut.nc,
        profiles.nc (step 01), WOA23 (av17)
Output: <datadir>/processed/<version>/products/<region>/evaluation_<month>/report.md (+ png, csv), mean_<month>.nc
        (monthly mean CT, SA, D, ADT, MLD, fronts) and profiles_<month>.nc (rms misfit per profile), for notebooks
"""
import glob
import os
import time

import gsw
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import netCDF4
import numpy as np
import pandas as pd
import xarray as xr

from config import get_config, header, log, print_config, timed
from oceanpy.plot.maps import south_polar_axes
from sogem import evaluate as ev
from sogem import fronts, gem

WOA = '/g/data/av17/access-nri/OM3/woa23/woa23_{period}_{v}{month:02d}_04.nc'
WOA_PERIODS = {'B5C2': 'WOA23 2005-2014', 'decav': 'WOA23 all years'}
BINS = (0, 50, 100, 200, 300, 500, 800, 1000, 1500, 2000, 3000, 6000)


class Report:
    def __init__(self, path):
        self.path, self.lines = path, []
        os.makedirs(os.path.dirname(path), exist_ok=True)

    def add(self, *text):
        self.lines += list(text) + ['']

    def table(self, df, name, floatfmt='.3f'):
        df.to_csv(os.path.join(os.path.dirname(self.path), f'{name}.csv'))
        self.add(df.to_markdown(floatfmt=floatfmt))

    def fig(self, fig, name, caption):
        fig.savefig(os.path.join(os.path.dirname(self.path), f'{name}.png'), dpi=150, bbox_inches='tight')
        plt.close(fig)
        self.add(f'![{caption}]({name}.png)', f'*{caption}*')

    def save(self):
        with open(self.path, 'w') as f:
            f.write('\n'.join(self.lines))


def read_profiles(path, t0, t1, box, pressure):
    """Profiles in [t0, t1) and the box: metadata (DataFrame) and CT, SA at the product pressures."""
    with xr.open_dataset(path) as ds:
        t = pd.DatetimeIndex(ds.time.values)
        lon, lat = ds.longitude.values, ds.latitude.values
        west, east, south, north = box
        inlon = ((lon - west) % 360) <= (((east - west) % 360) or 360)
        k = np.where((t >= t0) & (t < t1) & inlon & (lat >= south) & (lat <= north))[0]
        meta = pd.DataFrame({'time': t[k], 'longitude': lon[k], 'latitude': lat[k], 'source': ds.source.values[k],
                             'platform': ds.platform.values[k], 'p_bottom': ds.p_bottom.values[k]})
        lev = np.where(np.isin(ds.pressure.values, pressure))[0]
    with netCDF4.Dataset(path) as nc:
        out = []
        for v in ('CT', 'SA'):
            X = np.full((len(k), len(lev)), np.nan, 'float32')
            for s in range(0, len(k), 500):
                rows = k[s:s + 500]
                blk = nc[v][rows.min():rows.max() + 1, lev[0]:lev[-1] + 1]
                X[s:s + 500] = np.ma.filled(blk, np.nan)[rows - rows.min()][:, lev - lev[0]]
            out.append(X)
    return meta, out[0], out[1]


def grid_index(meta, ds):
    """Nearest product grid point and day of each profile."""
    lat, lon = ds.latitude.values, ds.longitude.values
    j = np.clip(np.round((meta.latitude.values - lat[0]) / (lat[1] - lat[0])).astype(int), 0, len(lat) - 1)
    i = np.round(((meta.longitude.values - lon[0]) % 360) / (lon[1] - lon[0])).astype(int)
    ok_i = i < len(lon)
    i = np.minimum(i, len(lon) - 1)
    day = pd.DatetimeIndex(ds.time.values).normalize()
    k = np.searchsorted(day.values, meta.time.dt.normalize().values)
    ok = ok_i & (k < len(day)) & (np.abs(lat[j] - meta.latitude.values) <= (lat[1] - lat[0]))
    return j, i, np.minimum(k, len(day) - 1), ok


def woa_at(meta, month, period, pressure):
    """WOA23 monthly CT, SA at the profiles (nearest 0.25° cell), interpolated to pressure; NaN below 1500 m."""
    out = []
    t = xr.open_dataset(WOA.format(period=period, v='t', month=month), decode_times=False)
    s = xr.open_dataset(WOA.format(period=period, v='s', month=month), decode_times=False)
    sel = dict(lat=xr.DataArray(meta.latitude.values, dims='p'), lon=xr.DataArray(meta.longitude.values, dims='p'))
    T = t.t_an.isel(time=0).sel(**sel, method='nearest').values.T          # (p, depth)
    S = s.s_an.isel(time=0).sel(**sel, method='nearest').values.T
    z = t.depth.values
    lat, lon = meta.latitude.values[:, None], meta.longitude.values[:, None]
    P = gsw.p_from_z(-z[None, :], lat)
    SA = gsw.SA_from_SP(S, P, lon, lat)
    CT = gsw.CT_from_t(SA, T, P)
    for X in (CT, SA):
        Y = np.full((len(meta), len(pressure)), np.nan)
        for n in range(len(meta)):
            ok = np.isfinite(X[n])
            if ok.sum() > 1:
                Y[n] = np.interp(pressure, P[n, ok], X[n, ok], left=np.nan, right=np.nan)
        out.append(Y)
    return out


def rms_by_bin(err, p, bins=BINS):
    rows = {}
    for a, b in zip(bins[:-1], bins[1:]):
        k = (p >= a) & (p < b)
        if k.any() and np.isfinite(err[:, k]).any():
            rows[f'{a}-{b}'] = np.sqrt(np.nanmean(err[:, k] ** 2))
    return pd.Series(rows)


def save_month(outdir, month, ds, lut, mean, mld, p, fnames):
    """Monthly mean CT, SA, D, ADT and MLD of the product, and the fronts of the table: mean_<month>.nc."""
    yx = ('latitude', 'longitude')
    out = xr.Dataset({'CT': (('pressure',) + yx, mean['CT'].astype('float32'), dict(units='degC', long_name='Conservative Temperature')),
                      'SA': (('pressure',) + yx, mean['SA'].astype('float32'), dict(units='g/kg', long_name='Absolute Salinity')),
                      'D': (yx, mean['D'].astype('float32'), ds.D.attrs),
                      'adt': (yx, mean['adt'].astype('float32'), ds.adt.attrs),
                      'mld': (yx, mld.astype('float32'), dict(units='dbar', long_name='mixed-layer depth of the monthly mean')),
                      'depth': (yx, ds.depth.values, ds.depth.attrs),
                      'front_D': lut.front_D.rename(longitude='window'),
                      'front_adt': lut.front_adt.rename(longitude='window')},
                     coords={'pressure': p, 'latitude': ds.latitude.values, 'longitude': ds.longitude.values},
                     attrs=dict(ds.attrs, month=month, fronts=fnames, description='monthly mean of the daily product'))
    out.to_netcdf(os.path.join(outdir, f'mean_{month}.nc'),
                  encoding={v: dict(zlib=True, complevel=4) for v in ('CT', 'SA', 'D', 'adt', 'mld')})


def save_profiles(outdir, month, meta, inside, models, CT, SA, p, bins=(0, 100, 500, 1500)):
    """Per profile: position, time, inside the domain, and rms misfit per model, variable and pressure bin:
    profiles_<month>.nc."""
    out = xr.Dataset({c: ('profile', meta[c].values) for c in ('time', 'longitude', 'latitude')},
                     attrs=dict(month=month, description='rms misfit (model - observed) per profile and pressure bin'))
    out['source'] = ('profile', meta.source.values.astype(str))
    out['platform'] = ('profile', meta.platform.values.astype(str))
    out['inside'] = ('profile', inside, dict(long_name='inside the GEM domain (D between the fronts, no ice)'))
    labels = [f'{a}-{b}' for a, b in zip(bins[:-1], bins[1:])]
    out = out.assign_coords(model=list(models), pbin=labels)
    for vi, (v, obs) in enumerate((('CT', CT), ('SA', SA))):
        r = np.full((len(meta), len(models), len(labels)), np.nan, 'float32')
        for mi, mv in enumerate(models.values()):
            e = mv[vi] - obs
            for bi, (a, b) in enumerate(zip(bins[:-1], bins[1:])):
                k = (p >= a) & (p < b)
                with np.errstate(all='ignore'):
                    r[:, mi, bi] = np.sqrt(np.nanmean(e[:, k] ** 2, axis=1))
        out[f'rms_{v}'] = (('profile', 'model', 'pbin'), r, dict(units='degC' if v == 'CT' else 'g/kg'))
    out.to_netcdf(os.path.join(outdir, f'profiles_{month}.nc'))


def main():
    t_start = time.time()
    cfg = get_config()
    opt = cfg['evaluate']
    region, month = opt['region'], opt['month']
    header(f"Southern Ocean GEM | step 05: evaluate {region} {month} | version {cfg['version']}")
    print_config(cfg, ['evaluate'])
    box = cfg['product']['regions'][region]
    pdir = os.path.join(cfg['dirs']['processed'], 'products', region)
    outdir = os.path.join(pdir, f'evaluation_{month}')
    rep = Report(os.path.join(outdir, 'report.md'))
    t0 = pd.Timestamp(month)
    t1 = t0 + pd.offsets.MonthBegin(1)
    fit_years = cfg['gem']['fit_years']
    rep.add(f"# Southern Ocean GEM {cfg['version']}: {region}, {month}", '',
            f"GEM fitted to profiles of {fit_years[0]}-{fit_years[1] or 'now'}; profiles of {month} "
            f"{'are independent' if fit_years[1] and fit_years[1] < t0.year else 'were used in the fit'}. "
            f"Generated {pd.Timestamp.now():%Y-%m-%d %H:%M} by scripts/05_evaluate-product.py.")

    with timed("open product and lookup table"):
        files = sorted(glob.glob(os.path.join(pdir, f'sogem_{region}_{month}.nc')))
        assert files, f"no product for {region} {month} in {pdir}: run step 04 first"
        ds = xr.open_dataset(files[0])
        p = ds.pressure.values
        lut = xr.open_dataset(os.path.join(cfg['dirs']['processed'], 'sogem_lut.nc')).sel(pressure=p).load()

    with timed("profiles of the month"):
        meta, CT, SA = read_profiles(os.path.join(cfg['dirs']['profiles'], 'profiles.nc'), t0, t1, box, p)
        j, i, k, okg = grid_index(meta, ds)
        log(f"  {len(meta)} profiles in the region: {meta.source.value_counts().to_dict()}")

    with timed("sample the product at the profiles, monthly means"):
        G = {v: np.full(CT.shape, np.nan, 'float32') for v in ('CT', 'SA')}
        Dp = np.full(len(meta), np.nan)
        sums = {v: 0 for v in ('CT', 'SA', 'D', 'adt')}
        cnt = 0
        for day in range(ds.sizes['time']):
            d = ds.isel(time=day).load()
            m = okg & (k == day)
            for v in ('CT', 'SA'):
                G[v][m] = d[v].values[:, j[m], i[m]].T
                sums[v] = sums[v] + np.nan_to_num(d[v].values)
            Dp[m] = d.D.values[j[m], i[m]]
            sums['D'] = sums['D'] + np.nan_to_num(d.D.values)
            sums['adt'] = sums['adt'] + np.nan_to_num(d.adt.values)
            cnt += 1
            fin = np.isfinite(d.CT.values)
            sums['n'] = sums.get('n', 0) + fin
        mean = {v: np.where(sums['n'] > 0, sums[v] / np.maximum(sums['n'], 1), np.nan) for v in ('CT', 'SA')}
        mean.update({v: sums[v] / cnt for v in ('D', 'adt')})
        inside = np.isfinite(G['CT'][:, np.searchsorted(p, 100)])
        log(f"  {inside.sum()} of {len(meta)} profiles inside the GEM domain (and not under ice)")

    with timed("static GEM and WOA23 at the profiles"):
        doy = (meta.time.dt.dayofyear - 1).values.astype(float)
        year = (meta.time.dt.year + (meta.time.dt.dayofyear - 0.5) / 365.25).values
        S = gem.evaluate(lut, Dp, doy, meta.longitude.values, year, terms=['mean', 'trend'])
        models = {'GEM seasonal': (G['CT'], G['SA']), 'GEM static': (S[0], S[1])}
        for per, lab in WOA_PERIODS.items():
            try:
                models[lab] = tuple(woa_at(meta, t0.month, per, p))
            except FileNotFoundError as e:
                log(f"  {lab}: {e}")

    # ---------------------------------------------------------------------------------------------
    header("MISFIT")
    rep.add('## 1. Misfit at the profiles',
            f"{inside.sum()} profiles inside the GEM domain (D between the fronts, no ice): "
            f"{meta[inside].source.value_counts().to_dict()}. rms over the same points for every model "
            '(WOA23 monthly fields end at 1500 m, so deeper bins compare the GEM versions only).')
    tabs = {}
    for vi, (v, unit) in enumerate([('CT', '°C'), ('SA', 'g/kg')]):
        obs = (CT, SA)[vi][inside]
        com = np.isfinite(obs)
        for mname, mv in models.items():
            x = mv[vi][inside]
            if 'WOA' in mname:
                com &= np.isfinite(x) | (p[None, :] > 1500)
            else:
                com &= np.isfinite(x)
        cols = {}
        for mname, mv in models.items():
            e = np.where(com, mv[vi][inside] - obs, np.nan)
            cols[mname] = rms_by_bin(e, p)
        t = pd.DataFrame(cols).reindex(list(cols['GEM seasonal'].index))
        t.index.name = f'{v} rms ({unit}), dbar'
        tabs[v] = t
        rep.table(t, f'rms_{v}', floatfmt='.3f')
    for src in sorted(meta[inside].source.unique()):
        if src == 'argo':
            continue
        s = inside & (meta.source.values == src)
        cols = {m: rms_by_bin(mv[0][s] - CT[s], p) for m, mv in models.items()}
        rep.add(f'CT rms (°C), {src} profiles only ({s.sum()}):')
        rep.table(pd.DataFrame(cols).reindex(list(cols['GEM seasonal'].index)), f'rms_CT_{src}', floatfmt='.3f')
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.5), sharey=True)
    for ax, (v, t) in zip(axs, tabs.items()):
        mid = [np.mean([float(x) for x in b.split('-')]) for b in t.index]
        for c in t.columns:
            ax.plot(t[c].values, mid, 'o-', label=c)
        ax.set(xlabel=f'{v} rms', yscale='log', title=v)
        ax.grid(lw=0.3)
    axs[0].invert_yaxis()
    axs[0].set_ylabel('pressure (dbar)')
    axs[0].legend(fontsize=8)
    rep.fig(fig, 'rms_profile', f'rms misfit at the {month} profiles against pressure.')

    # ---------------------------------------------------------------------------------------------
    header("MAPS")
    import cartopy.crs as ccrs
    pc = ccrs.PlateCarree()
    lon, lat = ds.longitude.values, ds.latitude.values
    centres = lut.longitude.values
    Dn = fronts.at_lon(lut.front_D.sel(front='north').values, centres, ((lon + 180) % 360) - 180)
    Ds = fronts.at_lon(lut.front_D.sel(front='south').values, centres, ((lon + 180) % 360) - 180)
    fnames = lut.front_D.attrs.get('fronts', 'north, south').replace(', ', ' and ')
    rep.add('## 2. Maps', f'Monthly means of the daily fields; fronts: {fnames} of the domain (D of the '
            'monthly-mean ADT equal to the front D of the lookup table).')
    fig = plt.figure(figsize=(13, 6.5))
    for n, (pp, vmin, vmax) in enumerate([(100, -1, 18), (500, -0.5, 12)], start=1):
        ax = south_polar_axes(fig, 1, 2, n, box[3])
        f = mean['CT'][np.searchsorted(p, pp)]
        im = ax.pcolormesh(lon, lat, f, transform=pc, cmap='RdYlBu_r', vmin=vmin, vmax=vmax, rasterized=True)
        for Df, c in ((Dn, 'k'), (Ds, 'k')):
            ax.contour(lon, lat, mean['D'] - Df[None, :], [0], colors=c, linewidths=0.8, transform=pc)
        fig.colorbar(im, ax=ax, shrink=0.7, label=f'CT at {pp} dbar (°C)')
        ax.set_title(f'{month}: CT at {pp} dbar')
    rep.fig(fig, 'map_CT', f'GEM CT at 100 and 500 dbar, {month} mean, with the {fnames}.')

    with timed("  mixed-layer depth of the monthly mean"):
        ny, nx = len(lat), len(lon)
        ct = np.moveaxis(mean['CT'], 0, -1).reshape(-1, len(p))
        sa = np.moveaxis(mean['SA'], 0, -1).reshape(-1, len(p))
        mld = ev.mld(ct, sa, p).reshape(ny, nx)
    fig = plt.figure(figsize=(13, 6.5))
    ax = south_polar_axes(fig, 1, 2, 1, box[3])
    im = ax.pcolormesh(lon, lat, mld, transform=pc, cmap='viridis', vmin=0, vmax=200, rasterized=True)
    fig.colorbar(im, ax=ax, shrink=0.7, label='MLD (dbar)')
    ax.set_title(f'{month}: mixed-layer depth of the GEM')
    ax = south_polar_axes(fig, 1, 2, 2, box[3])
    e = np.sqrt(np.nanmean((G['CT'] - CT)[:, p <= 500] ** 2, axis=1))
    ax.scatter(meta.longitude[inside], meta.latitude[inside], c=e[inside], s=6, cmap='magma_r', vmin=0, vmax=1.5,
               transform=pc)
    sc = ax.collections[-1]
    fig.colorbar(sc, ax=ax, shrink=0.7, label='CT rms 0-500 dbar (°C)')
    ax.set_title(f'{month}: misfit at the held-out profiles')
    rep.fig(fig, 'map_mld_misfit', f'Mixed-layer depth of the {month}-mean GEM and the CT misfit at each profile.')

    with timed("  save the monthly mean and the misfit per profile (for notebooks)"):
        save_month(outdir, month, ds, lut, mean, mld, p, fnames)
        save_profiles(outdir, month, meta, inside, models, CT, SA, p)

    # ---------------------------------------------------------------------------------------------
    header("SHIP SECTIONS")
    ships = meta[inside & (meta.source.values != 'argo')].groupby('platform').size()
    ships = ships[ships >= 8]
    if len(ships):
        rep.add('## 3. Ship sections', 'CT along each ship section of the month: observed, GEM seasonal and '
                f"{list(WOA_PERIODS.values())[0]}, against latitude.")
    for pl in ships.index:
        s = np.where(inside & (meta.platform.values == pl))[0]
        s = s[np.argsort(meta.latitude.values[s])]
        panels = [('observed', CT), ('GEM seasonal', G['CT'])] + \
                 [(lab, models[lab][0]) for lab in list(WOA_PERIODS.values())[:1] if lab in models]
        kp = p <= 2000
        fig, axs = plt.subplots(1, len(panels), figsize=(4 * len(panels), 3.5), sharey=True)
        for ax, (lab, X) in zip(axs, panels):
            im = ax.pcolormesh(meta.latitude.values[s], p[kp], X[s][:, kp].T, cmap='RdYlBu_r', vmin=-1, vmax=14,
                               shading='nearest')
            ax.set(title=lab, xlabel='latitude')
        axs[0].invert_yaxis()
        axs[0].set_ylabel('pressure (dbar)')
        fig.colorbar(im, ax=axs, label='CT (°C)')
        lon_rng = f"{meta.longitude.values[s].min():.0f}-{meta.longitude.values[s].max():.0f}°E"
        rep.fig(fig, f'section_{pl}', f'Ship section {pl} ({lon_rng}, {len(s)} casts in the domain).')

    rep.save()
    log(f"report: {rep.path}")
    log(f"total time {(time.time() - t_start) / 60:.1f} min")


if __name__ == '__main__':
    main()
