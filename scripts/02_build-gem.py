"""
Step 02: build the GEM lookup table (seasonal upper GEM + static deep GEM, one index). Design:
docs/seasonal-gem.md.

Input:  <datadir>/interim/<version>/profiles.nc (step 01), daily ADT (av17 copy + raw/ssh downloads)
Output: <datadir>/interim/<version>/gem_index.nc   per profile: D for every index in gem.index_test, ADT and
                                                    flag_ice at the profile, doy, year
        <datadir>/processed/<version>/sogem_lut.nc  CT, SA(term, longitude, D, pressure) with
                                                    term = mean, cos1, sin1, cos2, sin2, trend; coverage;
                                                    ADT -> D coefficients per longitude window; metadata
Read the product with sogem.gem.evaluate(lut, D, doy, lon, year) and D from sogem.index.index_from_adt.
"""
import os
import subprocess
import time

import numpy as np
import pandas as pd
import xarray as xr

from config import REPO, get_config, header, log, print_config, timed
from sogem import evaluate, fronts, gem, index, ssh

NCPUS = int(os.environ.get('PBS_NCPUS', 4))


def load_profiles(cfg):
    g = cfg['gem']
    path = os.path.join(cfg['dirs']['profiles'], 'profiles.nc')
    ds = xr.open_dataset(path)
    t = pd.DatetimeIndex(ds.time.values)
    y0, y1 = g['fit_years']
    keep = (t.year >= (y0 or 0)) & (t.year <= (y1 or 9999)) & (ds.p_bottom.values >= g['p_ref'])
    if g.get('exclude_lines'):        # held-out test: no occupation of these hydrographic lines in the fit
        lines = evaluate.cruises_on_lines(os.path.join(cfg['dirs']['raw'], 'cchdo', 'cruises.csv'), g['exclude_lines'])
        expo = sorted({e for v in lines.values() for e in v})
        out = np.isin(ds.platform.values, expo)
        log(f"excluded {int((keep & out).sum())} profiles of {len(expo)} cruises on lines {', '.join(lines)}")
        keep &= ~out
    ds = ds.isel(profile=np.where(keep)[0]).assign_coords(profile_index=('profile', np.where(keep)[0]))
    log(f"{path}: {int(keep.sum())} of {len(keep)} profiles in {y0}-{y1 or 'now'} reaching p_ref = {g['p_ref']} dbar")
    return ds


def git_version():
    try:
        return subprocess.run(['git', '-C', REPO, 'describe', '--always', '--dirty'], capture_output=True,
                              text=True).stdout.strip() or 'unknown'
    except OSError:
        return 'unknown'


def build_index(cfg, ds):
    """D for every index variant, ADT and flag_ice at the profiles -> gem_index.nc."""
    g = cfg['gem']
    p = ds.pressure.values
    with timed("load CT, SA"):
        CT, SA = ds.CT.values, ds.SA.values
    out = xr.Dataset(coords={c: ds[c] for c in ['time', 'longitude', 'latitude', 'source', 'platform', 'cast', 'p_bottom',
                                                 'profile_index']})
    for pt in sorted(set(g['index_test']) | {g['index_p_top']}):
        with timed(f"index D({pt}/{g['p_ref']})"):
            out[f'D{pt}'] = ('profile', index.dynamic_height(SA, CT, p, pt, g['p_ref']))
            out[f'D{pt}'].attrs = dict(units='m', long_name=f"dynamic height anomaly {pt}/{g['p_ref']} dbar / g",
                                      g=index.G0)
    dom = g.get('domain')
    if dom:
        for side in ('north', 'south'):
            hyd = dom['hydrography'][side]
            spec = {k: v for k, v in hyd.items() if k in ('ct_at', 'ct_max_below')}
            out[f'crit_{side}'] = ('profile', fronts.criterion_values(CT, p, spec).astype('float32'),
                                   dict(long_name=f"{hyd['name']} criterion {spec}", units='degC'))
    with timed("ADT at the profiles"):
        days = ssh.ssh_days(cfg)
        log(f"  {len(days)} daily ADT fields, {min(days)} to {max(days)}")
        adt, ice = ssh.collocate(days, ds.time.values, ds.longitude.values, ds.latitude.values,
                                 cfg['lat_max'], n_jobs=NCPUS)
    out['adt'] = ('profile', adt.astype('float32'), dict(units='m', long_name='DUACS L4 ADT at the profile'))
    out['flag_ice'] = ('profile', ice.astype('float32'), dict(long_name='DUACS flag_ice at the profile (interpolated)'))
    t = pd.DatetimeIndex(ds.time.values)
    out['doy'] = ('profile', (t.dayofyear - 1 + (t.hour * 3600 + t.minute * 60 + t.second) / 86400).values.astype('float64'))
    out['year'] = ('profile', (t.year + (t.dayofyear - 0.5) / 365.25).values.astype('float64'))
    out['month'] = ('profile', t.month.values.astype('int8'))
    log(f"  ADT at {int(np.isfinite(adt).sum())} profiles, {int((ice > 0).sum())} under the ice flag")
    return out, CT, SA


def fit_adt(g, idx, pt, sel=None):
    ok = (idx.flag_ice.values == 0) & (True if sel is None else sel)
    return index.fit_index_from_adt(idx[f'D{pt}'].values[ok], idx.adt.values[ok], idx.doy.values[ok],
                                    idx.longitude.values[ok], step=g['lon_step'], width=g['lon_width'])


def gem_kwargs(g, **kw):
    return dict(lon_step=g['lon_step'], lon_width=g['lon_width'], nseg=g['nseg'], nD=g['nD'], lam=g['lam'],
                year_ref=g['year_ref'], min_cov=g['min_cov'], min_cov_season=g['min_cov_season'],
                outlier_sigma=g['outlier_sigma'], n_jobs=NCPUS, **kw)


def fit_lut(g, idx, CT, SA, p, pt, method=None, D_lim=None, deep=True, sel=None):
    """Upper seasonal GEM (p <= p_upper), deep static GEM (p >= blend[0]) and their blend; profiles in sel."""
    D = idx[f'D{pt}'].values
    ok = np.isfinite(D) & (True if sel is None else sel)
    D_lim = D_lim or gem.d_range(D[ok])
    a = dict(D=D[ok], doy=idx.doy.values[ok], year=idx.year.values[ok], lon=idx.longitude.values[ok],
             month=idx.month.values[ok])
    up = p <= g['p_upper']
    with timed(f"upper GEM ({method or g['method']}, {up.sum()} levels, {ok.sum()} profiles)"):
        upper = gem.fit_seasonal_anomaly(a['D'], a['doy'], a['year'], a['lon'],
                                         np.concatenate([CT[ok][:, up], SA[ok][:, up]], axis=1), p[up],
                                         method=method or g['method'], trend=g['trend'],
                                         **gem_kwargs(g, D_lim=D_lim, month=a['month'],
                                                      harmonic_taper=tuple(g['harmonic_taper'])))
    if not deep:
        return upper
    dp = p >= g['blend'][0]
    with timed(f"deep static GEM ({dp.sum()} levels)"):
        deep_lut = gem.fit_static_gem(a['D'], a['doy'], a['year'], a['lon'],
                                      np.concatenate([CT[ok][:, dp], SA[ok][:, dp]], axis=1), p[dp], trend=g['trend'],
                                      anchor=g.get('deep_anchor'),
                                      **gem_kwargs(dict(g, lon_width=g['lon_width_deep']), D_lim=D_lim, month=a['month']))
    if g.get('deep_fill'):
        with timed("circumpolar deep GEM (to continue windows below their deepest valid level)"):
            circ = gem.fit_static_gem(a['D'], a['doy'], a['year'], a['lon'],
                                      np.concatenate([CT[ok][:, dp], SA[ok][:, dp]], axis=1), p[dp], trend=g['trend'],
                                      anchor=g.get('deep_anchor'),
                                      **gem_kwargs(dict(g, lon_width=360), D_lim=D_lim, month=a['month']))
            deep_lut = gem.fill_deep(deep_lut, circ)
    with timed("blend"):
        out = gem.blend_deep(upper, deep_lut, *g['blend'])
    if 'deep_filled' in deep_lut:
        out['deep_filled'] = deep_lut.deep_filled.reindex(pressure=out.pressure, fill_value=0)
    return gem.fill_top(out, g['fill_top']) if g.get('fill_top') else out


def fill_circular(v):
    """Fill NaN window values by linear interpolation around the circle of window centres."""
    v = np.asarray(v, 'float64').copy()
    ok = np.isfinite(v)
    if ok.all() or not ok.any():
        return v
    i = np.arange(len(v))
    return np.interp(i, i[ok], v[ok], period=len(v))


def domain(g, idx, adt_fit):
    """Front D per window (north, south), the in-domain profile flag (stored in idx) and the variables for
    the lookup table. Without gem.domain: all profiles, no fronts."""
    dom = g.get('domain')
    if not dom:
        idx['in_domain'] = ('profile', np.ones(idx.sizes['profile'], bool))
        return None, {}
    pt = g['index_p_top']
    D, lon = idx[f'D{pt}'].values, idx.longitude.values
    centres = index.lon_centres(g['lon_step'])
    fr = dom[dom['method']]                                         # the fronts of the chosen method
    Df, err = {}, {}
    for side in ('north', 'south'):
        if dom['method'] == 'adt':
            Df[side], err[side] = fronts.front_D_adt(fr[side]['value'], adt_fit), np.full(len(centres), np.nan)
        else:
            _, Df[side], err[side] = fronts.front_D_hydrography(D, idx[f'crit_{side}'].values, fr[side]['threshold'],
                                                               lon, g['lon_step'], g['lon_width'])
        log(f"{fr[side]['name']} ({side}, {dom['method']}): D {np.nanmin(Df[side]):.2f}-{np.nanmax(Df[side]):.2f} m, "
            f"{int(np.isnan(Df[side]).sum())} windows filled, misclassified {np.nanmedian(err[side]) * 100:.1f}% (median)")
        Df[side] = fill_circular(Df[side])
    sel = fronts.in_domain(D, lon, centres, Df['south'], Df['north'], dom['pad'])
    idx['in_domain'] = ('profile', sel, dict(long_name=f"D between the fronts ± {dom['pad']} m"))
    log(f"{int(sel.sum())} of {len(sel)} profiles in the domain {fr['south']['name']} - {fr['north']['name']} "
        f"(± {dom['pad']} m)")
    names = [fr['north']['name'], fr['south']['name']]
    adt_eq = np.stack([fronts.adt_of_D(Df[s], adt_fit) for s in ('north', 'south')])
    coords = {'front': ['north', 'south'], 'longitude': centres}
    out = {'front_D': xr.DataArray(np.stack([Df['north'], Df['south']]), coords=coords, dims=('front', 'longitude'),
                                   attrs=dict(units='m', long_name='GEM index D of the domain boundaries',
                                              fronts=', '.join(names), method=dom['method'],
                                              criteria=str({s: fr[s] for s in ('north', 'south')}))),
           'front_adt': xr.DataArray(adt_eq, coords=coords, dims=('front', 'longitude'),
                                     attrs=dict(units='m', long_name='ADT contour equivalent to front_D (annual mean ADT -> D)')),
           'front_misclassified': xr.DataArray(np.stack([err['north'], err['south']]), coords=coords,
                                               dims=('front', 'longitude'),
                                               attrs=dict(long_name='fraction of profiles on the wrong side of front_D'))}
    return sel, out


def main():
    t_start = time.time()
    cfg = get_config()
    g = cfg['gem']
    header(f"Southern Ocean GEM | step 02: build GEM | version {cfg['version']}")
    print_config(cfg, ['gem'])
    os.makedirs(cfg['dirs']['processed'], exist_ok=True)

    header("INDEX")
    ds = load_profiles(cfg)
    idx, CT, SA = build_index(cfg, ds)
    p = ds.pressure.values
    pt = g['index_p_top']
    adt_all = fit_adt(g, idx, pt)
    sel, dom_vars = domain(g, idx, adt_all)
    idx.to_netcdf(os.path.join(cfg['dirs']['interim'], 'gem_index.nc'))
    for ptt in sorted(set(g['index_test']) | {pt}):
        f = fit_adt(g, idx, ptt, sel)
        log(f"D({ptt}/{g['p_ref']}) = a ADT + b + harmonics (in the domain): median a {np.nanmedian(f['coef'][:, 0]):.3f}, "
            f"r2 {np.nanmedian(f['r2']):.3f}, rms {np.nanmedian(f['rms']) * 100:.1f} cm (median over windows)")
        if ptt == pt:
            adt_fit = f

    header("GEM")
    lut = fit_lut(g, idx, CT, SA, p, pt, sel=sel)
    lut = lut.assign(dom_vars)
    if 'front_D' in lut:      # ADT equivalent with the in-domain ADT -> D fit that the table stores
        lut['front_adt'][:] = np.stack([fronts.adt_of_D(lut.front_D.sel(front=s).values, adt_fit) for s in ('north', 'south')])
    lut['adt_coef'] = (('longitude', 'adt_term'), adt_fit['coef'].astype('float64'))
    lut['adt_r2'] = ('longitude', adt_fit['r2'])
    lut['adt_rms'] = ('longitude', adt_fit['rms'])
    lut = lut.assign_coords(adt_term=adt_fit['terms'])
    lut['adt_coef'].attrs = dict(long_name='D = a ADT + b + c1 cos(2 pi doy/365.25) + s1 sin(...) + c2 cos(4 pi ...) + s2 sin(...)',
                                 note='per longitude window (same centres and width as the GEM); sogem.index.index_from_adt')
    for v, (std, units) in {'CT': ('sea_water_conservative_temperature', 'degC'),
                            'SA': ('sea_water_absolute_salinity', 'g kg-1')}.items():
        lut[v].attrs = dict(standard_name=std, units=units,
                            long_name=f'{v} coefficient per term: {v} = sum_term {v}[term] * f_term(doy, year)')
    src = pd.Series(ds.source.values).value_counts()
    lut.attrs.update(
        title='Southern Ocean GEM lookup table (seasonal upper ocean, static deep ocean)',
        version=cfg['version'], code_version=git_version(),
        created=f"{pd.Timestamp.now(tz='UTC'):%Y-%m-%dT%H:%M:%SZ}",
        index=f"D = dynamic height anomaly {g['index_p_top']}/{g['p_ref']} dbar / {index.G0} (m)",
        profiles=', '.join(f'{k}: {v}' for k, v in src.items()), fit_years=str(g['fit_years']), exclude_lines=' '.join(g.get('exclude_lines') or []),
        argo=ds.attrs.get('argo_doi', ''), argo_gdac=ds.attrs.get('argo_gdac', ''),
        ssh='CMEMS SEALEVEL_GLO_PHY_L4_MY_008_047 / NRT_008_046 (DUACS L4, release 202411)',
        references='docs/seasonal-gem.md; https://github.com/southern-ocean-dynamics/southern-ocean-gem')
    out = os.path.join(cfg['dirs']['processed'], 'sogem_lut.nc')
    enc = {v: {'zlib': True, 'complevel': 1} for v in ['CT', 'SA', 'coverage', 'coverage_season', 'deep_filled'] if v in lut}
    lut.to_netcdf(out + '.part', encoding=enc)
    os.replace(out + '.part', out)
    log(f"saved {out} ({os.path.getsize(out) / 1e6:.0f} MB)")
    log(f"total time {(time.time() - t_start) / 60:.1f} min")


if __name__ == '__main__':
    main()
