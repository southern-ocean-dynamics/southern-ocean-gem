"""
Step 03: validation report of the GEM (docs/seasonal-gem.md, "Validation report").

Input:  interim/<version>/profiles.nc, gem_index.nc (step 02), processed/<version>/sogem_lut.nc (step 02)
Output: processed/<version>/validation/report.md + figures (*.png) + tables (*.csv)

  1. coverage: profiles per D bin and season, and reaching 500-2000 dbar
  2. index test: for each index surface level in gem.index_test (e.g. 20 and 500 dbar): ADT -> D fit, and the amplitude of
     the fitted seasonal cycle at 1000-1500 dbar without taper (spurious if the index is seasonally contaminated)
  3. cross-validation (whole floats/cruises left out; whole years left out): rms misfit by depth and month and
     against longitude, for the static, seasonal (joint), seasonal (residual) and seasonal-without-trend fits
  4. mixed-layer depth: GEM (held out) vs the profiles' own MLD and vs de Boyer Montégut (2023)
  5. seasonal steric height 0-p_ref: profiles vs GEM (observed D, and D from ADT) vs ADT
  6. blend check: T/S steps and N² spikes over the upper/deep blend
  7. seasonal CT anomaly in 0-30°E (compare with Swart et al. 2010, Fig. 5)
"""
import os
import time

import gsw
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from config import get_config, header, log, print_config, timed
from sogem import evaluate as ev
from sogem import gem, index

NCPUS = int(os.environ.get('PBS_NCPUS', 4))
MLD_CLIM = '/g/data/av17/access-nri/OM3/MLD-DeBoyerMontegut2023/mld_dr003_ref10m_v2023.nc'
MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']


class Report:
    def __init__(self, path):
        self.path, self.lines = path, []

    def add(self, *text):
        self.lines += list(text) + ['']

    def table(self, df, name, floatfmt='.3f'):
        df.to_csv(os.path.join(os.path.dirname(self.path), f'{name}.csv'))
        try:
            self.add(df.to_markdown(floatfmt=floatfmt))
        except ImportError:
            self.add('```', df.to_string(float_format=lambda x: f'{x:{floatfmt}}'), '```')

    def fig(self, fig, name, caption):
        fig.savefig(os.path.join(os.path.dirname(self.path), f'{name}.png'), dpi=130, bbox_inches='tight')
        plt.close(fig)
        self.add(f'![{caption}]({name}.png)', f'*{caption}*')

    def save(self):
        with open(self.path, 'w') as f:
            f.write('\n'.join(self.lines))


def main():
    t_start = time.time()
    cfg = get_config()
    g = cfg['gem']
    header(f"Southern Ocean GEM | step 03: validate | version {cfg['version']}")
    print_config(cfg, ['gem'])
    outdir = os.path.join(cfg['dirs']['processed'], 'validation')
    os.makedirs(outdir, exist_ok=True)
    rep = Report(os.path.join(outdir, 'report.md'))
    rep.add(f"# Southern Ocean GEM {cfg['version']}: validation", '',
            f"Index D({g['p_surf']}/{g['p_ref']}) dbar / g; fit years {g['fit_years']}; method {g['method']}; "
            f"longitude windows {g['lon_width']}° (deep {g['lon_width_deep']}°) every {g['lon_step']}°. "
            f"Generated {pd.Timestamp.now():%Y-%m-%d %H:%M} by scripts/03_validate-gem.py.")

    with timed("load"):
        idx = xr.open_dataset(os.path.join(cfg['dirs']['interim'], 'gem_index.nc'))
        prof = xr.open_dataset(os.path.join(cfg['dirs']['profiles'], 'profiles.nc'))
        prof = prof.isel(profile=idx.profile_index.values)
        assert np.array_equal(prof.cast.values, idx.cast.values), "profiles.nc and gem_index.nc do not match"
        lut = xr.open_dataset(os.path.join(cfg['dirs']['processed'], 'sogem_lut.nc')).load()
        p = prof.pressure.values
        pt = g['p_surf']
        D = idx[f'D{pt}'].values
        ok = np.isfinite(D) & (idx.in_domain.values if 'in_domain' in idx else True)
        # cross-validation levels: 2 dbar to 300 dbar (mixed layer), 10 dbar below, down to p_upper
        cvp = (p <= g['p_upper']) & ((p <= 300) | (p % 10 == 0))
        CT, SA = prof.CT.values[ok][:, cvp], prof.SA.values[ok][:, cvp]
        pc = p[cvp]
        a = {k: idx[k].values[ok] for k in ['doy', 'year', 'month', 'longitude', 'adt', 'flag_ice']}
        a['D'] = D[ok]
        platform = idx.platform.values[ok]
        log(f"{ok.sum()} profiles with D({pt}/{g['p_ref']})")

    # ---------------------------------------------------------------------------------------------
    header("1. COVERAGE")
    rep.add('## 1. Coverage', 'Profiles per D bin (rows, m) and season, and the number reaching 500-2000 dbar.')
    bins = np.round(np.linspace(*gem.d_range(a['D']), 13), 2)
    cov = ev.coverage_table(a['D'], a['month'], idx.p_bottom.values[ok], bins)
    rep.table(cov, 'coverage', floatfmt='.0f')
    src = pd.crosstab(idx.source.values[ok], pd.Series(a['month']).map(lambda m: MONTHS[m - 1]).values)
    rep.add('Profiles per source and month:')
    rep.table(src[[m for m in MONTHS if m in src.columns]], 'coverage_source', floatfmt='.0f')
    fig, ax = plt.subplots(figsize=(8, 3.5))
    ax.hist2d(a['longitude'], a['D'], bins=[72, 60], cmin=1, cmap='viridis')
    ax.set(xlabel='longitude', ylabel=f'D({pt}/{g["p_ref"]}) (m)', title='profiles per bin')
    rep.fig(fig, 'coverage_lon_D', 'Profiles per longitude and D bin.')
    if 'front_D' in lut:
        rep.add(f"Domain: {lut.front_D.attrs.get('fronts')} ({lut.front_D.attrs.get('method')}; "
                f"{lut.front_D.attrs.get('criteria')}); {int(ok.sum())} of {len(ok)} profiles reaching p_ref in the "
                'domain (with pad). Per window: front D, the equivalent ADT contour (annual-mean ADT -> D fit) and '
                'the fraction of profiles on the wrong side of the front.')
        fr = pd.DataFrame({f'{s} {q}': lut[v].sel(front=s).values * (100 if q == 'misclassified (%)' else 1)
                           for s in ('north', 'south')
                           for v, q in [('front_D', 'D (m)'), ('front_adt', 'ADT (m)'), ('front_misclassified', 'misclassified (%)')]},
                          index=pd.Index(lut.longitude.values, name='longitude'))
        rep.table(fr, 'fronts', floatfmt='.2f')
        fig, ax = plt.subplots(figsize=(8, 3.5))
        Dall, lall = idx[f'D{pt}'].values, idx.longitude.values
        ax.hist2d(lall[np.isfinite(Dall)], Dall[np.isfinite(Dall)], bins=[72, 60], cmin=1, cmap='Greys')
        for s, c in (('north', 'C3'), ('south', 'C0')):
            ax.plot(lut.longitude, lut.front_D.sel(front=s), 'o-', color=c, label=s)
        ax.set(xlabel='longitude', ylabel=f'D({pt}/{g["p_ref"]}) (m)', title='profiles (all) and domain fronts')
        ax.legend()
        rep.fig(fig, 'fronts', 'Profiles per longitude and D bin (all, before the domain selection) with the fronts.')

    # ---------------------------------------------------------------------------------------------
    header("2. INDEX TEST")
    rep.add('## 2. Index', 'For each index surface level: the ADT -> D fit (median over longitude windows) and the amplitude '
            'of the annual harmonic of CT at 1000-1500 dbar fitted without taper. A seasonally contaminated '
            'index (summer and winter profiles at the same front position get different D) shows up as '
            'spurious seasonal signal at depth.')
    rows = []
    for ptt in sorted(set(g['index_test']) | {pt}):
        Dt = idx[f'D{ptt}'].values[ok]
        okA = (a['flag_ice'] == 0) & np.isfinite(a['adt'])
        f = index.fit_index_from_adt(Dt[okA], a['adt'][okA], a['doy'][okA], a['longitude'][okA],
                                     step=g['lon_step'], width=g['lon_width'])
        k = (pc >= 1000) & (pc <= g['p_upper'])
        with timed(f"  seasonal fit without taper, index surface level {ptt}"):
            lt = gem.fit_seasonal_anomaly(Dt, a['doy'], a['year'], a['longitude'],
                                          np.concatenate([CT[:, k], SA[:, k]], 1), pc[k], method='joint',
                                          trend=g['trend'], **gem_kw(g, Dt))
        amp = np.hypot(lt.CT.sel(term='cos1'), lt.CT.sel(term='sin1'))
        amp = amp.where(lt.coverage_season >= g['min_cov_season'])
        rows.append({'index surface level (dbar)': ptt, 'ADT slope a': np.nanmedian(f['coef'][:, 0]),
                     'ADT fit r2': np.nanmedian(f['r2']), 'ADT fit rms (cm)': 100 * np.nanmedian(f['rms']),
                     'seasonal ADT term (cm, annual)': 100 * np.nanmedian(np.hypot(f['coef'][:, 2], f['coef'][:, 3]) / f['coef'][:, 0]),
                     'CT annual amplitude 1000-1500 dbar (mK, median)': 1000 * float(amp.median()),
                     '(90th percentile)': 1000 * float(amp.quantile(0.9))})
    rep.table(pd.DataFrame(rows).set_index('index surface level (dbar)'), 'index_test', floatfmt='.3f')

    # ---------------------------------------------------------------------------------------------
    header("3. CROSS-VALIDATION")
    rep.add('## 3. Cross-validation', f"{g['cv_folds']} folds; held-out profiles predicted from their own D, "
            'day of year and year. Rows: pressure (dbar); values: rms CT misfit (°C).')
    Y = np.concatenate([CT, SA], 1)
    L = len(pc)
    groups = {'floats/cruises': platform, 'years': np.floor(a['year']).astype(int)}
    models = {'static': dict(fit=gem.fit_static_gem, kw=dict(trend=g['trend'])),
              'seasonal': dict(fit=gem.fit_seasonal_anomaly, kw=dict(method='joint', trend=g['trend'],
                                                                     harmonic_taper=tuple(g['harmonic_taper']))),
              'seasonal residual': dict(fit=gem.fit_seasonal_anomaly, kw=dict(method='residual', trend=g['trend'],
                                                                              harmonic_taper=tuple(g['harmonic_taper']))),
              'seasonal no trend': dict(fit=gem.fit_seasonal_anomaly, kw=dict(method='joint', trend=False,
                                                                              harmonic_taper=tuple(g['harmonic_taper'])))}
    preds = {}
    summary = []
    for gname, grp in groups.items():
        for mname, m in models.items():
            if gname == 'years' and mname not in ('static', 'seasonal'):
                continue
            with timed(f"  CV {mname}, leaving out {gname}"):
                pr = ev.cross_validate(m['fit'], a['D'], a['doy'], a['year'], a['longitude'], Y, pc, grp,
                                       nfold=g['cv_folds'], month=a['month'], **gem_kw(g, a['D']), **m['kw'])
            preds[(gname, mname)] = pr
            e = pr[:, :L] - CT
            es = pr[:, L:] - SA
            summary.append({'left out': gname, 'model': mname,
                            'CT rms 0-100': rms(e, pc, 0, 100), 'CT rms 100-500': rms(e, pc, 100, 500),
                            'CT rms 500-1500': rms(e, pc, 500, 1501), 'SA rms 0-100': rms(es, pc, 0, 100),
                            'SA rms 100-500': rms(es, pc, 100, 500), 'predicted (%)': 100 * np.isfinite(pr[:, :L][np.isfinite(CT)]).mean()})
    rep.add('Summary (CT °C, SA g/kg):')
    rep.table(pd.DataFrame(summary).set_index(['left out', 'model']), 'cv_summary')
    for mname in ('static', 'seasonal'):
        t = ev.rms_table(preds[('floats/cruises', mname)][:, :L] - CT, pc, a['month'])
        t.columns = [MONTHS[c - 1] for c in t.columns]
        rep.add(f'CT rms by depth and month, {mname} GEM (floats/cruises left out):')
        rep.table(t, f'cv_month_{mname.replace(" ", "_")}')
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
    for ax, mname in zip(axs, ('static', 'seasonal')):
        t = ev.rms_table(preds[('floats/cruises', mname)][:, :L] - CT, pc, a['month'])
        im = ax.pcolormesh(np.arange(13) + 0.5, np.arange(len(t) + 1), t.values, vmin=0, vmax=1, cmap='magma_r')
        ax.set(title=f'{mname}: CT rms (°C)', xlabel='month', yticks=np.arange(len(t)) + 0.5, yticklabels=t.index)
        ax.invert_yaxis()
    fig.colorbar(im, ax=axs)
    rep.fig(fig, 'cv_month', 'Cross-validated CT rms misfit by pressure bin and month (floats/cruises left out).')
    fig, ax = plt.subplots(figsize=(9, 3.5))
    lb = np.arange(-180, 181, 10)
    for mname in ('static', 'seasonal'):
        e = preds[('floats/cruises', mname)][:, :L] - CT
        k = pc <= 500
        r = pd.Series(np.nanmean(e[:, k] ** 2, 1)).groupby(pd.cut(a['longitude'], lb)).mean() ** 0.5
        ax.plot(lb[:-1] + 5, r.values, 'o-', label=mname)
    ax.set(xlabel='longitude', ylabel='CT rms 0-500 dbar (°C)', title='cross-validated misfit against longitude')
    ax.legend()
    rep.fig(fig, 'cv_longitude', 'Cross-validated CT rms (0-500 dbar) against longitude.')

    if g.get('width_test'):
        rep.add('### Longitude window width', 'Seasonal GEM cross-validated (floats/cruises left out) with different '
                'longitude window widths (full width of the cos² window; 360 = one circumpolar GEM).')
        rows, byl = [], {}
        for wdt in g['width_test']:
            with timed(f"  CV seasonal, window width {wdt}"):
                pr = ev.cross_validate(gem.fit_seasonal_anomaly, a['D'], a['doy'], a['year'], a['longitude'], Y, pc,
                                       platform, nfold=g['cv_folds'], month=a['month'],
                                       **dict(gem_kw(g, a['D']), lon_width=wdt), **models['seasonal']['kw'])
            e, es = pr[:, :L] - CT, pr[:, L:] - SA
            rows.append({'width (°)': wdt, 'CT rms 0-100': rms(e, pc, 0, 100), 'CT rms 100-500': rms(e, pc, 100, 500),
                         'CT rms 500-1500': rms(e, pc, 500, 1501), 'SA rms 0-100': rms(es, pc, 0, 100),
                         'SA rms 100-500': rms(es, pc, 100, 500), 'SA rms 500-1500': rms(es, pc, 500, 1501)})
            byl[wdt] = pd.Series(np.nanmean(e[:, pc <= 1500] ** 2, 1)).groupby(pd.cut(a['longitude'], lb)).mean() ** 0.5
        rep.table(pd.DataFrame(rows).set_index('width (°)'), 'cv_width')
        fig, ax = plt.subplots(figsize=(9, 3.5))
        for wdt, r in byl.items():
            ax.plot(lb[:-1] + 5, r.values, 'o-', label=f'{wdt}°')
        ax.set(xlabel='longitude', ylabel='CT rms 0-1500 dbar (°C)', title='cross-validated misfit per window width')
        ax.legend()
        rep.fig(fig, 'cv_width', 'Cross-validated CT rms (0-1500 dbar) against longitude per window width.')

    # ---------------------------------------------------------------------------------------------
    header("4. MIXED-LAYER DEPTH")
    rep.add('## 4. Mixed-layer depth', 'Density threshold 0.03 kg/m³ from 10 dbar (de Boyer Montégut et al. 2004). '
            'GEM profiles are the cross-validated (held-out) predictions. Monthly medians over all profiles (dbar).')
    obs = ev.mld(CT, SA, pc)
    rows = {'profiles': obs}
    for mname in ('static', 'seasonal'):
        pr = preds[('floats/cruises', mname)]
        rows[f'GEM {mname}'] = ev.mld(pr[:, :L], pr[:, L:], pc)
    clim = mld_climatology(a['longitude'], idx.latitude.values[ok], a['month'])
    if clim is not None:
        rows['de Boyer Montégut 2023'] = clim
    common = np.all([np.isfinite(v) for v in rows.values()], axis=0)        # same profiles for every column
    rep.add(f"{common.sum()} profiles with an MLD from every source.")
    mt = pd.DataFrame(rows)[common].groupby(a['month'][common]).median().T
    mt.columns = [MONTHS[c - 1] for c in mt.columns]
    rep.table(mt, 'mld_month', floatfmt='.0f')
    err = {k: np.sqrt(np.nanmean((v[common] - obs[common]) ** 2)) for k, v in rows.items() if k != 'profiles'}
    rep.add('rms difference to the profiles\' own MLD (dbar): ' + ', '.join(f'{k} {v:.0f}' for k, v in err.items()))
    fig, ax = plt.subplots(figsize=(7, 3.5))
    for k in mt.index:
        ax.plot(range(1, 13), mt.loc[k].values, 'o-', label=k)
    ax.set(xlabel='month', ylabel='median MLD (dbar)', xticks=range(1, 13), xticklabels=[m[0] for m in MONTHS])
    ax.invert_yaxis()
    ax.legend(fontsize=8)
    rep.fig(fig, 'mld', 'Median mixed-layer depth per month: profiles, held-out GEM predictions and climatology.')

    # ---------------------------------------------------------------------------------------------
    header("5. SEASONAL STERIC HEIGHT")
    rep.add('## 5. Seasonal steric height', f"Annual harmonic of the steric height 0-{g['p_ref']} dbar at the profiles "
            f"(D({pt}/{g['p_ref']}) plus the top {pt} dbar), per longitude window, with a fixed effect per 1° x 2° cell "
            'and a linear trend so that front movement and sampling do not alias into the seasonal cycle. '
            '*Observed*: the profiles. *GEM, observed D*: the profile D plus the top layer of the GEM at that D and '
            'day (tests the GEM). *GEM from ADT*: D from ADT with the seasonal ADT -> D terms, plus the top layer of '
            'the GEM (the product as VelaGEM uses it). *ADT*: also contains the manometric (bottom pressure) and '
            f"below-{g['p_ref']} dbar seasonal cycles. Profiles with ADT outside the ice flag.")
    k = np.isfinite(a['adt']) & (a['flag_ice'] == 0)
    top = pc <= pt
    lt = lut.sel(pressure=lut.pressure[lut.pressure <= pt])
    fit_adt = {'centres': lut.longitude.values, 'coef': lut.adt_coef.values, 'nharm': 2}
    D_adt = index.index_from_adt(fit_adt, a['adt'][k], a['doy'][k], a['longitude'][k])
    series = {'observed': a['D'][k] + ev.steric_top(CT[k][:, top], SA[k][:, top], pc[top], pt)}
    for name, Dk in [('GEM, observed D', a['D'][k]), ('GEM from ADT', D_adt)]:
        CTg, SAg = gem.evaluate(lt, Dk, a['doy'][k], a['longitude'][k], a['year'][k])
        series[name] = Dk + ev.steric_top(CTg, SAg, lt.pressure.values, pt)
    series['ADT'] = a['adt'][k]
    common = np.all([np.isfinite(v) for v in series.values()], axis=0)
    rep.add(f"{common.sum()} profiles with every series.")
    cols = {}
    for name, y in series.items():
        centres, co = ev.seasonal_by_window(y[common], a['doy'][k][common], a['year'][k][common],
                                            a['longitude'][k][common], idx.latitude.values[ok][k][common],
                                            g['lon_step'], g['lon_width'], year_ref=g['year_ref'])
        amp, ph = ev.amplitude_phase(co[:, 0], co[:, 1])
        cols[f'{name} amp (cm)'], cols[f'{name} max (doy)'] = 100 * amp, ph
    st = pd.DataFrame(cols, index=pd.Index(centres, name='longitude'))
    rep.table(st, 'steric_seasonal', floatfmt='.1f')
    d = {n: (series[n] - series['observed'])[common] for n in ('GEM, observed D', 'GEM from ADT', 'ADT')}
    rep.add('rms difference to the observed steric height (cm), all profiles: ' +
            ', '.join(f'{n} {100 * np.sqrt(np.mean((v - np.mean(v)) ** 2)):.1f}' for n, v in d.items()) +
            ' (ADT minus its mean offset).')
    fig, axs = plt.subplots(2, 1, figsize=(9, 5), sharex=True)
    for name in series:
        axs[0].plot(centres, st[f'{name} amp (cm)'], 'o-', label=name)
        axs[1].plot(centres, st[f'{name} max (doy)'], 'o', label=name)
    axs[0].set(ylabel='annual amplitude (cm)')
    axs[1].set(ylabel='day of maximum', xlabel='longitude', ylim=(0, 366))
    axs[0].legend(fontsize=8)
    rep.fig(fig, 'steric_seasonal', f"Annual cycle of steric height 0-{g['p_ref']} dbar and of ADT against longitude.")

    # ---------------------------------------------------------------------------------------------
    header("6. BLEND CHECK")
    rep.add('## 6. Upper/deep blend', f"Blend {g['blend']} dbar. N² of the mean term (10 dbar) per (longitude, D); "
            'spike = largest |N² − running median (100 dbar)| / median N² in the blend range, compared with the '
            'same measure 500 dbar above and below.')
    rep.table(blend_check(lut, g['blend']), 'blend_check')

    # ---------------------------------------------------------------------------------------------
    header("7. SWART ET AL. (2010) SECTOR")
    rep.add('## 7. Seasonal CT anomaly, 0-30°E', 'Seasonal part of the GEM (harmonic terms) at 15°E for D at the '
            '20th, 50th and 80th percentile of the profiles in 0-30°E; compare with Swart et al. (2010), Fig. 5.')
    sect = (a['longitude'] >= 0) & (a['longitude'] <= 30)
    if sect.sum() > 100:
        fig, axs = plt.subplots(1, 3, figsize=(12, 3.5), sharey=True)
        doys = (np.arange(12) + 0.5) * 365.25 / 12
        for ax, q in zip(axs, (0.2, 0.5, 0.8)):
            Dq = np.quantile(a['D'][sect], q)
            CTs = gem.evaluate(lut, np.full(12, Dq), doys, np.full(12, 15.0), terms=gem.HARMONIC)[0]
            k = lut.pressure.values <= 500
            im = ax.pcolormesh(np.arange(1, 13), lut.pressure.values[k], CTs[:, k].T, cmap='RdBu_r', vmin=-2, vmax=2,
                               shading='nearest')
            ax.set(title=f'D = {Dq:.2f} m ({int(q * 100)}th pct)', xlabel='month', xticks=range(1, 13),
                   xticklabels=[m[0] for m in MONTHS])
        axs[0].invert_yaxis()
        axs[0].set_ylabel('pressure (dbar)')
        fig.colorbar(im, ax=axs, label='seasonal CT anomaly (°C)')
        rep.fig(fig, 'seasonal_0-30E', 'Seasonal CT anomaly of the GEM in the GoodHope sector (15°E).')
    rep.save()
    log(f"report: {rep.path}")
    log(f"total time {(time.time() - t_start) / 60:.1f} min")


def gem_kw(g, D):
    return dict(lon_step=g['lon_step'], lon_width=g['lon_width'], nseg=g['nseg'], nD=g['nD'], lam=g['lam'],
                year_ref=g['year_ref'], min_cov=g['min_cov'], min_cov_season=g['min_cov_season'],
                outlier_sigma=g['outlier_sigma'], n_jobs=NCPUS, D_lim=gem.d_range(D))


def rms(e, p, a, b):
    k = (p >= a) & (p < b)
    return float(np.sqrt(np.nanmean(e[:, k] ** 2)))


def mld_climatology(lon, lat, month):
    """de Boyer Montégut (2023) monthly MLD climatology at the profiles (nearest grid point); None if absent."""
    if not os.path.exists(MLD_CLIM):
        return None
    ds = xr.open_dataset(MLD_CLIM)
    var = 'mld_dr003' if 'mld_dr003' in ds else [v for v in ds.data_vars if v.startswith('mld')][0]
    da = ds[var]
    dims = da.dims
    tdim = [d for d in dims if 'time' in d.lower() or 'month' in d.lower()][0]
    ydim = [d for d in dims if 'lat' in d.lower()][0]
    xdim = [d for d in dims if 'lon' in d.lower()][0]
    lons = da[xdim].values
    x = xr.DataArray(np.where(lon < lons.min(), lon + 360, lon), dims='p')
    v = da.isel({tdim: xr.DataArray(np.asarray(month) - 1, dims='p')}).sel(
        {ydim: xr.DataArray(lat, dims='p'), xdim: x}, method='nearest').values
    fill = da.attrs.get('_FillValue', da.encoding.get('_FillValue'))
    v = np.where((v > 1e4) | (v == fill) if fill is not None else v > 1e4, np.nan, v)
    return v


def blend_check(lut, blend):
    p = lut.pressure.values
    k = (p % 10 == 0)
    pp = p[k]
    CT = lut.CT.sel(term='mean').values[..., k].reshape(-1, k.sum())
    SA = lut.SA.sel(term='mean').values[..., k].reshape(-1, k.sum())
    rows = []
    zones = {'blend': blend, 'above': (blend[0] - 500, blend[0]), 'below': (blend[1], blend[1] + 500)}
    sel = (pp >= blend[0] - 600) & (pp <= blend[1] + 600)
    good = np.isfinite(CT[:, sel]).all(1) & np.isfinite(SA[:, sel]).all(1)
    CTs, SAs, ps = CT[good][:, sel], SA[good][:, sel], pp[sel]
    if len(CTs) == 0:
        return pd.DataFrame({'note': ['no (longitude, D) with data across the blend']})
    N2, pm = gsw.Nsquared(SAs.astype('float64'), CTs.astype('float64'), np.broadcast_to(ps, SAs.shape), axis=1)
    pm = pm[0]
    med = pd.DataFrame(N2.T).rolling(11, center=True, min_periods=3).median().T.values
    spike = np.abs(N2 - med) / np.nanmedian(np.abs(N2), axis=1, keepdims=True)
    for name, (lo, hi) in zones.items():
        z = (pm >= lo) & (pm <= hi)
        mx = np.nanmax(spike[:, z], axis=1)
        dct = np.nanmax(np.abs(np.diff(CTs[:, (ps >= lo) & (ps <= hi)], axis=1)), axis=1)
        rows.append({'zone': f'{name} {lo}-{hi} dbar', 'N2 spike median': np.nanmedian(mx),
                     'N2 spike 99th pct': np.nanpercentile(mx, 99), 'max |dCT| per 10 dbar 99th pct (°C)': np.nanpercentile(dct, 99)})
    return pd.DataFrame(rows).set_index('zone')


if __name__ == '__main__':
    main()
