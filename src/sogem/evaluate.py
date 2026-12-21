"""
Validation of the GEM: cross-validation, mixed-layer depth, seasonal steric height, coverage.

::

    pred = cross_validate(fit, D, doy, year, lon, Y, pressure, groups, nfold=5, **fit_kwargs)
    table = rms_table(pred - Y, pressure, month, bins)
    h = mld(CT, SA, pressure)
    eta = steric_top(CT, SA, pressure, 20)              # steric height of the top 20 dbar per profile
    centres, coef = seasonal_by_window(y, doy, year, lon, lat)   # seasonal cycle with geographic fixed effects
    CT, SA = woa_at(lat, lon, month, 'B5C2', pressure)    # WOA23 monthly climatology at profiles
    expocodes = cruises_on_lines(cruises_csv, ['SR03', 'I08S'])   # CCHDO cruises occupying hydrographic lines
"""
import gsw
import numpy as np
from oceanpy.obs.hydrography import mld_threshold as mld, steric_height as steric_top   # noqa: F401 (oceanpy)
import pandas as pd
import xarray as xr

from .gem import evaluate
from .index import harmonics, lon_centres, lon_weights


WOA23 = '/g/data/av17/access-nri/OM3/woa23/woa23_{period}_{v}{month:02d}_04.nc'   # NCI av17 copy, 0.25°


def woa_at(lat, lon, month, period, pressure, path=WOA23):
    """WOA23 monthly CT, SA (profile, pressure) at the points (nearest 0.25° cell), interpolated to pressure
    (dbar); NaN below the deepest monthly level (1500 m). period: 'B5C2' (2005-2014), 'decav' (all years)."""
    lat, lon = np.asarray(lat, 'float64'), np.asarray(lon, 'float64')
    t = xr.open_dataset(path.format(period=period, v='t', month=month), decode_times=False)
    s = xr.open_dataset(path.format(period=period, v='s', month=month), decode_times=False)
    sel = dict(lat=xr.DataArray(lat, dims='p'), lon=xr.DataArray(((lon + 180) % 360) - 180, dims='p'))
    T = t.t_an.isel(time=0).sel(**sel, method='nearest').values.T          # (p, depth)
    S = s.s_an.isel(time=0).sel(**sel, method='nearest').values.T
    P = gsw.p_from_z(-t.depth.values[None, :], lat[:, None])
    SA = gsw.SA_from_SP(S, P, lon[:, None], lat[:, None])
    CT = gsw.CT_from_t(SA, T, P)
    out = []
    for X in (CT, SA):
        Y = np.full((len(lat), len(pressure)), np.nan)
        for n in range(len(lat)):
            ok = np.isfinite(X[n])
            if ok.sum() > 1:
                Y[n] = np.interp(pressure, P[n, ok], X[n, ok], left=np.nan, right=np.nan)
        out.append(Y)
    return out


def cruises_on_lines(cruises_csv, lines):
    """Expocodes of the CCHDO cruises (cruises.csv of step 00: columns expocode, lines) that occupy any of
    the hydrographic lines (e.g. 'SR03', 'I08S'; case-insensitive). Returns a dict line -> list of expocodes."""
    c = pd.read_csv(cruises_csv)
    want = {l.upper() for l in lines}
    out = {l.upper(): [] for l in lines}
    for expo, ls in zip(c.expocode, c.lines.fillna('')):
        for l in str(ls).replace(';', ',').split(','):
            if l.strip().upper() in want:
                out[l.strip().upper()].append(expo)
    return out


def fold_ids(groups, nfold=5, seed=0):
    """Fold number per profile, whole groups (floats, cruises or years) in one fold."""
    u = pd.unique(np.asarray(groups))
    rng = np.random.default_rng(seed)
    f = dict(zip(u, rng.permutation(len(u)) % nfold))
    return np.array([f[g] for g in groups])


def cross_validate(fit, D, doy, year, lon, Y, pressure, groups, nfold=5, variables=('CT', 'SA'), seed=0,
                   month=None, **kw):
    """Held-out predictions (profile, columns of Y) from nfold fits, each without one fold of groups."""
    fold = fold_ids(groups, nfold, seed)
    pred = np.full(Y.shape, np.nan, 'float32')
    for f in range(nfold):
        tr, te = fold != f, fold == f
        lut = fit(D[tr], doy[tr], year[tr], lon[tr], Y[tr], pressure, variables=variables,
                  month=None if month is None else np.asarray(month)[tr], **kw)
        pred[te] = np.concatenate(evaluate(lut, D[te], doy[te], lon[te], year[te], variables=variables), axis=1)
    return pred


def rms_table(err, pressure, by, bins=(0, 50, 100, 200, 300, 500, 800, 1000, 1500, 2000)):
    """rms of err (profile, pressure) per pressure bin (rows) and group `by` (columns, e.g. month)."""
    p = np.asarray(pressure)
    rows = {}
    for a, b in zip(bins[:-1], bins[1:]):
        k = (p >= a) & (p < b)
        if not k.any():
            continue
        e2 = np.nanmean(err[:, k] ** 2, axis=1)
        rows[f'{a}-{b}'] = pd.Series(e2).groupby(np.asarray(by)).mean() ** 0.5
    return pd.DataFrame(rows).T


def seasonal_by_window(y, doy, year, lon, lat, step=10, width=40, nharm=1, cell=(1, 2), year_ref=2015, min_n=200):
    """Seasonal harmonics of y per longitude window, with a fixed effect per geographic cell (cell = (dlat,
    dlon) degrees) and a linear trend, so that sampling of different places in different seasons does not
    alias into the seasonal cycle. Returns window centres and coefficients (centre, 2 nharm)."""
    ok = np.isfinite(y)
    y, doy, year, lon, lat = (np.asarray(v, 'float64')[ok] for v in (y, doy, year, lon, lat))
    cid = pd.factorize(pd.Series(np.floor(lat / cell[0])).astype(int).astype(str) + '_' +
                       pd.Series(np.floor(lon / cell[1])).astype(int).astype(str))[0]
    X = np.column_stack([harmonics(doy, nharm), year - year_ref])
    Z = np.column_stack([y, X])
    Z = Z - pd.DataFrame(Z).groupby(cid).transform('mean').values      # within-cell (fixed effects)
    centres = lon_centres(step)
    coef = np.full((len(centres), 2 * nharm), np.nan)
    for i, c in enumerate(centres):
        w = lon_weights(lon, c, width)
        m = w > 0
        if m.sum() < min_n:
            continue
        sw = np.sqrt(w[m])
        coef[i] = np.linalg.lstsq(Z[m, 1:] * sw[:, None], Z[m, 0] * sw, rcond=None)[0][:2 * nharm]
    return centres, coef


def amplitude_phase(c, s):
    """Amplitude and day of maximum of c cos(2π doy/365.25) + s sin(2π doy/365.25)."""
    amp = np.hypot(c, s)
    return amp, (np.degrees(np.arctan2(s, c)) % 360) / 360 * 365.25


def coverage_table(D, month, pressure_reach, D_bins, p_levels=(500, 1000, 1500, 2000)):
    """Number of profiles per D bin and season, and per D bin reaching each pressure level."""
    season = pd.Series(np.asarray(month)).map({12: 'DJF', 1: 'DJF', 2: 'DJF', 3: 'MAM', 4: 'MAM', 5: 'MAM',
                                               6: 'JJA', 7: 'JJA', 8: 'JJA', 9: 'SON', 10: 'SON', 11: 'SON'})
    b = pd.cut(D, D_bins)
    t = pd.crosstab(b, season.values).reindex(index=b.categories, columns=['DJF', 'MAM', 'JJA', 'SON'], fill_value=0)
    for pl in p_levels:
        t[f'reach {pl}'] = pd.Series(np.asarray(pressure_reach) >= pl).groupby(b, observed=False).sum().values
    return t
