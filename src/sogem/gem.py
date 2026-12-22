"""
GEM fit and lookup table: CT, SA(p, D[, doy, year]) per longitude window.

Model per pressure level (docs/time-varying-gem.md):

    X(p, D, t) = mean(p, D) + Σ_k [cos_k(p, D) cos(2πk doy/365.25) + sin_k(p, D) sin(...)] + trend(p, D)·(year − ref)/10

Every coefficient is a cubic B-spline in D with a second-difference penalty (P-spline). All terms are fitted
jointly by weighted least squares (cos² longitude weights), for all levels at once (one matrix, many
right-hand sides; levels with the same data mask share one solve).

    lut = fit_gem(D, doy, year, lon, Y, pressure, variables, terms=TERMS, ...)       # xarray lookup table
    lut = fit_static_gem(...)                    # terms mean (+ trend)
    lut = fit_seasonal_anomaly(..., method='joint' | 'residual')
    lut = blend_deep(upper, deep, p0, p1)
    CT, SA = evaluate(lut, D, doy, lon, year)    # (profile, pressure)
"""
import numpy as np
import scipy.sparse as sp
import xarray as xr
from joblib import Parallel, delayed
from scipy.interpolate import BSpline

from .fronts import in_domain
from .index import harmonics, lon_centres, lon_interp_weights, lon_weights

TERMS = ['mean', 'cos1', 'sin1', 'cos2', 'sin2', 'trend']
HARMONIC = ['cos1', 'sin1', 'cos2', 'sin2']
SEASONS = [(12, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11)]


# --------------------------------------------------------------------------------------------------
# basis
# --------------------------------------------------------------------------------------------------


def bspline_basis(x, lo, hi, nseg, deg=3):
    """Cubic B-spline design matrix (sparse, n x (nseg + deg)) on equally spaced knots over [lo, hi]."""
    dx = (hi - lo) / nseg
    t = lo + dx * np.arange(-deg, nseg + deg + 1)
    x = np.clip(np.asarray(x, 'float64'), lo, hi - 1e-9 * dx)
    return BSpline.design_matrix(x, t, deg).tocsr()


def time_terms(doy, year, terms, year_ref=2015):
    """(n, len(terms)) columns of the time functions of each term."""
    doy, year = np.asarray(doy, 'float64'), np.asarray(year, 'float64')
    h = harmonics(doy, 2)
    cols = {'mean': np.ones_like(doy), 'cos1': h[:, 0], 'sin1': h[:, 1], 'cos2': h[:, 2], 'sin2': h[:, 3],
            'trend': (year - year_ref) / 10.0}
    return np.column_stack([cols[t] for t in terms])


def _penalty(nb, lams, ridges):
    """Second-difference penalty (smoothness in D) per term, plus a ridge (shrinkage to 0) for the harmonic
    and trend terms, so that they vanish where the data do not constrain them (e.g. D ranges sampled in one
    or two seasons only)."""
    Dm = np.diff(np.eye(nb), 2, axis=0)
    P = Dm.T @ Dm
    return sp.block_diag([lam * P + r * np.eye(nb) for lam, r in zip(lams, ridges)]).toarray()


def _design(B, G):
    return sp.hstack([B.multiply(G[:, [j]]) for j in range(G.shape[1])]).tocsr()


def taper(pressure, p0, p1):
    """1 above p0, cos² to 0 at p1, 0 below."""
    p = np.asarray(pressure, 'float64')
    x = np.clip((p - p0) / (p1 - p0), 0, 1)
    return np.cos(0.5 * np.pi * x) ** 2


# --------------------------------------------------------------------------------------------------
# one window
# --------------------------------------------------------------------------------------------------

def _solve_groups(X, w, Y, A_full, P):
    """Solve (X'WX/Σw + P) c = X'WY/Σw per group of columns of Y with the same finite-data mask."""
    fin = np.isfinite(Y)
    keys = {}
    for j in range(Y.shape[1]):
        keys.setdefault(np.packbits(fin[:, j]).tobytes(), []).append(j)
    coef = np.full((X.shape[1], Y.shape[1]), np.nan)
    for cols in keys.values():
        r = fin[:, cols[0]]
        if r.sum() < X.shape[1] // 3:
            continue
        sw = w[r].sum()
        if r.all() and A_full is not None:
            A = A_full
        else:
            Xr = X[r]
            A = (Xr.T @ Xr.multiply(w[r][:, None])).toarray() / sw
        rhs = (X[r].multiply(w[r][:, None])).T @ Y[r][:, cols] / sw
        coef[:, cols] = np.linalg.solve(A + P, rhs)
    return coef


def _fit_window(D, G, Y, w, doy_month, lo, hi, nseg, lams, D_grid, h, outlier_sigma, outlier_frac):
    """Fit one longitude window; returns coefficient fields on D_grid (term, D, column), coverage (D, column),
    minimum seasonal coverage (D, column) and the number of outlier profiles removed."""
    nt = G.shape[1]
    B = bspline_basis(D, lo, hi, nseg)
    nb = B.shape[1]
    X = _design(B, G)
    P = _penalty(nb, *lams)
    A_full = (X.T @ X.multiply(w[:, None])).toarray() / w.sum()
    coef = _solve_groups(X, w, Y, A_full, P)

    n_out = 0
    if outlier_sigma:
        res = Y - X @ np.nan_to_num(coef)
        sig = 1.4826 * np.nanmedian(np.abs(res - np.nanmedian(res, axis=0)), axis=0)
        bad = np.abs(res) > outlier_sigma * sig
        frac = np.sum(bad, axis=1) / np.maximum(np.sum(np.isfinite(res), axis=1), 1)
        out = frac > outlier_frac
        n_out = int(out.sum())
        if n_out:
            keep = ~out
            X, Y, w, D, doy_month = X[keep], Y[keep], w[keep], D[keep], doy_month[keep]
            A_full = (X.T @ X.multiply(w[:, None])).toarray() / w.sum()
            coef = _solve_groups(X, w, Y, A_full, P)

    Bg = bspline_basis(D_grid, lo, hi, nseg).toarray()                    # (nD, nb)
    fields = np.einsum('db,tbl->tdl', Bg, coef.reshape(nt, nb, -1))      # (term, D, column)

    # coverage: weighted number of profiles within h of each D grid point, per column (finite data)
    H = sp.csr_matrix((np.abs(D_grid[:, None] - D[None, :]) <= h).astype('float32'))
    fin = np.isfinite(Y).astype('float32') * w[:, None].astype('float32')
    cov = H @ fin
    cov_season = np.min([H @ (fin * np.isin(doy_month, s)[:, None]) for s in SEASONS], axis=0)
    return fields.astype('float32'), cov.astype('float32'), cov_season.astype('float32'), n_out


# --------------------------------------------------------------------------------------------------
# all windows -> lookup table
# --------------------------------------------------------------------------------------------------

def _window_task(c, lon_width, lon, ok, D, G, Y, month, min_n, *args):
    w = lon_weights(lon, c, lon_width) * ok
    m = np.where(w > 0)[0]
    if len(m) < min_n:
        return None
    return _fit_window(D[m], G[m], Y[m], w[m], month[m], *args) + (len(m),)


def d_range(D, q=(0.001, 0.999), pad=0.02):
    lo, hi = np.nanquantile(D, q)
    return lo - pad * (hi - lo), hi + pad * (hi - lo)


def fit_gem(D, doy, year, lon, Y, pressure, variables=('CT', 'SA'), terms=TERMS, lon_step=10, lon_width=40,
            D_lim=None, nseg=30, nD=200, lam=None, year_ref=2015, min_cov=20, min_cov_season=5,
            harmonic_taper=None, outlier_sigma=5, outlier_frac=0.05, min_n=200, n_jobs=4, month=None):
    """Fit the GEM in longitude windows.

    D, doy, year, lon: (profile,); Y: (profile, len(variables) * len(pressure)) with the variables side by
    side (NaN where missing); month: (profile,) for the seasonal coverage (default from doy).
    lam: penalties {'mean': .., 'harmonic': .., 'trend': .. (smoothness in D), 'ridge': .. (shrinkage of the
    harmonic and trend terms)}; harmonic_taper: (p0, p1) dbar.
    Returns an xarray Dataset (lookup table) with <variable>(term, longitude, D, pressure), coverage and
    coverage_season (minimum over the four seasons), NaN where coverage < min_cov; the harmonic terms are 0
    where coverage_season < min_cov_season."""
    lam = {'mean': 1e-4, 'harmonic': 1e-3, 'trend': 1e-2, 'ridge': 1e-3, **(lam or {})}
    lams = ([lam['harmonic'] if t in HARMONIC else lam[t] for t in terms],
            [0.0 if t == 'mean' else lam['ridge'] for t in terms])
    pressure = np.asarray(pressure, 'float64')
    L = len(pressure)
    lo, hi = D_lim if D_lim is not None else d_range(D)
    D_grid = np.linspace(lo, hi, nD)
    h = (hi - lo) / nseg
    ok = np.isfinite(D) & (D >= lo) & (D <= hi) & np.isfinite(doy) & np.isfinite(year)
    G = time_terms(doy, year, terms, year_ref)
    month = np.asarray(month) if month is not None else ((np.asarray(doy) / 365.25 * 12).astype(int) % 12 + 1)
    lon, D, ok = np.asarray(lon, 'float64'), np.asarray(D, 'float64'), np.asarray(ok)
    centres = lon_centres(lon_step)

    # large arrays as arguments (memory-mapped by joblib), not in a closure (pickled per task)
    args = (lo, hi, nseg, lams, D_grid, h, outlier_sigma, outlier_frac)
    if lon_width >= 360:                                    # one circumpolar GEM: same fit at every centre
        res = [_window_task(centres[0], lon_width, lon, ok, D, G, Y, month, min_n, *args)] * len(centres)
    else:
        res = Parallel(n_jobs=n_jobs, max_nbytes='1M')(
            delayed(_window_task)(c, lon_width, lon, ok, D, G, Y, month, min_n, *args) for c in centres)

    nv, nt, nc = len(variables), len(terms), len(centres)
    fields = np.full((nt, nc, nD, nv * L), np.nan, 'float32')
    cov = np.zeros((nc, nD, L), 'float32')
    cov_s = np.zeros((nc, nD, L), 'float32')
    n_prof, n_out = np.zeros(nc, int), np.zeros(nc, int)
    for i, r in enumerate(res):
        if r is None:
            continue
        fields[:, i], c_all, c_s, n_out[i], n_prof[i] = r
        cov[i], cov_s[i] = c_all[:, :L], c_s[:, :L]          # coverage of the first variable

    ds = xr.Dataset(coords={'term': terms, 'longitude': centres, 'D': D_grid, 'pressure': pressure})
    valid = cov >= min_cov
    seas = cov_s >= min_cov_season
    tap = taper(pressure, *harmonic_taper) if harmonic_taper else np.ones(L)
    for k, v in enumerate(variables):
        f = fields[..., k * L:(k + 1) * L].copy()
        for j, t in enumerate(terms):
            if t in HARMONIC:
                f[j] = np.where(seas, f[j], 0) * tap
            f[j] = np.where(valid, f[j], np.nan)
        ds[v] = (('term', 'longitude', 'D', 'pressure'), f)
    ds['coverage'] = (('longitude', 'D', 'pressure'), cov)
    ds['coverage_season'] = (('longitude', 'D', 'pressure'), cov_s)
    ds['n_profiles'] = ('longitude', n_prof)
    ds['n_outliers'] = ('longitude', n_out)
    ds['D'].attrs = dict(long_name='GEM index: dynamic height anomaly / g', units='m')
    ds['pressure'].attrs = dict(units='dbar')
    ds['longitude'].attrs = dict(long_name='centre of the longitude window', units='degrees_east')
    ds['coverage'].attrs = dict(long_name=f'weighted number of profiles within {h:.3f} m of D')
    ds['coverage_season'].attrs = dict(long_name='minimum over DJF, MAM, JJA, SON of the coverage')
    ds.attrs.update(lon_width=lon_width, lon_step=lon_step, nseg=nseg, year_ref=year_ref,
                    lam=str(lam), min_cov=min_cov, min_cov_season=min_cov_season,
                    harmonic_taper=str(harmonic_taper), D_lim=f'{lo:.4f} {hi:.4f}',
                    model='X = mean + sum_k cos_k cos(2 pi k doy/365.25) + sin_k sin(...) + trend (year - year_ref)/10')
    return ds


def fit_static_gem(D, doy, year, lon, Y, pressure, trend=True, anchor=None, **kw):
    """Static GEM (mean, and trend). anchor (dbar): below this level fit Y(p) - Y(anchor) per profile and add
    the fitted value at the anchor back. Use it where the number of profiles drops with depth (core Argo stops
    at ~2000 dbar): the deep sample (ship CTDs, Deep Argo) is not representative of the profiles above, and
    fitting absolute values gives a T/S step and negative N² where the sample changes. Y is not modified."""
    terms = ['mean', 'trend'] if trend else ['mean']
    if anchor is None:
        return fit_gem(D, doy, year, lon, Y, pressure, terms=terms, **kw)
    p = np.asarray(pressure)
    L = len(p)
    ia = int(np.argmin(np.abs(p - anchor)))
    below = np.where(p > p[ia])[0]
    Y = np.array(Y, dtype='float32', copy=True)
    for v in range(Y.shape[1] // L):
        Y[:, v * L + below] -= Y[:, [v * L + ia]]
    ds = fit_gem(D, doy, year, lon, Y, pressure, terms=terms, **kw)
    for v in kw.get('variables', ('CT', 'SA')):
        ds[v] = xr.where(ds.pressure > p[ia], ds[v] + ds[v].isel(pressure=ia, drop=True), ds[v]).transpose(*ds[v].dims)
    ds.attrs['anchor'] = f'below {p[ia]:g} dbar: fitted Y(p) - Y({p[ia]:g}) plus the fit at {p[ia]:g} dbar'
    return ds


def fit_seasonal_anomaly(D, doy, year, lon, Y, pressure, method='joint', trend=True, **kw):
    """Seasonal GEM. method 'joint': mean, harmonics (and trend) fitted together (default); 'residual':
    static GEM first, harmonics fitted to its residuals (the two-stage design, for comparison)."""
    if method == 'joint':
        return fit_gem(D, doy, year, lon, Y, pressure,
                       terms=['mean'] + HARMONIC + (['trend'] if trend else []), **kw)
    static = fit_static_gem(D, doy, year, lon, Y, pressure, trend=trend, **kw)
    variables = kw.get('variables', ('CT', 'SA'))
    pred = np.concatenate(evaluate(static, D, doy, lon, year, variables=variables), axis=1)
    kw2 = dict(kw, D_lim=(float(static.D[0]), float(static.D[-1])), outlier_sigma=None)
    anom = fit_gem(D, doy, year, lon, Y - pred, pressure, terms=HARMONIC, **kw2)
    terms = ['mean'] + HARMONIC + (['trend'] if trend else [])
    out = static.reindex(term=terms)
    for v in variables:
        f = out[v].values
        mean_ok = np.isfinite(f[0])
        for t in HARMONIC:
            f[terms.index(t)] = np.where(mean_ok, np.nan_to_num(anom[v].sel(term=t).values), np.nan)
        out[v] = (out[v].dims, f)
    out['coverage_season'] = anom['coverage_season']
    out.attrs['method'] = 'residual'
    return out


# --------------------------------------------------------------------------------------------------
# evaluation and blending
# --------------------------------------------------------------------------------------------------

def evaluate(lut, D, doy, lon, year=None, variables=('CT', 'SA'), terms=None, chunk=5000, domain=True):
    """Evaluate the lookup table at (D, doy, lon, year) per profile: linear in longitude (between window
    centres) and in D. year None: the reference year (no trend). domain: NaN where D is outside the fronts
    stored in the table (front_D, interpolated to lon); False: wherever the table has values.
    Returns a list of (profile, pressure) arrays, one per variable."""
    D, doy, lon = (np.atleast_1d(np.asarray(x, 'float64')) for x in (D, doy, lon))
    year = np.full_like(D, lut.attrs['year_ref']) if year is None else np.broadcast_to(np.asarray(year, 'float64'), D.shape)
    terms = [t for t in (terms or list(lut.term.values)) if t in lut.term.values]
    G = time_terms(doy, year, terms, lut.attrs['year_ref'])
    i0, i1, w0, w1 = lon_interp_weights(lon, lut.longitude.values)
    Dg = lut.D.values
    x = (D - Dg[0]) / (Dg[1] - Dg[0])
    j0 = np.clip(np.floor(x).astype(int), 0, len(Dg) - 2)
    wd = x - j0
    outside = (x < 0) | (x > len(Dg) - 1) | ~np.isfinite(x)
    if domain and 'front_D' in lut:
        outside |= ~in_domain(D, lon, lut.longitude.values, lut.front_D.sel(front='south').values,
                              lut.front_D.sel(front='north').values)
    out = []
    for v in variables:
        F = lut[v].sel(term=terms).values                                   # (term, lon, D, p)
        res = np.full((len(D), F.shape[-1]), np.nan, 'float32')
        for s in range(0, len(D), chunk):
            sl = slice(s, s + chunk)
            a, b, c = i0[sl], i1[sl], j0[sl]
            wa, wb, wdd = w0[sl, None], w1[sl, None], wd[sl, None]
            val = 0
            for j in range(len(terms)):
                f = F[j]
                corner = ((1 - wdd) * (wa * f[a, c] + wb * f[b, c]) + wdd * (wa * f[a, c + 1] + wb * f[b, c + 1]))
                val = val + corner * G[sl, j:j + 1]
            res[sl] = val
        res[outside] = np.nan
        out.append(res)
    return out


def blend_deep(upper, deep, p0=1000, p1=1500, variables=('CT', 'SA')):
    """Upper (seasonal) and deep (static) lookup tables on the same longitude and D grids, blended with cos²
    weights in pressure over p0..p1 (upper above p0, deep below p1). Terms missing in one part count as 0
    (the harmonics are 0 below their taper). Where one part is missing in the overlap the other is used."""
    assert np.allclose(upper.D, deep.D) and np.allclose(upper.longitude, deep.longitude), "different grids"
    terms = list(dict.fromkeys(list(upper.term.values) + list(deep.term.values)))
    p = np.union1d(upper.pressure.values, deep.pressure.values)
    wu = xr.DataArray(taper(p, p0, p1), dims='pressure', coords={'pressure': p})
    out = xr.Dataset(coords={'term': terms, 'longitude': upper.longitude, 'D': upper.D, 'pressure': p})
    for v in variables:
        U = upper[v].reindex(term=terms, pressure=p)
        Dd = deep[v].reindex(term=terms, pressure=p)
        has_u = np.isfinite(U.sel(term='mean'))
        has_d = np.isfinite(Dd.sel(term='mean'))
        U, Dd = U.fillna(0), Dd.fillna(0)
        w = xr.where(has_u & has_d, wu, xr.where(has_u, 1.0, 0.0))
        out[v] = (w * U + (1 - w) * Dd).where(has_u | has_d).astype('float32').transpose('term', 'longitude', 'D', 'pressure')
    for c in ('coverage', 'coverage_season'):
        if c in upper and c in deep:
            out[c] = xr.where(wu > 0.5, upper[c].reindex(pressure=p), deep[c].reindex(pressure=p)).astype('float32')
    out.attrs = dict(upper.attrs, blend=f'cos2 weights {p0}-{p1} dbar', deep_lon_width=deep.attrs.get('lon_width'))
    return out


def fill_deep(win, circ, variables=('CT', 'SA')):
    """Continue a windowed table below its deepest valid level with the shape of a wider (e.g. circumpolar)
    table: X(p) = circ(p) - circ(p_k) + win(p_k) below p_k, the deepest valid level of win per (longitude, D).
    Continuous at p_k; adds the variable deep_filled (1 where filled)."""
    p = win.pressure.values
    assert np.array_equal(p, circ.pressure.values) and list(win.term.values) == list(circ.term.values)
    ok = np.isfinite(win[variables[0]].sel(term='mean').values)                   # (lon, D, p)
    k = np.where(ok, np.arange(len(p)), -1).max(-1)                                  # deepest valid index
    below = (np.arange(len(p)) > k[..., None]) & (k[..., None] >= 0)
    kk = np.maximum(k, 0)[None, ..., None]
    out = win.copy()
    filled = np.zeros(ok.shape, bool)
    for v in variables:
        W, C = win[v].values, circ[v].values                                          # (term, lon, D, p)
        Wk = np.take_along_axis(W, np.broadcast_to(kk, W.shape[:-1] + (1,)), -1)
        Ck = np.take_along_axis(C, np.broadcast_to(kk, C.shape[:-1] + (1,)), -1)
        F = C - Ck + Wk
        use = below[None] & np.isfinite(F)
        out[v] = (win[v].dims, np.where(use, F, W).astype(W.dtype), win[v].attrs)
        filled |= use[0]
    out['deep_filled'] = (('longitude', 'D', 'pressure'), filled.astype('int8'),
                          dict(long_name='1: below the deepest level with enough profiles in the window, shape '
                                         'from the circumpolar deep GEM (sogem.gem.fill_deep)'))
    return out


def fill_top(lut, p_fill=10, variables=('CT', 'SA')):
    """Fill levels shallower than p_fill upwards from the next deeper valid level (most profiles start a few
    dbar below the surface; the top is mixed)."""
    p = lut.pressure.values
    out = lut.copy()
    for v in variables:
        X = lut[v].values.copy()
        for j in range(int(np.searchsorted(p, p_fill)) - 1, -1, -1):
            X[..., j] = np.where(np.isfinite(X[..., j]), X[..., j], X[..., j + 1])
        out[v] = (lut[v].dims, X, lut[v].attrs)
    return out
