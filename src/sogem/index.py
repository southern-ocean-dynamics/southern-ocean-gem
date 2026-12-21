"""
GEM index: dynamic height anomaly D(p_surf/p_ref)/g from profiles, and the same index from SSH (ADT).

    D = dynamic_height(SA, CT, p, p_surf, p_ref)           # m, one value per profile
    coef = fit_index_from_adt(D, adt, doy, lon, ...)        # D = a ADT + b + seasonal harmonics, per lon window
    D_ssh = index_from_adt(coef, adt, doy, lon)

g is a constant (G0): dynamic height is an energy per mass, dividing by a latitude-dependent g would add
spurious structure (cf. the VelaGEM buoyancy bug).
"""
import numpy as np
from oceanpy.obs.hydrography import G0, dynamic_height                   # noqa: F401 (general: oceanpy)


# --------------------------------------------------------------------------------------------------
# longitude windows (shared with the GEM fit)
# --------------------------------------------------------------------------------------------------

def harmonics(doy, nharm=2):
    """Columns cos(2πk doy/365.25), sin(...), k = 1..nharm."""
    ph = 2 * np.pi * np.asarray(doy, 'float64') / 365.25
    return np.column_stack([f(k * ph) for k in range(1, nharm + 1) for f in (np.cos, np.sin)])


def lon_centres(step):
    return np.arange(-180, 180, step, dtype='float64')


def lon_weights(lon, centre, width):
    """cos² weights of a longitude window: 1 at the centre, 0 at ±width/2 (wraps around the globe).
    width >= 360: weight 1 everywhere (one circumpolar GEM)."""
    if width >= 360:
        return np.ones(np.shape(lon))
    d = (np.asarray(lon) - centre + 180) % 360 - 180
    return np.where(np.abs(d) < width / 2, np.cos(np.pi * d / width) ** 2, 0.0)


def lon_interp_weights(lon, centres):
    """Indices and weights to interpolate a field given at the window centres linearly in longitude."""
    step = centres[1] - centres[0]
    x = ((np.asarray(lon, 'float64') - centres[0]) % 360) / step
    i0 = np.floor(x).astype(int) % len(centres)
    w1 = x - np.floor(x)
    return i0, (i0 + 1) % len(centres), 1 - w1, w1


# --------------------------------------------------------------------------------------------------
# index from SSH
# --------------------------------------------------------------------------------------------------

def fit_index_from_adt(D, adt, doy, lon, step=10, width=40, nharm=2, min_n=50):
    """Per longitude window: D = a ADT + b + Σ_k (c_k cos + s_k sin)(2πk doy/365.25), weighted least squares
    (cos² longitude weights). Returns a dict of arrays over the window centres: coef (centre, 2 + 2 nharm;
    order a, b, c1, s1, c2, s2), n, rms, r2."""
    ok = np.isfinite(D) & np.isfinite(adt) & np.isfinite(doy) & np.isfinite(lon)
    D, adt, doy, lon = D[ok], adt[ok], doy[ok], lon[ok]
    X = np.column_stack([adt, np.ones_like(adt), harmonics(doy, nharm)])
    centres = lon_centres(step)
    coef = np.full((len(centres), X.shape[1]), np.nan)
    n, rms, r2 = (np.zeros(len(centres)) for _ in range(3))
    for i, c in enumerate(centres):
        w = lon_weights(lon, c, width)
        m = w > 0
        n[i] = m.sum()
        if n[i] < min_n:
            continue
        sw = np.sqrt(w[m])
        coef[i] = np.linalg.lstsq(X[m] * sw[:, None], D[m] * sw, rcond=None)[0]
        res = D[m] - X[m] @ coef[i]
        rms[i] = np.sqrt(np.average(res ** 2, weights=w[m]))
        r2[i] = 1 - np.average(res ** 2, weights=w[m]) / np.average((D[m] - np.average(D[m], weights=w[m])) ** 2, weights=w[m])
    return dict(centres=centres, width=width, nharm=nharm, coef=coef, n=n, rms=rms, r2=r2,
                terms=['a', 'b'] + [f'{f}{k}' for k in range(1, nharm + 1) for f in ('c', 's')])


def index_from_adt(fit, adt, doy, lon, seasonal=True):
    """D from ADT with the window coefficients of fit_index_from_adt, interpolated linearly in longitude."""
    i0, i1, w0, w1 = lon_interp_weights(lon, fit['centres'])
    c = fit['coef'][i0] * np.asarray(w0)[..., None] + fit['coef'][i1] * np.asarray(w1)[..., None]
    D = c[..., 0] * adt + c[..., 1]
    if seasonal:
        D = D + np.sum(c[..., 2:] * harmonics(np.ravel(doy), fit['nharm']).reshape(np.shape(doy) + (-1,)), axis=-1)
    return D
