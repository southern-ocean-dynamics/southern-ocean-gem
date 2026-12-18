"""
Domain of the GEM between two fronts (default: ADT 0.60 m in the north, north of the ACC's northern boundary,
and the southern boundary of the ACC, SB -1.11 m after Park et al. 2019, in the south), as values of the GEM
index D per longitude window.

Because the GEM is indexed by D, a front is one D value per longitude window. Two ways to get it:

  - 'adt': the front is an ADT contour (m, DUACS), e.g. NB 0.30 m, SB -1.11 m (Park et al. 2019);
    D_front = a ADT_front + b with the annual-mean part of the ADT -> D fit of that window (sogem.index.fit_index_from_adt);
  - 'hydrography': the front is a hydrographic criterion (Orsi et al. 1995) evaluated per profile, e.g.
    CT at 100 dbar = 11 °C (STF) or max CT below 500 dbar = 1.8 °C (SACCF); D_front is the D that best
    separates profiles on either side of the criterion (fewest misclassified, weighted by the window).

    crit = criterion_values(CT, p, {'ct_at': 100})                  # per profile
    D_f = front_D_hydrography(D, crit, 11.0, lon, step, width)       # per window centre
    D_f = front_D_adt(-1.11, adt_fit)                                # same, from an ADT contour
    ok = in_domain(D, lon, centres, D_south, D_north, pad)           # profiles used in the fit

References: Orsi, Whitworth & Nowlin (1995, DSR I 42, 641-673); Sokolov & Rintoul (2009, JGR 114, C11018);
Park et al. (2019, JGR Oceans, doi:10.1029/2019JC015024).
"""
import numpy as np
from oceanpy.obs.hydrography import best_split as split_D, front_criterion as criterion_values   # noqa: F401

from .index import lon_centres, lon_interp_weights, lon_weights


def front_D_hydrography(D, crit, threshold, lon, step=10, width=40, min_n=50):
    """D of a front per longitude window from a criterion (profiles with crit > threshold are on the warm,
    high-D side). Returns (centres, D_front, misclassified fraction)."""
    ok = np.isfinite(D) & np.isfinite(crit)
    D, warm, lon = D[ok], crit[ok] > threshold, lon[ok]
    centres = lon_centres(step)
    Df, err = np.full(len(centres), np.nan), np.full(len(centres), np.nan)
    for i, c in enumerate(centres):
        w = lon_weights(lon, c, width)
        m = w > 0
        if m.sum() >= min_n and warm[m].any() and (~warm[m]).any():
            Df[i], err[i] = split_D(D[m], warm[m], w[m])
    return centres, Df, err


def front_D_adt(adt_front, adt_fit):
    """D of a front given as an ADT contour (m), per window of an ADT -> D fit (annual-mean part)."""
    c = adt_fit['coef']
    return c[:, 0] * np.asarray(adt_front, 'float64') + c[:, 1]


def adt_of_D(D_front, adt_fit):
    """ADT contour (m) that corresponds to D per window (inverse of front_D_adt)."""
    c = adt_fit['coef']
    return (np.asarray(D_front) - c[:, 1]) / c[:, 0]


def at_lon(values, centres, lon):
    """Per-window values interpolated linearly in longitude to lon."""
    i0, i1, w0, w1 = lon_interp_weights(lon, centres)
    return values[i0] * w0 + values[i1] * w1


def in_domain(D, lon, centres, D_south, D_north, pad=0.0):
    """True where D lies between the southern and northern front (interpolated to lon), extended by pad."""
    lo, hi = at_lon(D_south, centres, lon), at_lon(D_north, centres, lon)
    return (D >= lo - pad) & (D <= hi + pad)


def domain_columns(D, lat, D_south, D_north, run=2.0, lon=None, lon_run=None):
    """Geographic domain on a (latitude, longitude) grid (latitude ascending): per longitude, the points north
    of the southern front and south of the northern front as lines. Going south, the domain ends at the first stretch of `run`
    degrees latitude where D < D_south; going north, at the first stretch where D > D_north. D alone is
    ambiguous: south of the ACC, ADT (and D from it) rises again towards the Antarctic margin in the
    subpolar gyres. D_south, D_north: per longitude (already interpolated). lon, lon_run (degrees): if both
    given, the cut latitudes are a running median over lon_run degrees of longitude (wrapping round for a
    circumpolar grid), so a single meridian where D near the front breaks the stretch does not open a stripe
    to the coast. Returns a boolean mask."""
    D = np.asarray(D, 'float64')
    ny = D.shape[0]
    n = max(1, int(round(run / abs(lat[1] - lat[0]))))
    k = np.ones(n)

    def runs(b):                      # True where a run of n True values starts at j (going north)
        c = np.apply_along_axis(lambda x: np.convolve(x, k, 'valid'), 0, b.astype(float))
        return np.vstack([c >= n, np.zeros((n - 1, b.shape[1]), bool)])

    south = runs(D < D_south[None, :])                # run covers j .. j+n-1
    j_s = np.where(south, np.arange(ny)[:, None] + n - 1, -1).max(0)       # northern end of the northernmost run
    north = runs(D > D_north[None, :])
    j_n = np.where(north, np.arange(ny)[:, None], ny).min(0)                # southern end of the southernmost run
    if lon is not None and lon_run and D.shape[1] > 2:
        from scipy.ndimage import median_filter
        lon = np.asarray(lon, 'float64')
        dlon = np.median(np.abs(np.diff(lon)))
        w = 2 * int(round(lon_run / dlon / 2)) + 1                          # odd number of columns
        mode = 'wrap' if (lon.max() - lon.min() + dlon) >= 360 - 1e-6 else 'nearest'
        j_s = median_filter(j_s, size=w, mode=mode)
        j_n = median_filter(j_n, size=w, mode=mode)
    j = np.arange(ny)[:, None]
    return (j > j_s[None, :]) & (j < j_n[None, :])
