# Time-varying GEM: design and open items

Status: design of v0.1, December 2026. The method and functions are described in the [manual](manual.md); this
page collects the design choices, the tests behind them and the open items. Items marked *test* are decided by
the validation (cross-validation), not up front.

## Two time-varying components

The classic GEM is static: one profile per value of the index $D$. Here the GEM varies in time with two
components on top of the static, annual-mean GEM $X_0$:

$$
X(p, D, t) = \underbrace{X_0(p, D)}_{\text{static}}
  + \underbrace{S(p, D, \mathrm{doy})}_{\text{seasonal (monthly)}}
  + \underbrace{C(p, D, \mathrm{year})}_{\text{climatological (yearly)}}
$$

for Conservative Temperature and Absolute Salinity ($X$), at each pressure level $p$ and longitude window.

- **Seasonal (monthly) component** $S$: the seasonal cycle of the mixed layer and the seasonal thermocline, which
  one static profile per $D$ cannot have (README item 1.2). In v0.1.
- **Climatological (yearly) component** $C$: water-mass change at fixed $D$ from year to year, as opposed to
  the movement of the fronts, which the index already follows. In v0.1 a linear trend; a GEM that varies from
  year to year is an open item.

Both are fitted jointly with $X_0$ (one weighted least-squares problem), because the sampling is uneven in both
season (ship CTDs and the ice zone in summer) and year (few profiles before Argo, 2004–2005). A static GEM
fitted first would absorb the sampling bias, and fits to its residuals could not undo it. The joint fit equals
the two-stage fit when the sampling is uniform; the two-stage version is kept (`gem.method: residual`) and
compared in the validation.

## Seasonal (monthly) component

v0.1: annual and semi-annual harmonics of the day of year,

$$
S(p, D, \mathrm{doy}) = \sum_{k=1}^{2} \left[ A_k(p, D) \cos\frac{2\pi k\,\mathrm{doy}}{365.25}
  + B_k(p, D) \sin\frac{2\pi k\,\mathrm{doy}}{365.25} \right]
$$

- **Depth limit.** $A_k$, $B_k$ are tapered to zero between 800 and 1200 dbar ($\cos^2$; `gem.harmonic_taper`):
  below the seasonal thermocline a fitted seasonal signal would be aliasing.
- **Shrinkage.** A ridge penalty shrinks $A_k$, $B_k$ to zero where the data do not constrain them (e.g. a $D$ range
  sampled in one season only), and they are only kept where every season has `gem.min_cov_season` profiles.
- **Index.** $D$ itself has a small seasonal steric cycle from the top $p_\mathrm{surf}$ dbar. *Test*:
  $p_\mathrm{surf}$ = 20 dbar vs 500 dbar (below the winter mixed layer); spurious seasonal signal at
  1000–2000 dbar in the fit without taper would show a contaminated index (step 03, `gem.index_test`).
- **Comparisons (open).** With the GoodHope seasonal GEM of Swart et al. (2010, Fig. 5; step 03 draws the
  seasonal CT anomaly at 0–30°E, `seasonal_0-30E.png`), and with the seasonal correction of Meijers et al.
  (2011): one seasonal curve of the residuals per level to 300 dbar, the same for all $D$ (after Watts et al.
  2001), as a baseline for the joint fit.
- **Top 100 dbar (open).** The remaining misfit in the mixed layer is probably dominated by Ekman processes:
  wind-driven transport and mixing are not set by the front position, so a geostrophic index cannot carry them.
  Next: regress the residuals at 0–100 dbar on wind stress and Ekman transport (ERA5 on av17) and on the SST
  anomaly.

## Climatological (yearly) component

v0.1: a linear trend per decade,

$$
C(p, D, \mathrm{year}) = \beta(p, D)\, \frac{\mathrm{year} - 2015}{10}
$$

(`gem.trend`, reference year `gem.year_ref`). It keeps changes in sampling over time and the upper-ocean
warming (about 0.1 °C per decade) out of the mean and seasonal terms; products are evaluated at their actual
year. Evidence that such a term is needed: in SatGEM-2, which keeps a static GEM, the residuals at fixed
dynamic height carry about 35% of the 1993–2023 CT trend ("water-mass change"), largest in the top 500 dbar in
the SAMW and AAIW layers, with about 0.04 °C per decade below 1000 dbar (Wyatt et al. 2026, section 4.1, Fig. 4).

**Yearly GEM (open; issue #2).** Let $C$ vary from year to year rather than linearly, so that the GEM follows
water-mass change (and its acceleration after 2014 in SatGEM-2). Points to work out:

- **Data sparsity.** A single year has too few profiles in many (window, $D$) cells, especially before Argo
  (2004–2005) and in the deep ocean. Options:
  - start in the Argo era (`gem.fit_years: [2005, null]`);
  - fit the yearly terms as a smooth function of year (a P-spline in time, like the splines in $D$) with a ridge
    penalty, so that they shrink to the long-term GEM where a year is poorly sampled, as the seasonal terms do;
  - pool neighbouring years, or use wider longitude windows for the yearly terms (see *Longitude windows* below);
  - a coverage criterion per year, as `gem.min_cov_season` for the seasons.
- **Validation.** Leave whole years out in the cross-validation of step 03 (already one of its fold types) and
  compare with the linear trend.
- **Index.** Barystatic sea level in ADT would be read as a change of $D$ (manual, section 7), so the products of a
  yearly GEM need steric SSH (GRACE) to separate water-mass change from front movement (see *Barystatic sea
  level* below).

## Common to both components

- **One index $D$** for all terms and depths: the dynamic height anomaly $D(p_\mathrm{surf}/p_\mathrm{ref})/g$ at
  $p_\mathrm{surf}$ relative to $p_\mathrm{ref}$, with constant $g$ (Sun & Watts 2001). $p_\mathrm{ref}$ (1900 dbar)
  is a level most core Argo profiles reach, never the deepest level of each profile, which would mix bottom depth
  into the index.
- **Splines in $D$.** Each coefficient is a cubic B-spline in $D$ with equally spaced knots and a second-difference
  penalty (P-splines, Eilers & Marx 1996); the seasonal and trend coefficients get stronger penalties than $X_0$.
  The model is linear in the data, so all levels are solved at once (one matrix, many right-hand sides).
- **Longitude windows.** Overlapping $\cos^2$ windows, 20° full width (`gem.lon_width`) with centres every 10°,
  60° for the deep part, and linear interpolation in longitude between the centres. Needed for the zonal changes
  along the ACC, e.g. NADW entering in the Atlantic sector and being transformed into CDW downstream. *Test*:
  window width by cross-validation (`gem.width_test`; results below).
- **Coverage.** No extrapolation in $D$: a (window, $D$, $p$) point is valid when enough profiles
  (`gem.min_cov`) lie near $D$. Coverage tables are part of the validation.
- **Outliers.** One robust pass (5 × MAD per level) before the final fit.

## Domain: between two fronts

The GEM covers the ACC and the Subantarctic Zone: from the southern boundary of the ACC (SB, ADT −1.11 m;
Park et al. 2019) to ADT 0.60 m, north of their NB (0.30 m) so that the VelaGEM regional domain is covered
(`gem.domain`). North of it the water masses at one $D$ are too varied for a single-index GEM; south of it sea
ice degrades ADT. Each front is one $D$ value per longitude window (`sogem.fronts`), from an ADT contour
(converted with the ADT → $D$ fit) or a hydrographic criterion (Orsi et al. 1995). The fit uses profiles within
the fronts ± `pad` (0.1 m of $D$), so the spline edges lie outside the product. History and tests: manual,
section 5.

## Index from SSH

Per longitude window, $D = a\,\mathrm{ADT} + b$ + annual and semi-annual harmonics, with DUACS L4 ADT
interpolated to each profile's time and position. The harmonics remove the seasonal steric (and manometric)
cycle of ADT that would otherwise be read as front movement (check: the seasonal steric height 0–$p_\mathrm{ref}$
from ADT → $D$ → GEM against the profiles' own, step 03). Where DUACS sets `flag_ice` the products are masked;
the lookup table itself, indexed by $D$, is valid wherever profiles cover it. Manual, section 7.

## Deep part

Below about 1000 dbar the GEM is static plus the linear trend (no seasonal terms), from ship CTDs (CCHDO, WOD)
and Deep Argo, with wider longitude windows; upper and deep parts are blended with $\cos^2$ weights over
1000–1500 dbar. Core Argo stops at about 2000 dbar, so the deep sample is a subset with its own T/S at the same
$D$: below `gem.deep_anchor` (= $p_\mathrm{ref}$) the deep fit uses each profile's difference from its own value
at the anchor, and the GEM value at the anchor is added back. Manual, section 6.

## Data (v0.1)

- Core Argo (GDAC, AWS mirror; snapshot doi:10.17882/42182#139379): D/A mode, adjusted values, QC 1–2,
  primary sampling, JULD/POSITION QC 1/2/5/8.
- Ship CTDs: CCHDO (WOCE flags 2, 6) and WOD CTD (flag 0).
- Pressure grid: 2 dbar to 2000 dbar, 10 dbar below. Interpolation between good samples at most 100 dbar
  (Argo) or 20 dbar (ship CTD) apart; a profile is cut at its first wider gap.
- Duplicates across sources (2 km, 3 h) removed, keeping CCHDO > Argo > WOD.
- Not in v0.1: seal CTDs (MEOP, WOD APB), BGC Argo, bottle data, gliders. Seal profiles rarely reach
  $p_\mathrm{ref}$, so they would need an ADT-based index; they are the obvious independent check of the winter
  mixed layer.

## Lookup table

`processed/<version>/sogem_lut.nc`: CT and SA as `(term, longitude, D, pressure)` with
term = mean, cos1, sin1, cos2, sin2, trend (the static, seasonal and climatological components), plus coverage,
the ADT → $D$ coefficients, the domain fronts and metadata. Storing the coefficients instead of a time axis is
exact for every day and year and much smaller; `sogem.gem.evaluate(lut, D, doy, lon, year)` returns CT, SA($p$).
Gridded fields from daily ADT: `sogem.product.gem_from_adt` and step 04.

## Validation (step 03 and 05)

- Cross-validation leaving out whole floats/cruises and whole years: rms misfit by depth and month, static vs
  seasonal, and against longitude.
- Mixed-layer depth from the GEM vs the profiles' own MLD and de Boyer Montégut (2023).
- Seasonal steric height 0–$p_\mathrm{ref}$ at the profiles: observed, GEM at the observed $D$, GEM with $D$ from
  ADT, and ADT itself, as harmonics per window with a fixed effect per 1° × 2° cell.
- Coverage tables ($D$ × season × depth), the fronts per window, the longitude window width.
- Held-out month (step 05): a GEM fitted without that year, against the month's profiles and WOA23.

## Results so far (v0.1-dev, December 2026)

- **Longitude windows** (domain SB to ADT 0.60). Cross-validated CT rms, seasonal GEM (°C):

  | Window | 0–100 dbar | 100–500 dbar | 500–1500 dbar |
  |---|---|---|---|
  | 10° | 1.484 | 0.805 | 0.166 |
  | 20° | 1.474 | 0.803 | 0.167 |
  | 40° | 1.499 | 0.821 | 0.170 |
  | 360° (circumpolar) | 2.172 | 1.518 | 0.489 |

  A circumpolar GEM roughly triples the misfit at 500–1500 dbar, so longitude dependence is needed; 10° and 20°
  are equal, and 20° is the default.
- **Held-out March 2024** (GEM fitted to 2000–2023, 1,411 independent profiles inside the domain): the seasonal
  GEM beats the static GEM at all depths, and WOA23 March from 100 dbar down by 20–40% (CT 0.56 vs 0.82 °C at
  300–500 dbar); at 50–100 dbar they are equal, in the top 50 dbar WOA23 is better (1.15 vs 1.40 °C). SA: the
  seasonal GEM beats both at all depths. Residuals with depth: README and `notebooks/1.2_circumpolar-gem.ipynb`.
- **Domain.** The linear ADT → $D$ relation holds to both boundaries, and the misfit rises gradually towards them
  without a jump, so the domain is not narrowed (manual, section 5).

## Other open items (December 2026; tasks in issue #2)

- **Longitude windows: adaptive, anisotropic mapping (Meijers et al. 2011).** satGEM mapped CT and SA by
  Gaussian optimal interpolation on a 1/3° longitude × 0.01 dyn m grid, with length scales that grow with the
  data density until 150 profiles are included (at most 15° of longitude), and an anisotropy of 1° of longitude
  per 0.01 dyn m: narrow where Argo is dense, wide in sparse sectors (deep ocean, 0–60°E, the Pacific sector).
  To test: a window width per centre and depth set by a target effective number of profiles, compared by
  cross-validation. Their archive is mirrored at `/g/data/ik11/observations/satgem/` for a direct comparison.
  This also matters for the yearly component, whose terms see far fewer profiles per window.
- **Northern limit.** SatGEM-2 stops at the 0.3 m steric SSH contour because one dynamic height maps to more than
  one T/S profile north of it; the default here (ADT 0.60 m) goes further north for VelaGEM. Check the held-out
  misfit between 0.30 and 0.60 m per $D$ bin.
- **Barystatic sea level.** The ADT → $D$ residual drifts by −1.45 mm/yr because ADT includes the barystatic
  sea-level rise; remove it with GRACE as SatGEM-2 does (Wyatt et al. 2026; manual, section 7).
- **Circumpolar product with velocities.** Add a circumpolar region (0.25°, coarser levels) with velocities to
  `product.run_regions`.

## References

See the [manual](manual.md#13-references) for the full references: Eilers & Marx (1996), Meijers et al. (2011),
Orsi et al. (1995), Park et al. (2019), Sun & Watts (2001), Swart et al. (2010), Watts et al. (2001),
Wyatt et al. (2026).
