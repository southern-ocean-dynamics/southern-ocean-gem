# Seasonal (time-varying) upper-ocean GEM: design

Status: design for v0.1, December 2026. Items marked *test* are decided by the validation (cross-validation),
not up front.

## Model

For each pressure level $p$ and longitude window, Conservative Temperature and Absolute Salinity are fitted as

$$
X(p, D, t) = X_0(p, D)
  + \sum_{k=1}^{2} \left[ A_k(p, D) \cos\frac{2\pi k\,\mathrm{doy}}{365.25} + B_k(p, D) \sin\frac{2\pi k\,\mathrm{doy}}{365.25} \right]
  + \beta(p, D)\, \frac{\mathrm{year} - 2015}{10}
$$

- **One index D** for all terms and depths: dynamic height anomaly $D(p_\mathrm{surf}/p_\mathrm{ref})/g$ at the surface level
  $p_\mathrm{surf}$ relative to $p_\mathrm{ref}$, with constant $g$ (no $g$(lat); Sun & Watts 2001). $p_\mathrm{ref}$ is a level most core Argo profiles reach (~1900–2000 dbar, chosen from the data); never
  the deepest level of each profile, which would mix bottom depth into the index.
  *Test*: $p_\mathrm{surf}$ = 20 dbar vs $p_\mathrm{surf}$ below the winter mixed layer (500 dbar). If the surface index is
  contaminated by the seasonal steric cycle, a summer and a winter profile at the same front position get
  different D, and the fit shows spurious "seasonal" signal at 1000–2000 dbar; the deep-ocean harmonic
  amplitude is therefore the diagnostic for the index choice.
- **Joint fit.** X0, A_k, B_k and β are fitted together in one weighted least-squares problem, not as a static
  GEM first and harmonics on its residuals. With summer-biased sampling (ship CTDs, ice zone), a static fit
  first becomes summer-weighted and the residual fit cannot undo it. The joint fit equals the two-stage fit
  when sampling is uniform in season. The two-stage fit is kept as an option and compared in the validation.
- **Splines in D**: each coefficient is a cubic B-spline in D (equally spaced knots) with a second-difference
  penalty (P-splines). The harmonic and trend coefficients get stronger penalties (smoother in D) than X0.
  Linear in the data, so all levels are solved at once (one matrix, many right-hand sides).
- **Depth limit of the seasonal terms**: A_k, B_k are tapered to zero between 800 and 1200 dbar (cos²), and
  a ridge penalty shrinks them to zero where the data do not constrain them.
- **Trend**: a linear trend β(p, D) (upper Southern Ocean warming of ~0.1 °C/decade) so that the seasonal
  terms do not absorb changes in sampling over time. Products are evaluated at a given year (default 2015).
  *Test*: trend term vs restricting to the Argo era (2004 onwards).
- **Longitude**: fits in overlapping windows (40° full width, centres every 10°, cos² weights in longitude;
  60° for the deep part) and linear interpolation in longitude between window centres, so properties change
  smoothly. Needed for the zonal changes along the ACC, e.g. NADW entering in the Atlantic sector and being
  transformed into CDW downstream, and those found at 137–163°E (Southeast Indian Ridge, Macquarie Ridge).
  *Test*: window width (20°, 40°, 60°, circumpolar) by cross-validated misfit against longitude
  (`gem.width_test`).
- **Coverage**: no extrapolation in D. A (p, D, window) point is valid when enough profiles lie within half a
  knot spacing in D; the seasonal terms only where all four seasons are sampled. Coverage tables are part of
  the output.
- **Outliers**: one robust pass (5 × MAD per level) before the final fit.

## Domain: between two fronts

The GEM covers the ACC and the Subantarctic Zone: from the southern boundary of the ACC (SB, ADT −1.11 m,
Park et al. 2019, doi:10.1029/2019JC015024) to ADT 0.60 m, north of their NB (0.30 m) so that the VelaGEM
regional domain is covered (2026-12-18; NB–SB left 12–20% of it outside the table). North of it the water masses at
one D are too varied for a single-index GEM (largest misfits in the Agulhas, Brazil-Malvinas Confluence and
Tasman Sea in the first run, which went to 30°S); south of it sea ice degrades ADT. Until v0.1-dev the
domain was the hydrographic STF to SACCF.
Each front is one D value per longitude window (`sogem.fronts`), either from an ADT contour (converted with
the ADT -> D fit) or from a hydrographic criterion (Orsi et al. 1995; default STF: CT(100 dbar) = 11 °C,
SACCF: max CT below 500 dbar = 1.8 °C). The fit uses profiles within the fronts ± `pad` (0.1 m of D), so the
spline edges lie outside the product; `evaluate` and the products are NaN outside the fronts. The ADT → D
relation holds to both boundaries (manual, section 5).

## Index from SSH

$$
D = a\, \mathrm{ADT} + b + \sum_{k=1}^{2} \left[ c_k \cos\frac{2\pi k\,\mathrm{doy}}{365.25} + s_k \sin\frac{2\pi k\,\mathrm{doy}}{365.25} \right]
$$

per longitude window,

with ADT (DUACS L4, daily) interpolated to each profile's time and position. The seasonal terms remove the
seasonal steric (and manometric) cycle of ADT that would otherwise be read as front movement. Check: the
seasonal cycle of the steric height 0–p_ref from ADT -> D -> GEM against the profiles' own (validation 5).

Sea-ice zone: ADT is missing or degraded where `flag_ice` is set. The SSH-based product is masked there; the
lookup table itself (indexed by D) is valid wherever profiles cover it.

## Deep part

Below ~1000 dbar the GEM is static (+ trend): ship CTDs (CCHDO, WOD) and Deep Argo, same index, wider
longitude windows where data are sparse. Upper and deep parts are blended with cos² weights over
1000–1500 dbar; the validation checks for T/S steps and N² spikes across the blend.

Deep anchor: core Argo stops at ~2000 dbar, so below ~1950 dbar the number of profiles per (longitude, D)
drops from ~1800 to ~300 (ship CTDs, Deep Argo). That subsample has its own T/S at the same D, and fitting
absolute values gave a step at 2000 dbar (N² < 0 in 14% of the (longitude, D) columns at 2005 dbar in the
first full run). Below `deep_anchor` (= p_ref, which every profile reaches) the deep fit therefore uses
Y(p) − Y(anchor) per profile, and the GEM value at the anchor is added back: the deep profiles carry only
their shape below the anchor, the level at the anchor comes from all profiles.

## Data (v0.1)

- Core Argo (GDAC, AWS mirror; snapshot doi:10.17882/42182#139379): D/A mode, adjusted values, QC 1–2,
  primary sampling, JULD/POSITION QC 1/2/5/8.
- Ship CTDs: CCHDO (WOCE flags 2, 6) and WOD CTD (flag 0).
- Pressure grid: 2 dbar to 2000 dbar, 10 dbar below. Interpolation between good samples at most 100 dbar
  (Argo) or 20 dbar (ship CTD) apart; a profile is cut at its first wider gap.
- Duplicates across sources (2 km, 3 h) removed, keeping CCHDO > Argo > WOD.
- Not in v0.1: seal CTDs (MEOP, WOD APB), BGC Argo, bottle data, gliders. Seal profiles rarely reach p_ref,
  so they would need an ADT-based index; they are the obvious independent check of the winter mixed layer
  for a later version.

## Lookup table (product)

`processed/<version>/sogem_lut.nc`: CT and SA as `(term, longitude, D, pressure)` with
term = mean, cos1, sin1, cos2, sin2, trend; plus coverage, the ADT→D coefficients, the fronts of the domain
(front_D, front_adt) and metadata (data versions, Argo snapshot DOI, code version). Gridded fields from
daily ADT: `sogem.product.gem_from_adt` and step 04 (regions in params.yaml). Storing the harmonic coefficients instead of a day-of-year axis is
exact for every day and ~60× smaller; `sogem.gem.evaluate(lut, D, doy, lon, year)` returns CT, SA(p).

## Validation report

- Cross-validation leaving out whole floats/cruises and whole years: rms misfit by depth and month, static vs
  seasonal, and against longitude.
- Mixed-layer depth from the GEM vs the profiles' own MLD and vs de Boyer Montégut (2023) (av17).
- Seasonal steric height 0–p_ref at the profiles: observed, GEM at the observed D, GEM with D from ADT, and
  ADT itself, harmonics per longitude window with a fixed effect per 1° × 2° cell (so front movement and
  where profiles happen to be in each season do not alias into the seasonal cycle). At fixed D the GEM's
  steric height 0–p_ref only varies through the top $p_\mathrm{surf}$ dbar, so comparing the GEM per D bin with ADT
  (as first done) is not a test.
- Coverage tables (D × season × depth), the fronts per window (D, equivalent ADT, misclassified fraction).
- Longitude window width: cross-validated misfit per width and against longitude.
- Comparison with Swart et al. (2010), Fig. 5 (GoodHope sector, 0–30°E).

## Results so far and open items (v0.1-dev, December 2026)

- **Longitude windows** (domain SB to ADT 0.60, rebuilt 2026-12-18). Cross-validated CT rms, seasonal GEM (°C):

  | Window | 0–100 dbar | 100–500 dbar | 500–1500 dbar |
  |---|---|---|---|
  | 10° | 1.484 | 0.805 | 0.166 |
  | 20° | 1.474 | 0.803 | 0.167 |
  | 40° | 1.499 | 0.821 | 0.170 |
  | 360° (circumpolar) | 2.172 | 1.518 | 0.489 |

  A circumpolar GEM roughly triples the misfit at 500–1500 dbar, so longitude dependence is needed. 10° and
  20° are equal; the default is now 20° (`lon_width`). (The earlier STF–SACCF numbers, 1.29 °C at 20°, were for
  a smaller domain and are not comparable.)
- **Held-out March 2024**, circumpolar at 0.25°, GEM fitted to 2000–2023, compared with 1,411 independent
  profiles inside the domain (SB to ADT 0.60; rerun 2026-12-18):
  - CT: the seasonal GEM beats the static GEM at all depths. It beats WOA23 March from 100 dbar down,
    by 20–40% (e.g. 0.56 vs 0.82 °C at 300–500 dbar). At 50–100 dbar they are equal (1.19 vs 1.18 °C); in
    the top 50 dbar WOA23 is better (1.15 vs 1.40 °C).
  - SA: the seasonal GEM beats both at all depths.
- **Top 100 dbar.** The remaining misfit in the mixed layer is probably dominated by Ekman processes:
  wind-driven transport and mixing are not set by the front position, so a geostrophic index cannot carry
  them. *Next*: regress the GEM residuals at 0–100 dbar on wind stress and Ekman transport (ERA5 on av17)
  and on the SST anomaly, to see how much an extra surface term could explain.
- **Fronts.** The SACCF criterion is clean (≤ 2% misclassified). The STF criterion (11 °C at 100 dbar) is
  ambiguous at 110–150°E (up to 28%).
  - Sokolov & Rintoul (2009, Table 1; values in the manual, section 5) give SSH labels for SAF-N to SB.
    They are referenced to 1500 dbar, so they need converting to DUACS ADT or to D(20/1900).
  - Their table has no STF.
  - *Decided (2026-12-17)*: domain NB–SB as ADT contours (Park et al. 2019), which replaces the STF question.
    *Changed (2026-12-18)*: northern limit ADT 0.60 m instead of the NB, to cover the Subantarctic Zone of the
    VelaGEM regional domain.
    The linear ADT → D relation holds to both (residual bias ≤ 1 cm at the SB, rms 6.6 cm at the NB).
  - Rebuilt (02–03, 2026-12-17): 229,321 profiles in the domain (was 308,054). Cross-validated CT rms
    (seasonal, 40° windows) 1.10 / 0.67 / 0.135 °C at 0–100 / 100–500 / 500–1500 dbar (was 1.32 / 0.74 / 0.148
    over the larger STF–SACCF domain). On the same profiles the two tables agree; the misfit rises gradually
    towards both boundaries without a jump (manual, section 5), so the domain is not narrowed.
- **Barystatic sea level** (to do): the ADT → D residual drifts by −1.45 mm/yr because ADT includes the
  barystatic sea-level rise; remove it with GRACE as SatGEM-2 does (Wyatt et al. 2026; manual, section 7).

### Open items for the working group (December 2026)

- **Longitude windows: adaptive, anisotropic mapping (Meijers et al. 2011).** satGEM mapped CT and SA by
  Gaussian optimal interpolation on a 1/3° longitude × 0.01 dyn m grid, with length scales that grow with
  the data density until 150 profiles are included (at most 15° of longitude), and an anisotropy of 1° of
  longitude per 0.01 dyn m. This handles data sparsity better than one fixed window: narrow where Argo is
  dense, wide in sparse sectors (deep ocean, 0–60°E, the Pacific sector). Here: fixed 20° (upper) and 60°
  (deep) $\cos^2$ windows every 10°. To test: a window width per centre and depth set by a target effective
  number of profiles (sum of weights), compared by the cross-validation of step 03.
- **Seasonal method vs Swart et al. (2010).** Compare the seasonal GEM with the GoodHope seasonal GEM of
  Swart et al. (2010, Fig. 5): their method, the seasonal amplitude and phase per D and depth, and the
  held-out misfit in that sector. Step 03 already draws the seasonal CT anomaly at 0–30°E for this
  (`seasonal_0-30E.png`).
- **Northern limit.** SatGEM-2 stops at the 0.3 m steric SSH contour because one dynamic height maps to more
  than one T/S profile north of it; the default here (ADT 0.60 m) goes further north for VelaGEM. Check the
  held-out misfit between 0.30 and 0.60 m (`notebooks/wip/1.2_woce-sections.ipynb, work in progress`, per D bin).
- **Seasonal correction, Meijers et al. (2011) style**, as a baseline for the joint fit: one seasonal curve of
  the residuals per level to 300 dbar, the same for all D (their method, after Watts et al. 2001).
- **Circumpolar product with velocities.** The main product makes the SOFE and GoodHope regions only; add a
  circumpolar region (0.25°) with velocities to `product.run_regions` (about 15 GB per month with velocities).
