# Southern Ocean GEM: manual

This manual describes the theory behind the Southern Ocean GEM, how the pipeline builds it, and the functions
in the `sogem` package. Design decisions and the tests behind them are in
[time-varying-gem.md](time-varying-gem.md); the validation of a version is in
`<datadir>/processed/<version>/validation/report.md`.

Contents
1. [What a GEM is](#1-what-a-gem-is)
2. [The index](#2-the-index-dynamic-height-d)
3. [The time-varying GEM](#3-the-time-varying-gem)
4. [Longitude dependence](#4-longitude-dependence)
5. [Domain: between two fronts](#5-domain-between-two-fronts)
6. [Deep ocean](#6-deep-ocean)
7. [From SSH to the index](#7-from-ssh-to-the-index)
8. [Reconstructing CT and SA from SSH](#8-reconstructing-ct-and-sa-from-ssh)
9. [Validation](#9-validation)
10. [Pipeline](#10-pipeline)
11. [Function reference](#11-function-reference)
12. [Code organisation: oceanpy and sogem](#12-code-organisation-oceanpy-and-sogem)
13. [References](#13-references)

---

## 1. What a GEM is

In the Antarctic Circumpolar Current (ACC) the vertical structure of temperature and salinity is, to first
order, set by the position of a profile relative to the fronts: water at the same position in the front
system has the same profile, wherever it is along the current. This follows from the approximately
equivalent-barotropic structure of the ACC (Killworth 1992; Phillips & Bindoff 2014), which makes
temperature and salinity anomalies coherent through the water column (Sun & Watts 2001; Watts et al. 2001).
A gravest empirical mode (GEM) uses this. It
expresses Conservative Temperature CT and Absolute Salinity SA at each pressure as a function of a single
index that measures that position, the baroclinic stream function or dynamic height:

$$
\mathrm{CT}(p) = F_\mathrm{CT}(p, D), \qquad \mathrm{SA}(p) = F_\mathrm{SA}(p, D)
$$

$F$ is fitted to historical profiles (Meinen & Watts 2000; Sun & Watts 2001; Swart et al. 2010; Meijers et al. 2011). Because D is
closely related to sea surface height, the GEM turns daily satellite altimetry into daily 3-D CT and SA fields.
Circumpolar examples are the satGEM of Meijers et al. (2011), weekly fields for 1992–2006, and its successor
SatGEM-2 (Wyatt et al. 2026), daily full-depth temperature, salinity and density fields for 1993–2023, used to
analyse trends and variability of the Southern Ocean water masses.

This repository extends the classic, static GEM in three ways:

- **time of year**: the upper ocean has a seasonal cycle (mixed layer, seasonal thermocline) that one static
  profile per D cannot have (section 3);
- **longitude**: the water masses at one D change along the ACC (section 4);
- **domain**: the GEM is only used where a single index is a good description, between the southern boundary
  of the ACC (SB) and the ADT 0.60 m contour north of the ACC (section 5).

## 2. The index: dynamic height D

The index is the dynamic height anomaly at the surface level $p_\mathrm{surf}$ relative to the reference level
$p_\mathrm{ref}$, divided by a constant $g$ (Sun & Watts 2001; Swart et al. 2010; Meijers et al. 2011):

$$
D = D(p_\mathrm{surf}/p_\mathrm{ref}) = \frac{1}{g} \int_{p_\mathrm{surf}}^{p_\mathrm{ref}} \delta(\mathrm{SA}, \mathrm{CT}, p)\, \mathrm{d}p
$$

with $\delta$ the specific volume anomaly relative to the standard ocean (TEOS-10: IOC et al. 2010; computed with
`gsw.specvol_anom_standard`, McDougall & Barker 2011), and $g = 9.81\ \mathrm{m\,s^{-2}}$ a **constant**. $D$ is in
metres (dynamic height anomaly divided by $g$). Using $g(\text{latitude})$ would add spurious structure to $D$ (and,
through the GEM, to buoyancy).

- $p_\mathrm{ref}$ = 1900 dbar: a common level that nearly all core Argo profiles reach. A profile's own deepest level is
  never used as reference, as that would mix bottom depth into the index. Only profiles reaching $p_\mathrm{ref}$ are
  used to build the GEM.
- $p_\mathrm{surf}$ = 20 dbar (`gem.p_surf`; profiles must start at or above it, `collect.p_surf`). D(20/1900)
  follows sea level closely, but it includes the seasonal steric cycle of the upper ocean: a summer and a winter
  profile at the same front position have slightly different $D$. The validation compares it with D(500/1900),
  which is free of the seasonal cycle but follows sea level less well (section 9). Meijers et al. (2011) used
  D(100/2000) for the same reason, to reduce the influence of the seasonal thermocline; SatGEM-2 (Wyatt et al.
  2026) uses D(0/2000) with profiles reaching 2000 dbar.

**Relation to the velocities.** $D$ is one value of the dynamic height anomaly profile

$$
\Delta D(p;\, p_\mathrm{ref}) = \int_{p}^{p_\mathrm{ref}} \delta(\mathrm{SA}, \mathrm{CT}, p')\, \mathrm{d}p'
$$

(`gsw.geo_strf_dyn_height`, in m² s⁻²): $D = \Delta D(p_\mathrm{surf};\, p_\mathrm{ref})/g$. The geostrophic and
gradient-wind velocities of the GEM fields (section 8; oceanpy `GeostrophicVelocity`, `GradientWindVelocity`) use the
same quantity with the reference at the surface, $p_\mathrm{ref} = 0$, so that $\Delta D(p;\, 0)$ is integrated
downwards from the sea surface. Its horizontal gradient gives the baroclinic shear relative to the surface,
which is added to the surface geostrophic velocity from ADT; the gradient-wind velocity corrects the
geostrophic velocity for the curvature of the flow (Holton 2004). This follows Meijers et al. (2011, their Eq. 5, after Pond & Pickard 1983) and Meijer et al. (2022, 2025);
the regional SatGEM-2 is also in gradient-wind balance (Wyatt et al. 2025). The index is therefore labelled
$p_\mathrm{surf}$ (the level at which it is evaluated) and $p_\mathrm{ref}$ (the level it is relative to), the same
names as in the velocity calculation and in VelaGEM.

## 3. The time-varying GEM

For each longitude window (section 4) and each pressure level $p$, CT and SA (written $X$) are modelled as the
classic, static GEM $X_0$ (Sun & Watts 2001) plus two time-varying components: a seasonal (monthly) component,
annual and semi-annual harmonics of the day of year, and a climatological (yearly) component, in v0.1 a linear
trend (design and open items: `docs/time-varying-gem.md`):

$$
X(p; D, t) = X_0(p, D)
  + \sum_{k=1}^{2} \left[ A_k(p, D) \cos\frac{2\pi k\,\mathrm{doy}}{365.25} + B_k(p, D) \sin\frac{2\pi k\,\mathrm{doy}}{365.25} \right]
  + \beta(p, D)\, \frac{\mathrm{year} - 2015}{10}
$$

- $X_0$ is the annual-mean GEM, $A_1, B_1$ the annual and $A_2, B_2$ the semi-annual cycle, and $\beta$ a linear trend per decade.
  The trend term keeps changes in sampling over time (more Argo after 2005) and upper-ocean warming from being
  absorbed into the mean or the seasonal terms. SatGEM-2 keeps a static GEM, but its residuals at fixed $D$
  have significant trends ("water-mass change"), about 35% of the total CT trend for 1993–2023, largest in
  the top 500 dbar in the SAMW and AAIW layers, with about 0.04 °C per decade below 1000 dbar (Wyatt et al.
  2026, their section 4.1 and Fig. 4). That is the part $\beta$ represents here. A linear trend is the simplest
  form of it; a GEM that varies from year to year (a yearly climate GEM) is an open item
  (`docs/time-varying-gem.md`).
- **Splines in D.** Each coefficient is a cubic B-spline in D with equally spaced knots (30 segments over
  the D range):
  $X_0(p, D) = \sum_j c_j(p)\, \mathcal{B}_j(D)$. The model is linear in the coefficients $c$, so the fit is weighted
  least squares.
- **Penalties (P-splines, Eilers & Marx 1996).** A second-difference penalty $\lambda \lVert \Delta^2 c \rVert^2$ per term makes each
  coefficient smooth in $D$ ($\lambda_\mathrm{mean} = 10^{-4}$, $\lambda_\mathrm{harmonic} = 10^{-3}$, $\lambda_\mathrm{trend} = 10^{-2}$).
  A ridge penalty $r \lVert c \rVert^2$ ($r = 10^{-3}$) on the harmonic and trend terms shrinks them to zero where the data do not constrain them,
  for example a D range sampled in one season only. Without it the seasonal terms can blow up there.
- **Joint fit.** The mean, harmonics and trend are fitted together, in one least-squares problem. If the
  static GEM were fitted first and the harmonics fitted to its residuals, summer-biased sampling (ships,
  ice zone) would make the static GEM summer-weighted, and the residual fit could not undo that. The
  joint fit is the same as the two-stage fit when sampling is uniform in season. The two-stage version
  is kept (`method='residual'`) and compared in the validation. Meijers et al. (2011) handled the summer bias
  differently: they subsampled to an equal number of profiles per month, and after the fit removed one
  seasonal curve of the monthly-mean residuals per level down to 300 dbar (Butterworth-filtered; the method of
  Watts et al. 2001), the same for all $D$ and longitudes. They found no improvement from making that seasonal
  curve depend on dynamic height or latitude. Here the seasonal terms are a function of $D$ and longitude
  window, fitted jointly with the mean. SatGEM-2 (Wyatt et al. 2026) has no seasonal terms.
- **All levels at once.** The design matrix depends only on (D, doy, year) of each profile, so CT and SA at all
  levels are right-hand sides of the same normal equations; columns with the same set of missing profiles are
  solved together.
- **Taper.** The harmonic terms are multiplied by a $\cos^2$ taper from 1 at 800 dbar to 0 at 1200 dbar: below the
  seasonal thermocline any fitted seasonal signal is aliasing (for example of the seasonal cycle in D itself).
- **Coverage.** A (window, D, p) point of the lookup table is valid if at least `min_cov` (weighted) profiles lie
  within one knot spacing in D; the seasonal terms only where each season (DJF, MAM, JJA, SON) has
  `min_cov_season`. There is no extrapolation in D.
- **Outliers.** After a first fit, profiles with more than 5% of their levels beyond $5 \times$ MAD of the residuals are
  removed and the fit is repeated.

The result is a **lookup table** of coefficients, not of profiles: CT and SA as (term, longitude, D, pressure).
Evaluating it for any day and year is exact and cheap (section 8).

## 4. Longitude dependence

The water masses at one D change along the ACC. For example, North Atlantic Deep Water enters the ACC in the
Atlantic sector and is mixed and transformed into Circumpolar Deep Water downstream. The ridges (Southwest
Indian Ridge, Kerguelen Plateau, Southeast Indian Ridge, Macquarie Ridge) steer the fronts and change the
profiles at one D. The GEM is therefore fitted in overlapping longitude windows:

- window centres every `lon_step` = 10°;
- profile weights $w = \cos^2(\pi\, \Delta\lambda / W)$ for $|\Delta\lambda| < W/2$, where $\Delta\lambda$ is the longitude
  distance to the centre and $W$ the full window width (`lon_width` = 20° in the upper ocean, `lon_width_deep` = 60° in the deep ocean,
  where data are sparser); $W = 360°$ gives one circumpolar GEM. `lon_width` also sets the windows of the
  ADT → D fit (section 7) and of the hydrographic front split;
- between centres, the lookup table is interpolated linearly in longitude.

The window width trades zonal resolution against noise. It is chosen by cross-validation (section 9:
`gem.width_test`, widths 10°, 20°, 40° and 360°). With the domain SB to ADT 0.60 m, the cross-validated CT
rms at 0–100 / 100–500 / 500–1500 dbar is 1.48 / 0.81 / 0.166 °C for 10°, 1.47 / 0.80 / 0.167 °C for 20°,
1.50 / 0.82 / 0.170 °C for 40° (60°: 1.53 / 0.84 / 0.175 °C in an earlier test) and 2.17 / 1.52 / 0.49 °C
for one circumpolar GEM. 10° gains nothing over 20°, so `lon_width` = 20° since 2026-12-18 (was 40°).

Meijers et al. (2011) resolved longitude differently: they mapped CT and SA by Gaussian optimal interpolation
onto a grid of 1/3° longitude × 0.01 dyn m of D(100/2000), separately at each grid point and depth. The length
scales grew with the data density until 150 profiles were included or a maximum longitudinal scale of 15° was
reached, and were strongly anisotropic (1° of longitude per 0.01 dyn m), because the covariance is much longer
along the current than across it. The windows here have a fixed width instead (the $\cos^2$ weight falls to
one half at ±5° for $W$ = 20°), and the smoothing in $D$ comes from the P-spline penalty (section 3).

SatGEM-2 (Wyatt et al. 2026, their section 3.1) is closest to the windows used here: a static GEM at every
degree of longitude from the profiles within a 10° window (±5°, uniform weight) above 2000 dbar and a 30°
window below, a spline in dynamic height per pressure level with a 50 dbar running mean in pressure, and
after mapping to SSH a 1–2–1 running mean over adjacent longitudes. A 20° $\cos^2$ window has the same
full width at half weight (10°) but tapers smoothly, so no extra smoothing in longitude is needed.

## 5. Domain: between two fronts

North of the ACC, subtropical and boundary-current waters (Agulhas, Brazil-Malvinas Confluence, East
Australian Current) are too varied at one D for a single-index GEM. Near Antarctica, sea ice degrades the SSH
and ADT rises again in the subpolar gyres. The GEM is therefore built and used between two fronts.
(Meijers et al. 2011 removed the ambiguity in the north by excluding profiles north of the Subtropical Front,
with the Belkin & Gordon 1996 criterion: temperature > 12 °C and salinity > 35 at 200 dbar. SatGEM-2,
Wyatt et al. 2026, is used south of the mean 0.3 m steric SSH contour, between the SAF and STF, because north
of it one dynamic height no longer maps to one T/S profile and the GEM residuals grow sharply; in the south
it stops at the maximum sea-ice extent.) The
default is the southern boundary of the ACC (SB, ADT −1.11 m) in the south and ADT 0.60 m in the north. The
northern limit lies north of the ACC's northern boundary (NB, 0.30 m), so the GEM also covers the
Subantarctic Zone up to about the Subtropical Front: with the NB as the limit, 12–20% of the VelaGEM regional
domain south of Tasmania (52–82% north of 50°S) fell outside the table. That domain reaches ADT 0.64–0.71 m
(99th percentile); with the pad (below) the table reaches about ADT 0.74 m.

Because the GEM is indexed by D, a front is one value of D per longitude window (`front_D`). Two ways to get
it (`gem.domain.method`, each with its own block of fronts in `params.yaml`):

- `adt` (default): the front is a contour of absolute dynamic topography (ADT), and $D_\mathrm{front} = a\, \mathrm{ADT}_\mathrm{front} + b$
  with the annual-mean part of the ADT → D fit of the window (section 7). Reference contours from
  Park et al. (2019), Figure 1, drawn on the (beta) CNES-CLS18 mean dynamic topography. The DUACS DT2024 ADT
  used here (`vNov2024`) is probably referenced to its successor CNES-CLS22 (CMEMS MDT quality document
  CMEMS-SL-SQO-008-063-066-067-070, issue 4.0: the main changes are in the Arctic). Check: the mean DT2024
  ADT over the MDT reference period 1993–2012 (1st and 15th of each month), sampled along the Park & Durand
  (2019) lines, matches the contour values within 1.3 cm (last column; spread along each line 1.5–2 cm, no
  sector off by more than 3 cm), so the values apply to our ADT as they are:

  | Front | MDT contour (m) | DT2024 mean ADT along the line (median, m) |
  |---|---|---|
  | NB (northern boundary of the ACC) | 0.30 (default domain north: 0.60) | 0.29 |
  | SAF | −0.10 | −0.11 |
  | PF | −0.58 | −0.59 |
  | SACCF | −1.00 | −1.01 |
  | SB (southern boundary of the ACC) | −1.11 (domain south) | −1.12 |

  Their front positions (mean lines, Park & Durand 2019, SEANOE) are in `<datadir>/raw/park-durand-2019/62985.nc` (shared copy, with a README).
- `hydrography`: the front is a criterion evaluated on each profile (Orsi et al. 1995). The criteria are
  always computed and stored per profile (`crit_north`, `crit_south` in `gem_index.nc`) for comparison:

  | Front | Criterion |
  |---|---|
  | STF | CT at 100 dbar = 11 °C |
  | SACCF | maximum CT below 500 dbar = 1.8 °C |

  D_front is the D that best separates the profiles on either side of the criterion: it gives the fewest
  profiles on the wrong side, weighted by the window. The misclassified fraction is reported per window.

Either way, the equivalent ADT contour is stored as well (`front_adt`), so the two can be compared.

**Hydrographic fronts as ADT, and the ADT → D relation at the boundaries (v0.1-dev profiles).**
- The hydrographic STF (11 °C at 100 dbar) lies at ADT 0.23–0.62 m (median 0.42): close to NB (0.30 m) in the
  Atlantic and Indian sectors, 0.2–0.3 m north of it in the Pacific.
- The hydrographic SACCF (1.8 °C) lies at ADT −1.18 to −1.03 m (median −1.13), close to the Park et al. SB
  (−1.11 m), 3–15 cm south of their SACCF (−1.00 m).
- Test of the linear ADT → D map near the boundaries: fit $D = a\, \mathrm{ADT} + b$ + seasonal terms per 40° window to the
  profiles with ADT −0.9 to 0.1 m, then bin the residuals of all profiles by ADT. Inside the domain the rms is
  3.5–5 cm with no bias. Towards the SB the bias grows slowly (+1 cm at −1.1 m, +2–3 cm at −1.2 to −1.3 m,
  +6 cm at −1.4 m) and the local slope dD/dADT falls from 0.7 to 0.6 at −1.25 m and 0.24 at −1.45 m: the
  relation holds to the SB and degrades south of about −1.2 m. Near the NB the rms rises to 6.6 cm at
  0.30–0.40 m and the local slope steepens from 0.7 to 0.9 north of 0.35 m (subtropical waters). Both
  boundaries therefore sit where the single linear relation still holds; a narrower domain is not needed
  for the index.
- GEM misfit near the boundaries (rebuild with NB–SB, v0.1-dev; in-sample, the NB–SB and the former
  STF–SACCF tables evaluated on the same profiles, binned by ADT): the two tables agree inside the ACC. The CT
  rms rises gradually towards the south (0–100 dbar: 0.60 °C at −1.0 m, 0.70 °C at −1.3 m; 100–500 dbar:
  0.33 → 0.48 °C; 500–1500 dbar: 0.07 → 0.13 °C) and towards the north (0–100 dbar: 0.7 °C at −0.4 m,
  1.6 °C at 0.2–0.3 m), with no jump at the SB or the NB. Between the NB and the former STF (ADT 0.4–0.6 m,
  mostly Pacific) the STF–SACCF table fitted as well as just south of the NB (0–100 dbar 1.6 °C,
  100–500 dbar 0.73–0.79 °C); the NB is a conservative northern limit.
- Northern limit ADT 0.60 m (rebuild 2026-12-18): 383,375 profiles in the domain (SB to ADT 0.60 ± pad);
  front D 1.90–2.01 m; table D 0.53–2.12 m, i.e. up to ADT 0.78–0.93 m (0.79–0.80 m at 130–160°E). The
  VelaGEM regional domain (2018, 2025) lies within the table except ≤ 0.2% of points. Cross-validated CT rms
  (seasonal, 40°) 1.50 / 0.82 / 0.170 °C at 0–100 / 100–500 / 500–1500 dbar over this larger domain, which now
  includes subtropical water north of the STF in the Atlantic and Indian sectors.
- Top of the table (pad, D above the northern front): D recomputed from the table's CT, SA stays monotonic in
  D, but falls up to 5 cm short of D in the top bins at 130–140°E, and σ2 at 2000–3000 dbar stops decreasing
  with D and rises again by 0.01–0.04 kg m⁻³ (fold-back) there. These bins rest on few profiles. Diagnostics
  that need deep density to vary monotonically with D (e.g. a deep-layer model forced by it) should mask
  them (`evaluate(..., domain=True)`) or trim them.

**Sokolov & Rintoul (2009), Table 1.** Each ACC front branch is defined there as a single SSH value, with
matching temperature criteria from Argo and the WOCE climatology. Their SSH labels are referenced to
1500 dbar, so they are not DUACS ADT values: a datum offset is needed, or a conversion to our index via
D(0/1500) at the profiles. Table 1 starts at SAF-N, so it has no STF; the northern limit needs another
definition. The rows relevant to the domain:

| Front | Indicator | Argo (°C) | WOCE (°C) | SSH (m, ref. 1500 dbar) |
|---|---|---|---|---|
| SAF-N | θ at 400 dbar | 6.06 ± 0.79 | 6.32 ± 0.71 | 1.44 ± 0.02 |
| PF-N | θ at 200 dbar | 1.98 ± 0.14 | 1.99 ± 0.23 | 0.90 ± 0.01 |
| SACCF-N | θ in θ_max | 1.93 ± 0.16 | 1.87 ± 0.12 | 0.64 ± 0.02 |
| SACCF-S | θ in θ_max | 1.59 ± 0.28 | 1.59 ± 0.19 | 0.57 ± 0.01 |
| SB | θ in θ_min | 0.95 ± 0.29 | 1.11 ± 0.09 | 0.51 ± 0.01 |

(± one standard deviation of the circumpolar variation. The full table also has SAF-M, SAF-S, PF-M and
PF-S.)

The SACCF criterion used here (θ_max below 500 dbar = 1.8 °C, after Orsi et al. 1995) lies between their
SACCF-N (1.93 °C) and SACCF-S (1.59 °C).

Profiles with D between the fronts ± `pad` (0.1 m) are used in the fit, so the spline edges lie outside the
domain. `evaluate` and the products return NaN outside the fronts (interpolated to the longitude of each
point).

On a map, the D test alone is not enough. South of the SACCF, ADT, and with it D from ADT, rises again
towards the Antarctic margin in the Weddell and Ross gyres and off East Antarctica, so those points would
pass the test. Products therefore also apply a geographic rule per day and meridian
(`fronts.domain_columns`, `product.domain_run` = 2°):
- going south, the domain ends at the first stretch of 2° latitude where D stays below the southern front (SB);
- going north, it ends at the first stretch where D stays above the northern front (ADT 0.60 m).

Eddies smaller than 2° do not cut the domain.

Near the top of the table, D wanders around the northern front value. On a single meridian the 2° stretch can
then be broken, and the domain would run on to the coast as a thin stripe; in March 2024 this happened on
5–28 meridians per day south of Australia and New Zealand. The cut latitudes are therefore a running median
over 2° of longitude (`lon_run`; wrapping round on a circumpolar grid). This removes the stripes and changes
the domain area by less than 0.4%.

## 6. Deep ocean

Below the seasonal layer the GEM is static (mean + trend):

- **Upper and deep fits.** The upper (seasonal) GEM is fitted to 0–1500 dbar. The deep (static) GEM is fitted
  from 1000 dbar to the bottom, with wider windows (60°; SatGEM-2 uses 30° below 2000 dbar, Wyatt et al.
  2026). The two are blended with cos² weights over 1000–1500 dbar.
- **Deep anchor.** Core Argo stops at about 2000 dbar. Below it, only ship CTDs and Deep Argo remain, about a
  sixth of the profiles at 1900 dbar. That subsample has its own T/S at the same D. Fitting absolute values
  gives a step at about 2000 dbar, with negative $N^2$ in 14% of the (window, D) columns in the first run.
  Below the anchor level $p_a$ = 1900 dbar (`deep_anchor`) the deep fit therefore uses each profile's
  difference from its own value at $p_a$, and adds back the GEM at $p_a$:

  $$
  X(p > p_a) = X_\mathrm{GEM}(p_a) + \big[ X(p) - X(p_a) \big]_\mathrm{GEM}
  $$

  The deep profiles then only set the shape below $p_a$; the level at $p_a$ comes from all profiles.
- **Deep fill.** Even with 60° windows, some sectors have too few deep profiles below about 2000 dbar
  (0–60°E and 120°W in v0.1). Below the deepest valid level $p_k$ of a (window, $D$) column, the table is
  continued with the shape of a circumpolar deep fit:

  $$
  X(p > p_k) = X_\mathrm{circ}(p) - X_\mathrm{circ}(p_k) + X_\mathrm{win}(p_k)
  $$

  The variable `deep_filled` marks these points. Switch: `gem.deep_fill` (true/false).
- **Top fill.** Most profiles start a few dbar below the surface, so levels above 10 dbar are filled upwards
  from the shallowest valid level (the top is mixed). Switch: `gem.fill_top` (pressure in dbar, or null for
  no fill).

The table reaches 2000 dbar everywhere in the domain. Without the deep fill, half of the (window, D) columns
reach 4000 dbar. Products are NaN below the seafloor (section 8).

## 7. From SSH to the index

At each profile, DUACS L4 ADT (Taburet et al. 2019) is interpolated bilinearly in space and linearly in time
(fields are valid at 00 UTC). Per longitude window, with the same windows as the GEM, $D$ is a linear function of
ADT, as in earlier altimetry-based GEMs (Sun & Watts 2001; Swart et al. 2010; Meijers et al. 2011; Meijer et al. 2022), plus
seasonal terms:

$$
D = a\, \mathrm{ADT} + b + \sum_{k=1}^{2} \left[ c_k \cos\frac{2\pi k\,\mathrm{doy}}{365.25} + s_k \sin\frac{2\pi k\,\mathrm{doy}}{365.25} \right]
$$

- **Linear in ADT.** This is a weighted linear least-squares fit, with weights from the window. It is
  fitted inside the domain only. Over the whole latitude range, the median $r^2$ is 0.99 and the rms 4 cm.
  Meijers et al. (2011) used one regression for the whole domain, of the in situ steric anomaly of
  D(100/2000) on the altimetric SSH anomaly (slope 0.518, $r$ = 0.68), added to a mean dynamic height from the
  CARS climatology; they found no significant change of the relation by region or latitude. Here $a$ and $b$
  are fitted against ADT itself, per window, with seasonal terms.
- **Seasonal terms.** They remove the seasonal cycle of ADT that is not in D(20/1900), so that it is not
  read as front movement. That cycle has three parts:
  - the steric cycle of the top 20 dbar;
  - the steric cycle below $p_\mathrm{ref}$;
  - the manometric (bottom-pressure) cycle.
- **Ice.** Profiles under DUACS `flag_ice` are left out of this fit.
- **Barystatic sea level (to do).** ADT includes the rise of sea level from mass added to the ocean (mostly
  land ice), which is not in dynamic height. The fit has no time term, and its residual
  $D_\mathrm{obs} - D(\mathrm{ADT})$ drifts by −1.45 mm/yr (v0.1-dev, 2000–2026: +1.3 cm before 2014, −1.4 cm in
  2026), so $D$ from ADT is biased high late in the record and the fronts are placed too far south. SatGEM-2
  uses steric SSH instead, ADT minus the barystatic anomaly from GRACE/GRACE-FO mascons (Wyatt et al. 2026,
  their section 2.3), which shifts SSH contours 2–3 times less than total SSH. A test with the CSR RL06.3
  mascons (Save et al. 2016) removed the drift here (residual trend −0.07 mm/yr, rms 4.24 → 4.16 cm); it is
  not yet part of the pipeline (task in issue #2).

The coefficients are stored in the lookup table (`adt_coef`, with `adt_r2` and `adt_rms`).

## 8. Reconstructing CT and SA from SSH

For a point (longitude $\lambda$, latitude $\varphi$) on day $t$:

1. $D = a\, \mathrm{ADT} + b$ + seasonal terms, with the coefficients interpolated linearly in longitude.
2. NaN if D is outside the fronts (or the table's D range), or under `flag_ice`. Pressures below the
   seafloor are NaN: GEBCO 2024 (GEBCO Compilation Group 2024), mean depth per 0.125° cell, converted to pressure with `gsw.p_from_z`.
3. $\mathrm{CT}(p), \mathrm{SA}(p) = \sum_\mathrm{term} f_\mathrm{term}(\mathrm{doy}, \mathrm{year})\, X_\mathrm{term}(\lambda, D, p)$, where
   $f$ is 1 for the mean term, $\cos$ and $\sin$ for the harmonics, and $(\mathrm{year} - 2015)/10$ for the
   trend. The table is interpolated linearly in $\lambda$ and $D$.

`sogem.gem.evaluate` does step 3 for any set of points. `sogem.product.gem_from_adt` does all three on an ADT
field. Step 04 writes regional products from the daily DUACS fields.

**Velocities** (`sogem.product.velocities`, `product.velocities` in `params.yaml`). As in Meijers et al. (2011,
their Eq. 5) and VelaGEM (Meijer et al. 2022, 2025), the absolute geostrophic velocity at each level is the
surface geostrophic velocity from ADT ($\eta$) plus the baroclinic shear of the GEM fields relative to the
surface. With the dynamic height anomaly referenced to the surface, $\Delta D(p;\,0)$ (section 2; oceanpy
`dyn_hght_anomaly` with `p_ref=0`, i.e. `gsw.geo_strf_dyn_height`), the geopotential stream function is

$$
\Phi(p) = g\,\eta + \Delta D(p;\,0), \qquad
u_g = -\frac{1}{f}\frac{\partial \Phi}{\partial y}, \qquad v_g = \frac{1}{f}\frac{\partial \Phi}{\partial x}
$$

with $f$ the Coriolis parameter and the gradients on the WGS84 ellipsoid (oceanpy `Grid`, `GeostrophicVelocity`
in combined mode; Pond & Pickard 1983). The gradient-wind velocity corrects the geostrophic speed $V_g$ for the
curvature $\kappa$ of the streamlines (Holton 2004), along the same direction:

$$
V_{gw} = \frac{2\,V_g}{1 + \sqrt{1 + 4\,V_g\,\kappa / f}}
$$

the regular root of $\kappa V^2 + f V = f V_g$, equal to $V_g$ where $\kappa = 0$ and set to $V_g$ where the
root is not real (very tight anticyclones; oceanpy `GradientWindVelocity`). The products hold `ug`, `vg`
(geostrophic) and `ugw`, `vgw` (gradient wind), NaN where CT is NaN. Velocities need wet neighbours for the
gradients, so cells next to the seafloor and the domain edge are NaN (at 4000 dbar about 30% of the wet points in
the SOFE region). The region edges use one-sided differences; a circumpolar grid (360° of longitude) is padded
periodically, so the velocities are continuous across 180°. `velocities(ds, pressure=[...])` returns only some
levels (ΔD still integrates the full column), which keeps a circumpolar day at 0.25° to about 7 GB of memory.
To do: a circumpolar region with velocities in the main product (`product.run_regions`); so far only the
notebook computes them, from the held-out March 2024 fields. The `circumpolar` region in `params.yaml` is set up
for it: 0.25°, 96 levels (20 dbar to 500, 50 dbar to 2000, 100 dbar to 6000, instead of 281) and 8 days in
parallel. `gsw.geo_strf_dyn_height` interpolates each column to 1 dbar before integrating, so the coarse levels
change the velocities by at most 3 mm/s (SOFE, 2024-03-10, at 200, 1000 and 2500 dbar).
Work in progress (notebook not yet published): the Rossby number of the curvature correction,
$Ro \sim |\mathbf{u}_{gw} - \mathbf{u}_g| / |\mathbf{u}_{gw}|$ (Meijer et al. 2022), and the horizontal divergence of the
gradient-wind velocity (oceanpy `Grid.divergence`) are largest in the meanders, $|Ro| \sim 0.1$ near the
surface (95th percentile 0.09 at 100 dbar, 0.04 at 1000 dbar). The divergence has grid-scale noise across the jets
(open question: smoothing, `product.velocity_smooth`).

## 9. Validation

`scripts/03_validate-gem.py` writes `validation/report.md` with:

1. **Coverage:**
   - profiles per D bin, season and depth reached;
   - the fronts per window: D, the equivalent ADT contour, and the fraction of profiles on the wrong side.
2. **Index test, D(20/1900) vs D(500/1900):**
   - how well each index follows ADT;
   - the annual CT amplitude at 1000–1500 dbar fitted without taper. Spurious seasonal signal at depth means
     the index is seasonally contaminated.
3. **Cross-validation.** Whole floats or cruises, or whole years, are left out (5 folds), and the held-out
   profiles are predicted from their own D, day and year. The report gives the rms misfit by depth, by
   month and against longitude for:
   - the static GEM;
   - the seasonal GEM (joint and two-stage, with and without trend);
   - each longitude window width.
4. **Mixed-layer depth.** The threshold is 0.03 kg m⁻³ from 10 dbar (de Boyer Montégut et al. 2004). The MLD of
   the held-out GEM predictions is compared with the profiles' own MLD and with the de Boyer Montégut (2023)
   climatology.
5. **Seasonal steric height 0–p_ref:**
   - observed, at the profiles;
   - GEM at the observed D;
   - GEM with D from ADT;
   - ADT.

   These are compared as annual harmonics per window, with a fixed effect per 1° × 2° cell, so that front
   movement and where the profiles happen to be in each season do not alias into the seasonal cycle.
6. **Upper/deep blend:** N² spikes and T/S steps across 1000–1500 dbar.
7. **Seasonal CT anomaly in the GoodHope sector** (15°E), for comparison with Swart et al. (2010), Fig. 5.

## 10. Pipeline

Run on NCI gadi; settings in `scripts/params.yaml`; submit with `bash submit.sh <steps>` (see the
[README](https://github.com/southern-ocean-dynamics/southern-ocean-gem#readme)). Personal settings (NCI
`project`, default `$PROJECT`; `venv`) go in `scripts/params.local.yaml`, which is not in git and is merged
over `params.yaml` and over every other parameter file (`scripts/config.py`). `python3 config.py dump`
shows the merged parameters; each job stores that copy next to its logs.

| Step | Script | Does |
|---|---|---|
| 00 | `00_download-data.py` | downloads Argo (GDAC), CCHDO, WOD CTD and the latest DUACS ADT; ADT for 1993–2023 and GEBCO are read in place from av17 |
| 01 | `01_collect-profiles.py` | QC, CT/SA (TEOS-10), 2 dbar grid to 2000 dbar (10 dbar below), gap rules, duplicates → `profiles.nc` |
| 02 | `02_build-gem.py` | index D, ADT at the profiles, fronts and domain, ADT → D fit, upper seasonal + deep static GEM, blend → `sogem_lut.nc` |
| 03 | `03_validate-gem.py` | validation report (section 9) |
| 04 | `04_product.py` | daily CT, SA, D and the velocities ug, vg, ugw, vgw from ADT for the regions in `params.yaml` (`product.regions`, `run_regions`, `velocities`; a region can override the product options, e.g. `stride`, `pressure`, `n_jobs`) → `products/<region>/sogem_<region>_<YYYY-MM>.nc` |
| 05 | `05_evaluate-product.py` | a product month against the profiles of that month (GEM seasonal, GEM static, WOA23), circumpolar maps, ship sections → `products/<region>/evaluation_<month>/report.md`; also `mean_<month>.nc` (monthly mean CT, SA, D, ADT, MLD and the domain fronts) and `profiles_<month>.nc` (rms misfit per profile, model and pressure bin, and observed and modelled CT, SA per level) for notebooks |

Step 04 for a single region and period:

    python3 04_product.py --bbox 135 165 -60 -45 --name sofe --start 2024-01-01 --end 2024-03-31

**Other parameter files.** A parameter file can name another one as `base` and list only what changes.
For example, `params_holdout-2024.yaml` fits the GEM to 2000–2023 only, under its own version name,
reusing the profiles of `v0.1-dev` (`profiles_from`). It reconstructs March 2024 circumpolar at 0.25°,
so the 2024 Argo and ship profiles are an independent test:

    SOGEM_PARAMS=$PWD/params_holdout-2024.yaml bash submit.sh "02 04 05"

The job keeps a flattened copy of the parameters (`python3 config.py dump`).

`params_holdout-sections.yaml` (version `v0.1-hosec`) leaves every occupation of eight repeat lines out of
the fit (`gem.exclude_lines`: SR1/SR1b, A12, I06S, I08S, I09S, SR03, P15S; the cruises are found by the `lines`
column of `raw/cchdo/cruises.csv`). Argo profiles near the lines stay in. WOD copies of these casts were already
removed as duplicates in step 01. `notebooks/wip/1.2_woce-sections.ipynb, work in progress` compares every occupation since 1993 with
this GEM, the in-sample GEM, the GEM at the casts' own D (no ADT error) and WOA23, and writes `figs/woce_*.png`:

    SOGEM_PARAMS=$PWD/params_holdout-sections.yaml bash submit.sh 02

The circumpolar figures of the README are made by `notebooks/1.2_circumpolar-gem.ipynb` from the step 05
output of this held-out run (`mean_<month>.nc`, `profiles_<month>.nc`, `rms_CT.csv`, `rms_SA.csv`), with the
Park & Durand (2019) front lines; it writes `figs/circumpolar_*.png`.

The PBS jobs set `PYTHONNOUSERSITE=1`: an old shapely in `~/.local` breaks cartopy in the analysis3
environment. A notebook kernel may need the same setting.

## 11. Function reference

All functions take plain numpy arrays (profile × pressure for profile data), except where a lookup table
(xarray Dataset) is involved.

### `sogem.index`: index and longitude windows

| Function | Does |
|---|---|
| `dynamic_height(SA, CT, p, p_surf, p_ref, g=G0)` | D(p_surf/p_ref)/g per profile (m), constant g; NaN if the profile is incomplete |
| `lon_centres(step)` | window centres −180…180 |
| `lon_weights(lon, centre, width)` | cos² window weights (width ≥ 360: all 1) |
| `lon_interp_weights(lon, centres)` | indices and weights for linear interpolation between centres |
| `harmonics(doy, nharm=2)` | columns cos, sin of 2πk·doy/365.25 |
| `fit_index_from_adt(D, adt, doy, lon, step, width, nharm)` | ADT → D fit per window (section 7); dict with `coef` (a, b, c1, s1, c2, s2), `r2`, `rms` |
| `index_from_adt(fit, adt, doy, lon, seasonal=True)` | D from ADT |

### `sogem.gem`: fitting and evaluating the GEM

| Function | Does |
|---|---|
| `fit_gem(D, doy, year, lon, Y, pressure, terms, lon_step, lon_width, ...)` | the windowed P-spline fit (section 3); Y = (profile, variables × pressure); returns the lookup table |
| `fit_static_gem(..., trend=True, anchor=None)` | mean (+ trend) GEM; `anchor`: deep anchor level (section 6) |
| `fit_seasonal_anomaly(..., method='joint')` | seasonal GEM; `method='residual'`: two-stage version |
| `blend_deep(upper, deep, p0, p1)` | cos² blend of the upper and deep tables |
| `fill_deep(win, circ)`, `fill_top(lut, p_fill)` | deep fill with the circumpolar shape; top fill (section 6) |
| `evaluate(lut, D, doy, lon, year=None, terms=None, domain=True)` | CT, SA (point, pressure) from the table; `terms=gem.HARMONIC` gives the seasonal anomaly only |
| `bspline_basis`, `time_terms`, `taper`, `d_range` | building blocks |

### `sogem.fronts`: domain

| Function | Does |
|---|---|
| `criterion_values(CT, pressure, spec)` | per-profile front criterion: `{'ct_at': 100}` or `{'ct_max_below': 500}` |
| `front_D_hydrography(D, crit, threshold, lon, step, width)` | front D per window from a criterion, and the misclassified fraction |
| `front_D_adt(adt_front, adt_fit)`, `adt_of_D(D_front, adt_fit)` | between ADT contours and D per window |
| `in_domain(D, lon, centres, D_south, D_north, pad)` | True between the fronts (D test) |
| `domain_columns(D, lat, D_south, D_north, run=2, lon=None, lon_run=None)` | geographic domain on a (latitude, longitude) grid; cut latitudes a running median over `lon_run`° of longitude |

### `sogem.ssh`: ADT at profiles

| Function | Does |
|---|---|
| `ssh_days(cfg)` | map of day → (file, index) for all daily ADT fields (av17 copy and downloads) |
| `collocate(days, time, lon, lat, lat_max, n_jobs)` | ADT and flag_ice at profiles: bilinear in space, linear in time |

### `sogem.product`: fields from SSH

| Function | Does |
|---|---|
| `load_adt(cfg, start, end, west, east, south, north, stride=1)` | daily ADT and flag_ice for a region (west > east crosses the date line) |
| `gem_from_adt(lut, adt, pressure=None, seasonal=True, trend=True, domain=True, depth=None)` | CT, SA (time, pressure, latitude, longitude) and D from any ADT DataArray; `depth`: NaN below the seafloor |
| `bathymetry_grid(gebco, lat_max, cache)`, `depth_on(bathy, lat, lon)` | GEBCO mean depth per 0.125° cell (cached), and at grid points |
| `velocities(ds, variables=('ug', 'vg', 'ugw', 'vgw'), smooth=None, pressure=None)` | geostrophic and gradient-wind velocities of a `gem_from_adt` dataset (oceanpy; section 8) |

### `sogem.evaluate`: validation

| Function | Does |
|---|---|
| `cross_validate(fit, D, doy, year, lon, Y, pressure, groups, nfold, **kw)` | held-out predictions, whole groups (floats, cruises, years) per fold |
| `rms_table(err, pressure, by, bins)` | rms misfit per pressure bin and group (e.g. month) |
| `mld(CT, SA, pressure, dsig=0.03, p_ref=10)` | mixed-layer depth, density threshold |
| `steric_top(CT, SA, pressure, p_bottom)` | steric height of the top layer (filled upwards from the shallowest value) |
| `seasonal_by_window(y, doy, year, lon, lat, ...)` | seasonal harmonics per window with geographic fixed effects |
| `woa_at(lat, lon, month, period, pressure)` | WOA23 monthly CT, SA at points (nearest 0.25° cell, to 1500 m); period `B5C2` (2005–2014) or `decav` |
| `cruises_on_lines(cruises_csv, lines)` | expocodes of the CCHDO cruises occupying hydrographic lines (e.g. SR03), from `raw/cchdo/cruises.csv` |
| `coverage_table`, `amplitude_phase`, `fold_ids` | helpers |

### `sogem.var_attrs`: CF attributes of the output

| Function | Does |
|---|---|
| `VAR_ATTRS` | CF attributes of the quantities only this GEM writes (lookup-table coefficients `CT_coef`/`SA_coef`, coverage, `front_D`, `adt_coef`, misfits) and of sogem's names for generic ones (`adt`, `mld`, `depth`, `D`) |
| `cf_attrs(var)` | oceanpy's generic entry (`oceanpy.tools.netcdf.var_attrs`) updated with the `VAR_ATTRS` entry |
| `apply_cf_attrs(ds)` | the attributes of every variable and coordinate of ds that has an entry |

Rules: CONTRIBUTING.md, "NetCDF output: CF conventions".

### Example: the GEM in other code (e.g. VelaGEM)

In VelaGEM, set `gem_source: sogem` and `sogem_lut: <path of sogem_lut.nc>` in the `gem` section of
`params.yaml`. Step 02 (`02_satgem.py`) then takes CT and SA from the lookup table on its own ADT and
pressure grid, instead of fitting a static GEM to the mission hydrography (step 01, collecting the hydrography,
is not needed). The output goes to `gem_sogem[_static][_domain]/`, and steps 03–06 are unchanged. Directly in Python:

```python
import numpy as np
import xarray as xr
from sogem import gem, product

lut = xr.open_dataset('/g/data/ik11/observations/southern-ocean-gem/processed/v0.1-dev/sogem_lut.nc').load()

# 1. from an ADT field (time, latitude, longitude), e.g. read or regridded by VelaGEM
ds = product.gem_from_adt(lut, adt, pressure=np.arange(0, 2001, 10))     # CT, SA, D

# 2. from D directly (e.g. D from profiles or from another index)
CT, SA = gem.evaluate(lut, D, doy, lon, year)                            # (point, pressure)
```

## 12. Code organisation: oceanpy and sogem

[oceanpy](https://github.com/janjaapmeijer/OceanPy) holds general tools for analysing ocean data. `sogem`
holds what is specific to this GEM: the windowed seasonal fit, the lookup table format, the domain, the
products and their validation. General tools live in oceanpy, so they can be used in other analyses, and
`sogem` imports them from there. sogem therefore needs oceanpy installed (`pip install -e` of the OceanPy
checkout, or the `oceanpy` dependency in `pyproject.toml`).

| oceanpy | Functions | Used in sogem as |
|---|---|---|
| `obs/hydrography.py` | `dynamic_height` (numpy, fixed p_surf/p_ref, constant g = `G0`), `steric_height` (top layer, filled upwards), `mld_threshold` (de Boyer Montégut et al. 2004), `front_criterion` (Orsi et al. 1995 criteria), `best_split` (value that best separates two classes) | `index.dynamic_height`, `index.G0`, `evaluate.steric_top`, `evaluate.mld`, `fronts.criterion_values`, `fronts.split_D` |
| `plot/maps.py` | `south_polar_axes` (circular South Polar Stereographic cartopy map) | step 05 maps, `notebooks/1.2_circumpolar-gem.ipynb` |

The sogem names are kept as aliases, so existing scripts and notebooks still work. oceanpy imports its
modules lazily (on first use), so the joblib workers of the pipeline only import the few oceanpy modules
they need, not the whole package (which took 25–45 s per pool of 28 workers). All of these are also
available as `oceanpy.<function>` (`import oceanpy as op; op.dynamic_height(...)`).

Kept in sogem because only this GEM uses them: the seasonal harmonics and longitude windows (`index`), the
P-spline basis and penalty of the fit (`gem.bspline_basis`, `gem._penalty`; oceanpy's `construct_gem` uses
scipy's `UnivariateSpline` instead), `product.lon_select` and the periodic interpolation in `ssh`.

Kept in oceanpy as they are: `obs.satgem.construct_gem` / `construct_satgem` / `connect_ssh_to_dynh`, the
static single-window GEM that VelaGEM uses. `sogem.gem` generalises these, adding seasonal terms, windows,
domain and coverage. `obs.velocity.dyn_hght_anomaly` remains the xarray version of dynamic height with
flexible reference levels.

## 13. References

- Belkin, I. and A. Gordon (1996): Southern Ocean fronts from the Greenwich meridian to Tasmania. JGR 101,
  3675–3696, https://doi.org/10.1029/95JC02750.
- de Boyer Montégut, C., G. Madec, A. S. Fischer, A. Lazar and D. Iudicone (2004): Mixed layer depth over the
  global ocean: an examination of profile data and a profile-based climatology. JGR 109, C12003,
  https://doi.org/10.1029/2004JC002378.
- de Boyer Montégut, C. (2023): Mixed layer depth climatology computed with a density threshold criterion of
  0.03 kg/m3 from 10 m depth value (v2023). SEANOE, https://doi.org/10.17882/91774.
- Eilers, P. H. C. and B. D. Marx (1996): Flexible smoothing with B-splines and penalties. Statistical Science
  11, 89–121.
- GEBCO Compilation Group (2024): The GEBCO_2024 Grid – a continuous terrain model of the global oceans and
  land. NERC EDS British Oceanographic Data Centre NOC, https://doi.org/10.5285/1c44ce99-0a0d-5f4f-e063-7086abc0ea0f.
- Holton, J. R. (2004): An Introduction to Dynamic Meteorology, 4th ed. Elsevier Academic Press.
- IOC, SCOR and IAPSO (2010): The international thermodynamic equation of seawater – 2010: Calculation and use
  of thermodynamic properties. Intergovernmental Oceanographic Commission, Manuals and Guides No. 56, UNESCO,
  https://www.teos-10.org.
- McDougall, T. J. and P. M. Barker (2011): Getting started with TEOS-10 and the Gibbs Seawater (GSW)
  Oceanographic Toolbox. SCOR/IAPSO WG127.
- Killworth, P. D. (1992): An equivalent-barotropic mode in the Fine Resolution Antarctic Model. Journal of
  Physical Oceanography 22, 1379–1387, https://doi.org/10.1175/1520-0485(1992)022<1379:AEBMIT>2.0.CO;2.
- Meijer, J. J., H. E. Phillips, N. L. Bindoff, S. R. Rintoul and A. Foppert (2022): Dynamics of a standing
  meander of the Subantarctic Front diagnosed from satellite altimetry and along-stream anomalies of
  temperature and salinity. Journal of Physical Oceanography 52, 1073–1089, https://doi.org/10.1175/JPO-D-21-0049.1.
- Meijer, J. J., H. E. Phillips, S. R. Rintoul, N. L. Bindoff and A. Foppert (2025): Deep cyclogenesis and
  poleward heat advection beneath a standing meander in the Subantarctic Front. Journal of Physical
  Oceanography 55, 2377–2399, https://doi.org/10.1175/JPO-D-25-0016.1.
- Meijers, A. J. S., N. L. Bindoff and S. R. Rintoul (2011): Estimating the four-dimensional structure of the
  Southern Ocean using satellite altimetry. Journal of Atmospheric and Oceanic Technology 28, 548–568,
  https://doi.org/10.1175/2010JTECHO790.1.
- Meinen, C. S. and D. R. Watts (2000): Vertical structure and transport on a transect across the North
  Atlantic Current near 42°N. JGR 105, 21869–21891.
- Orsi, A. H., T. Whitworth and W. D. Nowlin (1995): On the meridional extent and fronts of the Antarctic
  Circumpolar Current. Deep-Sea Research I 42, 641–673.
- Park, Y.-H. and I. Durand (2019): Altimetry-derived Antarctic Circumpolar Current fronts. SEANOE,
  https://doi.org/10.17882/59800 (front positions from the CNES-CLS18 MDT).
- Park, Y.-H., T. Park, T.-W. Kim, S.-H. Lee et al. (2019): Observations of the Antarctic Circumpolar Current
  over the Udintsev Fracture Zone, the narrowest choke point in the Southern Ocean. JGR Oceans 124, 4511–4528,
  https://doi.org/10.1029/2019JC015024 (Figure 1: MDT contours of the NB, SAF, PF, SACCF and SB).
- Phillips, H. E. and N. L. Bindoff (2014): On the nonequivalent barotropic structure of the Antarctic
  Circumpolar Current: an observational perspective. JGR Oceans 119, 5221–5243, https://doi.org/10.1002/2013JC009516.
- Pond, S. and G. L. Pickard (1983): Introductory Dynamical Oceanography, 2nd ed. Butterworth-Heinemann.
- Save, H., S. Bettadpur and B. D. Tapley (2016): High-resolution CSR GRACE RL05 mascons. JGR Solid Earth 121,
  7547–7569, https://doi.org/10.1002/2016JB013007 (data: CSR GRACE/GRACE-FO RL06.3 mascons; ocean mask https://doi.org/10.15781/cgq9-nh24).
- Sokolov, S. and S. R. Rintoul (2009): Circumpolar structure and distribution of the Antarctic Circumpolar
  Current fronts: 1. Mapping using satellite altimetry. JGR 114, C11018, https://doi.org/10.1029/2008JC005108.
- Sokolov, S. and S. R. Rintoul (2009): Circumpolar structure and distribution of the Antarctic Circumpolar
  Current fronts: 2. Variability and relationship to sea surface height. JGR 114, C11019.
- Sun, C. and D. R. Watts (2001): A circumpolar gravest empirical mode for the Southern Ocean hydrography.
  JGR 106, 2833–2855, https://doi.org/10.1029/2000JC900112.
- Swart, S., S. Speich, I. J. Ansorge and J. R. E. Lutjeharms (2010): An altimetry-based gravest empirical mode
  south of Africa. JGR 115, C03002, https://doi.org/10.1029/2009JC005299.
- Taburet, G., A. Sanchez-Roman, M. Ballarotta, M.-I. Pujol, J.-F. Legeais, F. Fournier, Y. Faugere and
  G. Dibarboure (2019): DUACS DT2018: 25 years of reprocessed sea level altimetry products. Ocean Science 15,
  1207–1224, https://doi.org/10.5194/os-15-1207-2019.
- Watts, D. R., C. Sun and S. R. Rintoul (2001): A two-dimensional gravest empirical mode determined from
  hydrographic observations in the Subantarctic Front. Journal of Physical Oceanography 31, 2186–2209,
  https://doi.org/10.1175/1520-0485(2001)031<2186:ATDGEM>2.0.CO;2.
- Wyatt, J., N. L. Bindoff, A. Foppert, H. E. Phillips and S. R. Rintoul (2025): SatGEM-2: a time-evolving,
  volume-conserving Southern Ocean climatology in gradient wind balance. Journal of Atmospheric and Oceanic
  Technology (as cited by Wyatt et al. 2026), https://doi.org/10.13140/RG.2.2.36138.73924.
- Wyatt, J. K., N. L. Bindoff, A. Foppert, H. E. Phillips and S. R. Rintoul (2026): Observed trends and
  variability in the water masses of the Southern Ocean. JGR Oceans 131, e2025JC023852,
  https://doi.org/10.1029/2025JC023852.
