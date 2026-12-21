"""
CF variable attributes of the Southern Ocean GEM output (lookup table, gridded products, evaluation files).

Generic quantities (TEOS-10 hydrography, ADT, dynamic height, velocities, ...) come from
oceanpy.tools.netcdf.var_attrs; VAR_ATTRS holds the quantities only this GEM writes (lookup-table
coefficients, coverage, domain fronts, ADT -> D fit) and the names under which sogem writes generic
quantities (e.g. 'adt', 'mld'). cf_attrs merges the two, VAR_ATTRS winning where both define a variable
(the same pattern as velagem/src/var_attrs.py).

Rules (CONTRIBUTING.md, "NetCDF output: CF conventions"):
  - a standard_name only where the quantity is in the CF standard name table, and only when the variable
    *is* that quantity: the lookup-table coefficients of CT and SA are not CT and SA, so they get none;
  - explicit units (UDUNITS) in the units the data are stored in; dimensionless quantities units '1';
  - long_name says what the variable is, including its definition where that is not obvious.

    ds['front_D'].attrs = cf_attrs('front_D')
    ds = apply_cf_attrs(ds)                     # every variable and coordinate with an entry
"""

VAR_ATTRS = {
    # coordinates
    'longitude': {'standard_name': 'longitude', 'long_name': 'Longitude', 'units': 'degrees_east'},
    'latitude': {'standard_name': 'latitude', 'long_name': 'Latitude', 'units': 'degrees_north'},
    'pressure': {'standard_name': 'sea_water_pressure', 'long_name': 'Sea water pressure', 'units': 'dbar',
                 'positive': 'down'},
    'D': {'long_name': 'GEM index: dynamic height anomaly between the index top pressure and the reference '
                       'pressure, divided by a constant g', 'units': 'm'},
    'term': {'long_name': 'Time term of the lookup table: mean, seasonal harmonics (cos1, sin1, cos2, sin2) '
                          'and linear trend'},
    'front': {'long_name': 'Domain boundary (north, south)'},
    'window': {'long_name': 'Centre longitude of the longitude window', 'units': 'degrees_east'},

    # sea surface height and bathymetry under sogem's names
    'adt': {'standard_name': 'sea_surface_height_above_geoid',
            'long_name': 'Absolute dynamic topography (DUACS L4)', 'units': 'm'},
    'flag_ice': {'long_name': 'DUACS sea-ice flag (> 0: under sea ice, interpolated)', 'units': '1'},
    'depth': {'standard_name': 'sea_floor_depth_below_geoid',
              'long_name': 'Ocean depth, mean GEBCO elevation per grid cell (positive down)', 'units': 'm',
              'positive': 'down'},
    'mld': {'long_name': 'Mixed-layer depth: pressure where potential density exceeds its 10 dbar value by '
                         '0.03 kg m-3 (de Boyer Montegut et al. 2004)', 'units': 'dbar'},

    # lookup table
    'CT_coef': {'long_name': 'Conservative Temperature coefficient per time term: '
                             'CT = sum over term of CT_coef[term] * f_term(day of year, year)', 'units': 'degC'},
    'SA_coef': {'long_name': 'Absolute Salinity coefficient per time term: '
                             'SA = sum over term of SA_coef[term] * f_term(day of year, year)', 'units': 'g kg-1'},
    'coverage': {'long_name': 'Weighted number of profiles near D in the longitude window', 'units': '1'},
    'coverage_season': {'long_name': 'Minimum over the seasons (DJF, MAM, JJA, SON) of the coverage', 'units': '1'},
    'deep_filled': {'long_name': 'Flag: 1 below the deepest level with enough profiles in the window '
                                 '(shape continued from the neighbouring D)', 'units': '1'},
    'front_D': {'long_name': 'GEM index D of the domain boundaries per longitude window', 'units': 'm'},
    'front_adt': {'long_name': 'ADT contour equivalent to front_D (annual-mean ADT -> D fit)', 'units': 'm'},
    'adt_coef': {'long_name': 'ADT -> D fit per longitude window: D = a ADT + b + c1 cos(2 pi doy/365.25) '
                              '+ s1 sin(2 pi doy/365.25) + c2 cos(4 pi doy/365.25) + s2 sin(4 pi doy/365.25)'},
    'adt_r2': {'long_name': 'Coefficient of determination of the ADT -> D fit', 'units': '1'},
    'adt_rms': {'long_name': 'rms residual of the ADT -> D fit', 'units': 'm'},

    # evaluation
    'inside': {'long_name': 'Flag: 1 inside the GEM domain (D between the fronts, no sea ice)', 'units': '1'},
    'rms_CT': {'long_name': 'rms misfit of Conservative Temperature to the observed profile', 'units': 'degC'},
    'rms_SA': {'long_name': 'rms misfit of Absolute Salinity to the observed profile', 'units': 'g kg-1'},
}


def cf_attrs(var):
    """CF attributes of variable var: oceanpy's generic entry (oceanpy.tools.netcdf.var_attrs), updated with
    the sogem entry (VAR_ATTRS). {} if neither defines it."""
    from oceanpy.tools.netcdf import retrieve_attrs
    return {**retrieve_attrs([var])[var], **VAR_ATTRS.get(var, {})}


def apply_cf_attrs(ds):
    """ds with the CF attributes of every data variable and coordinate that has an entry (existing attributes
    with other keys, e.g. a note, are kept; those cf_attrs defines are replaced)."""
    for v in list(ds.data_vars) + list(ds.coords):
        a = cf_attrs(v)
        if a:
            ds[v].attrs = {**ds[v].attrs, **a}
    return ds
