"""
Step 04: GEM fields from daily SSH for regions: ADT -> D -> CT, SA (time, pressure, latitude, longitude),
NaN outside the fronts of the lookup table and below the seafloor (GEBCO), and (product.velocities) the
geostrophic and gradient-wind velocities ug, vg, ugw, vgw (sogem.product.velocities, with oceanpy).

Input:  <datadir>/processed/<version>/sogem_lut.nc (step 02), daily ADT (av17 copy + raw/ssh downloads), GEBCO
Output: <datadir>/processed/<version>/products/<region>/sogem_<region>_<YYYY-MM>.nc, one file per month
        <datadir>/interim/bathymetry_0.125deg.nc (GEBCO mean depth on the DUACS grid, made once)

Regions and options: params.yaml, section product. From the command line (overrides params.yaml):
    python3 04_product.py --region sofe                                  # one region of params.yaml
    python3 04_product.py --bbox 135 165 -60 -45 --name sofe --start 2024-01-01 --end 2024-03-31 --stride 1
Library use (e.g. VelaGEM): sogem.product.gem_from_adt(lut, adt, pressure) on any ADT DataArray.
"""
import argparse
import os
import time

import numpy as np
import pandas as pd
import xarray as xr
from joblib import Parallel, delayed

from config import get_config, header, log, print_config, timed
from sogem import product

NCPUS = int(os.environ.get('PBS_NCPUS', 4))


def pressure_levels(spec, lut):
    """Output levels from [[start, stop, step], ...] (inclusive), restricted to levels of the table."""
    if spec is None:
        return lut.pressure.values
    p = np.unique(np.concatenate([np.arange(a, b + 0.5 * s, s) for a, b, s in spec]))
    return p[np.isin(p, lut.pressure.values)]


def one_day(cfg, lut, box, day, opt, bathy):
    """GEM fields of one day. lut and bathy are in memory: opening netCDF files through xarray in the joblib
    workers crashed HDF5 (segmentation fault)."""
    adt = product.load_adt(cfg, day, day, *box, stride=opt.get('stride', 1))
    depth = product.depth_on(bathy, adt.latitude.values, adt.longitude.values) if bathy is not None else None
    ds = product.gem_from_adt(lut, adt, seasonal=opt.get('seasonal', True), trend=opt.get('trend', True),
                              domain=opt.get('domain', True), depth=depth, domain_run=opt.get('domain_run', 2.0))
    if opt.get('velocities'):
        ds = product.velocities(ds, opt['velocities'], smooth=opt.get('velocity_smooth'))
    return ds


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--region', help='one region from params.yaml product.regions')
    ap.add_argument('--bbox', nargs=4, type=float, metavar=('WEST', 'EAST', 'SOUTH', 'NORTH'))
    ap.add_argument('--name', default='region', help='name of the --bbox region (folder and file names)')
    ap.add_argument('--start')
    ap.add_argument('--end')
    ap.add_argument('--stride', type=int, help='every stride-th ADT grid point (overrides params.yaml)')
    args = ap.parse_args()

    t_start = time.time()
    cfg = get_config()
    opt = dict(cfg['product'])
    header(f"Southern Ocean GEM | step 04: GEM fields from SSH | version {cfg['version']}")
    print_config(cfg, ['product'])
    regions = {args.name: args.bbox} if args.bbox else \
        {args.region: opt['regions'][args.region]} if args.region else \
        {r: opt['regions'][r] for r in (opt.get('run_regions') or opt['regions'])}
    start, end = args.start or opt['start'], args.end or opt['end']
    lut_path = os.path.join(cfg['dirs']['processed'], 'sogem_lut.nc')
    with xr.open_dataset(lut_path) as f:
        keep = [v for v in ('CT', 'SA', 'adt_coef', 'front_D') if v in f]
        lut_all = f[keep].load()
        lut_all.attrs = dict(f.attrs)
    log(f"{start} to {end}")

    bathy = None
    gebco = cfg.get('download', {}).get('gebco_local')
    if opt.get('bathymetry', True) and gebco and os.path.exists(gebco):
        with timed("bathymetry (GEBCO mean depth per 0.125° cell)"):
            b = product.bathymetry_grid(gebco, cfg['lat_max'],
                                        cache=os.path.join(cfg['dirs']['data'], 'interim', 'bathymetry_0.125deg.nc'))
            bathy = xr.DataArray(b.values.copy(), coords={c: b[c].values for c in b.dims}, dims=b.dims)
            b.close()

    months = pd.date_range(pd.Timestamp(start).to_period('M').to_timestamp(), end, freq='MS')
    for name, spec in regions.items():
        # a region is [west, east, south, north], or a dict with 'bbox' and options that override product.*
        # for this region (e.g. stride, pressure, velocities, n_jobs); --stride on the command line wins
        ropt = dict(opt, **{k: v for k, v in spec.items() if k != 'bbox'}) if isinstance(spec, dict) else dict(opt)
        box = spec['bbox'] if isinstance(spec, dict) else spec
        if args.stride:
            ropt['stride'] = args.stride
        pressure = pressure_levels(ropt.get('pressure'), lut_all)
        lut = lut_all.sel(pressure=pressure)
        n_jobs = ropt.get('n_jobs') or NCPUS
        log(f"{name}: {len(pressure)} pressure levels {pressure[0]:g}-{pressure[-1]:g} dbar, stride "
            f"{ropt.get('stride', 1)}, velocities {ropt.get('velocities')}, {n_jobs} days in parallel")
        outdir = os.path.join(cfg['dirs']['processed'], 'products', name)
        os.makedirs(outdir, exist_ok=True)
        for m in months:
            a, b = max(m, pd.Timestamp(start)), min(m + pd.offsets.MonthEnd(0), pd.Timestamp(end))
            days = [f"{d:%Y-%m-%d}" for d in pd.date_range(a, b, freq='D')]
            with timed(f"{name} {box} {m:%Y-%m}: {len(days)} days"):
                res = Parallel(n_jobs=min(n_jobs, len(days)))(
                    delayed(one_day)(cfg, lut, box, d, ropt, bathy) for d in days)
                ds = xr.concat(res, 'time', data_vars='minimal', coords='minimal', compat='override')
                ds.attrs.update(region=name, bbox_west_east_south_north=str(list(box)), version=cfg['version'],
                                created=f"{pd.Timestamp.now(tz='UTC'):%Y-%m-%dT%H:%M:%SZ}")
                out = os.path.join(outdir, f"sogem_{name}_{m:%Y-%m}.nc")
                vol = [v for v in ('CT', 'SA') + product.VELOCITIES if v in ds]        # (time, pressure, lat, lon)
                enc = {v: {'zlib': True, 'complevel': 1} for v in vol + ['D', 'adt']}
                enc.update({v: {'zlib': True, 'complevel': 1, 'chunksizes': (1, 1) + ds[v].shape[2:]} for v in vol})
                ds.to_netcdf(out + '.part', encoding=enc)
                os.replace(out + '.part', out)
            nG = int(np.isfinite(ds.CT.sel(pressure=100, method='nearest')).sum())
            nadt = int(np.isfinite(ds.adt).sum())
            log(f"  {out} ({os.path.getsize(out) / 1e9:.1f} GB): GEM at {100 * nG / max(nadt, 1):.0f}% of the ADT "
                f"points at 100 dbar (rest outside the fronts, under ice or land)")
    log(f"total time {(time.time() - t_start) / 60:.1f} min")


if __name__ == '__main__':
    main()
