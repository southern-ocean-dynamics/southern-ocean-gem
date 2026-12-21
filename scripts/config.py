"""
Shared configuration and logging for the pipeline steps.

    from config import get_config, log, header, timed
    cfg = get_config()                  # params.yaml (or $SOGEM_PARAMS) + params.local.yaml + derived folders

Personal settings (NCI project, venv) go in scripts/params.local.yaml (not in git), which is merged over
whichever parameter file is used; project defaults to $PROJECT (set on gadi).

From the shell (used by submit.sh):
    python3 config.py get <key>         # e.g. project, dirs.raw, download.sources (lists space separated)
    python3 config.py storage           # PBS -l storage string for the data folder, venv and conda
    python3 config.py dump              # all parameters as one yaml file (with a 'base' file merged in)
"""
import contextlib
import datetime as dt
import os
import sys
import time

import yaml

SCRIPTS = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(SCRIPTS)
sys.path.insert(0, os.path.join(REPO, 'src'))      # the sogem package without pip install


# --------------------------------------------------------------------------------------------------
# logging: everything goes to stdout, which the PBS job writes to <step>.stdout
# --------------------------------------------------------------------------------------------------

def log(msg):
    print(f"[{dt.datetime.now():%Y-%m-%d %H:%M:%S}] {msg}", flush=True)


def header(title):
    print(f"\n{'=' * 100}\n{title}\n{'=' * 100}", flush=True)


@contextlib.contextmanager
def timed(label):
    t0 = time.time()
    log(f"{label} ...")
    yield
    log(f"{label}: done in {time.time() - t0:.0f} s")


# --------------------------------------------------------------------------------------------------
# parameters
# --------------------------------------------------------------------------------------------------

LOCAL = os.path.join(SCRIPTS, 'params.local.yaml')   # personal settings, not in git (.gitignore)


def get_config(path=None, local=True):
    path = path or os.environ.get('SOGEM_PARAMS', os.path.join(SCRIPTS, 'params.yaml'))
    with open(path) as f:
        cfg = yaml.safe_load(f)
    if cfg.get('base'):                    # a small file with only the changes to another parameter file
        base = get_config(os.path.join(os.path.dirname(path), cfg.pop('base')), local=False)
        for k in ('params_file', 'dirs'):
            base.pop(k)
        cfg = _merge(base, cfg)
    if local and os.path.exists(LOCAL):    # personal settings win over every parameter file
        with open(LOCAL) as f:
            cfg = _merge(cfg, yaml.safe_load(f) or {})
        cfg['params_local'] = LOCAL
    cfg['project'] = cfg.get('project') or os.environ.get('PROJECT')
    cfg['params_file'] = path
    datadir = cfg.get('datadir') or os.environ.get('SOGEM_DATA') or os.path.join(REPO, 'data')
    version = cfg['version']
    cfg['dirs'] = {
        'data': datadir,
        'raw': os.path.join(datadir, 'raw'),
        'logs_raw': os.path.join(datadir, 'raw', 'logs'),
        'interim': os.path.join(datadir, 'interim', version),
        'processed': os.path.join(datadir, 'processed', version),
        # profiles.nc of step 01: own version, or another (profiles_from) when only steps 02+ differ
        'profiles': os.path.join(datadir, 'interim', cfg.get('profiles_from') or version),
    }
    return cfg


def _merge(base, new):
    """base updated with new, recursively for dictionaries."""
    out = dict(base)
    for k, v in new.items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def print_config(cfg, sections=()):
    log(f"parameters: {cfg['params_file']}")
    for key in ['version', 'lat_max'] + [k for k in sections]:
        print(f"  {key}: {cfg[key]}", flush=True)
    for key, val in cfg['dirs'].items():
        print(f"  dirs.{key}: {val}", flush=True)


def storage(cfg):
    """PBS storage directive for every file system the job touches."""
    dl = cfg.get('download', {})
    paths = [cfg['dirs']['data'], REPO, '/g/data/xp65'] + [p for p in (cfg.get('venv'), dl.get('ssh_local'),
                                                                     dl.get('gebco_local')) if p]
    out = []
    for p in paths:
        parts = os.path.realpath(p).split('/')
        if p.startswith('/g/data/') or parts[1:3] == ['g', 'data']:
            out.append(f"gdata/{parts[3]}")
        elif parts[1] == 'scratch':
            out.append(f"scratch/{parts[2]}")
    return '+'.join(dict.fromkeys(out))


def _get(cfg, key):
    val = cfg
    for k in key.split('.'):
        val = val[k]
    return ' '.join(map(str, val)) if isinstance(val, list) else ('' if val is None else val)


if __name__ == '__main__':
    cfg = get_config()
    if sys.argv[1] == 'get':
        print(_get(cfg, sys.argv[2]))
    elif sys.argv[1] == 'storage':
        print(storage(cfg))
    elif sys.argv[1] == 'dump':                  # the parameters as one file (a 'base' file merged in)
        print(yaml.safe_dump({k: v for k, v in cfg.items() if k not in ('dirs', 'params_file', 'params_local')}, sort_keys=False,
                             allow_unicode=True), end='')
    else:
        sys.exit(f"unknown command {sys.argv[1]}")
