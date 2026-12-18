#!/bin/bash
# PBS job for the processing steps (submitted by submit.sh). No internet on compute nodes.
#PBS -q normalbw
#PBS -l ncpus=28
#PBS -l mem=252GB
#PBS -l walltime=6:00:00
#PBS -l jobfs=10GB
#PBS -l wd
#PBS -W umask=002
#PBS -j n
: "${STEPS:?submit with: bash submit.sh <steps>}"
umask 002     # files group-writable (the #PBS umask only applies to the PBS logs)
module use /g/data/xp65/public/modules
module load conda/analysis3
VENV=$(python3 -W ignore config.py get venv)
[ -n "$VENV" ] && source "$VENV/bin/activate"
export PYTHONNOUSERSITE=1     # ignore ~/.local packages: e.g. an old shapely there breaks cartopy (step 05)
export OMP_NUM_THREADS=1      # parallelism comes from joblib processes
export PYTHONWARNINGS=ignore   # also in the joblib worker processes

# the conda/analysis3 container sometimes fails to start ("container creation failed"): retry
cfg() { for i in 1 2 3 4 5; do v=$(python3 -W ignore config.py get "$1") && [ -n "$v" ] && { echo "$v"; return; }; sleep 10; done
        echo "config.py get $1 failed" >&2; exit 1; }

for step in $STEPS; do
    case $step in
        01) script=01_collect-profiles; logdir=$(cfg dirs.interim) ;;
        02) script=02_build-gem; logdir=$(cfg dirs.processed) ;;
        03) script=03_validate-gem; logdir=$(cfg dirs.processed) ;;
        04) script=04_product; logdir=$(cfg dirs.processed) ;;
        05) script=05_evaluate-product; logdir=$(cfg dirs.processed) ;;
        *)  echo "unknown or not yet implemented step: $step" >&2; exit 1 ;;
    esac
    [ -n "$logdir" ] || { echo "no log folder for step $step" >&2; exit 1; }
    mkdir -p "$logdir"
    echo "step $step: $script.py, job $PBS_JOBID on $(hostname), $(date)" > "$logdir/$script.stdout"
    python3 -W ignore $script.py >> "$logdir/$script.stdout" 2>&1 || exit $?
done
echo "finished steps: $STEPS"
