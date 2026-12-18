#!/bin/bash
# PBS job for one download source (submitted by submit.sh; copyq has internet, 1 cpu, max 10 h).
# A download that runs out of walltime can simply be resubmitted: finished files are skipped.
#PBS -q copyq
#PBS -l ncpus=1
#PBS -l mem=32GB
#PBS -l walltime=10:00:00
#PBS -l wd
#PBS -W umask=002
#PBS -j n
: "${SOURCE:?submit with: bash submit.sh 00}"
umask 002     # files group-writable (the #PBS umask only applies to the PBS logs)
module use /g/data/xp65/public/modules
module load conda/analysis3
VENV=$(python3 -W ignore config.py get venv)
[ -n "$VENV" ] && source "$VENV/bin/activate"

echo "job $PBS_JOBID on $(hostname), $(date)" >> "$LOGDIR/00_download_$SOURCE.stdout"
python3 -W ignore 00_download-data.py "$SOURCE" >> "$LOGDIR/00_download_$SOURCE.stdout" 2>&1
