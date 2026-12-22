#!/bin/bash
# Submit pipeline steps to PBS on gadi. Run from scripts/:
#   bash submit.sh 00                 # downloads: one copyq job per source in params.yaml (download.sources)
#   bash submit.sh 00 "argo cchdo"    # downloads of these sources only
#   bash submit.sh 01                 # collect profiles (compute node)
#   bash submit.sh "00 01"            # downloads, then step 01 once all downloads have succeeded
#   WALLTIME=12:00:00 bash submit.sh 01
#   NCPUS=7 MEM=63GB WALLTIME=0:45:00 bash submit.sh 05    # smaller job (resources of job-run.sh by default)
#   AFTER=123.gadi-pbs:124.gadi-pbs bash submit.sh "01 02 03"   # start after these jobs have succeeded
#   SOGEM_PARAMS=/path/to/params.yaml bash submit.sh 01     # another parameter file
#   SOGEM_PARAMS=$PWD/params_holdout-2024.yaml bash submit.sh "02 04 05"   # held-out test (base: params.yaml)
#
# Logs: each step writes <step>.stdout in the folder it writes to (downloads: <datadir>/raw/logs/
# 00_download_<source>.stdout; step 01: <datadir>/interim/<version>/01_collect-profiles.stdout), the PBS
# logs (<job>.o<id>, <job>.e<id>) go to the same folder. A copy of params.yaml is stored next to them.
# Follow a running step with: tail -f <log>
set -euo pipefail
STEPS=${1:?usage: bash submit.sh <steps> [download sources]}
cd "$(dirname "$0")"

module use /g/data/xp65/public/modules
module load conda/analysis3 >/dev/null 2>&1

cfg() { python3 -W ignore config.py "$@"; }
PROJECT=$(cfg get project)
STORAGE=$(cfg storage)
VERSION=$(cfg get version)
RAWLOGS=$(cfg get dirs.logs_raw)
INTERIM=$(cfg get dirs.interim)
STAMP=$(date +%Y%m%d-%H%M%S)
PARAMS_FILE=${SOGEM_PARAMS:-$PWD/params.yaml}

DEPEND=${AFTER:+-W depend=afterok:$AFTER}
if [[ " $STEPS " == *" 00 "* ]]; then
    SOURCES=${2:-$(cfg get download.sources)}
    mkdir -p "$RAWLOGS"
    cfg dump > "$RAWLOGS/params_$STAMP.yaml"
    JOBS=""
    for src in $SOURCES; do
        id=$(qsub -P "$PROJECT" -l storage="$STORAGE" -N "sogem-dl-$src" -o "$RAWLOGS/" -e "$RAWLOGS/" \
                  -v SOURCE="$src",SOGEM_PARAMS="$RAWLOGS/params_$STAMP.yaml",LOGDIR="$RAWLOGS" job-download.sh)
        echo "00 download $src: $id   log: $RAWLOGS/00_download_$src.stdout"
        JOBS="$JOBS:$id"
    done
    DEPEND="-W depend=afterok$JOBS${AFTER:+:$AFTER}"
fi

RUN_STEPS=$(echo " $STEPS " | sed 's/ 00 / /g' | xargs || true)
if [ -n "$RUN_STEPS" ]; then
    mkdir -p "$INTERIM"
    cfg dump > "$INTERIM/params_$STAMP.yaml"
    id=$(qsub -P "$PROJECT" -l storage="$STORAGE" -N "sogem-$VERSION" ${WALLTIME:+-l walltime=$WALLTIME} ${NCPUS:+-l ncpus=$NCPUS} ${MEM:+-l mem=$MEM} $DEPEND \
              -o "$INTERIM/" -e "$INTERIM/" \
              -v STEPS="$RUN_STEPS",SOGEM_PARAMS="$INTERIM/params_$STAMP.yaml" job-run.sh)
    echo "steps $RUN_STEPS: $id   logs: $INTERIM/<step>.stdout${DEPEND:+ (starts after the downloads)}"
fi
