#!/usr/bin/env bash
# One Slurm job of the check: sub.sh NAME CPUS "SBATCH OPTIONS" COMMAND...   log logs/NAME.log, exit code done/NAME.done
set -euo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/check; n=$1; c=$2; o=$3; shift 3; echo running > "$D/done/$n.done"; X=$D/tmp/$n.$(date +%s); mkdir -p "$X"; cp "$D"/scripts/*.* "$D"/scripts/compute_qv "$X/"
sbatch --parsable -J "above2x.check.$n" -D "$X" -c "$c" -t 1-00:00:00 -o "$D/logs/$n.log" $o --wrap "mkdir -p /tmp/above2x.check; export LOCAL=/tmp/above2x.check PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PATH=$D/../env/bin:\$PATH; echo start \$(date '+%F %T %Z') \$(hostname -s); $*; e=\$?; echo end \$(date '+%F %T %Z') exit \$e; echo \$e > $D/done/$n.done"
