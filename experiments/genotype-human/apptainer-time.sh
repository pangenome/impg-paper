#!/usr/bin/env bash
# Installed as W/bin/apptainer for the COSIGT genotype phase (04-cosigt-inputs.sh): runs /usr/bin/apptainer under GNU time and
# appends one row per call to COSIGT_TIME_LOG (id, wall s, user s, system s, peak RSS KiB, exit) and the command line to
# COSIGT_TIME_LOG.cmd (id, command), so every COSIGT step is measured as the impg steps are.
set -euo pipefail
L=${COSIGT_TIME_LOG:?COSIGT_TIME_LOG not set}
[ "${1:-}" = exec ] || exec /usr/bin/apptainer "$@"
id=$(date +%s%N).$$
printf '%s\t%s\n' "$id" "$(printf '%s ' "$@" | tr '\n\t' '  ')" >> "$L.cmd"
exec /usr/bin/time -a -o "$L" -f "$id\t%e\t%U\t%S\t%M\t%x" /usr/bin/apptainer "$@"
