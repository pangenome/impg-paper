#!/usr/bin/env bash
# One attempt on a gene set: genotype-infer with the experimental build (IMPG_EXP_* variables select a rule, see README)
# and EXTRA options, then score A and QV of that attempt alone. Writes $R/attempts/SET.NAME.done with the exit status.
# Usage: 06-attempt.sh NAME SET 'VAR=VALUE ...' [EXTRA genotype-infer OPTIONS...]   (VAR list may be empty: '')
set -euxo pipefail
source "$(dirname "$0")/config.sh"
NAME=$1; SET=$2; ENVS=$3; shift 3
mkdir -p "$R/attempts"
log "start attempt $SET.$NAME: environment '$ENVS', options $*"
env $ENVS bash "$RS/02-infer-genes.sh" "$NAME" "$SET" "$R/impg-exp/target/release/impg" "$@"
bash "$RS/04-score-genes.sh" "$SET" "$NAME" "impg=$R/infer/$SET.$NAME/SAMPLE.mosaic.tsv"
log "end attempt $SET.$NAME"
echo 0 > "$R/attempts/$SET.$NAME.done"
