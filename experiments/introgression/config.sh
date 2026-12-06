# Shared settings for the introgression test (sourced by every script). Runs on octopus01 only.
[ "$(hostname -s)" = octopus01 ] || { echo "config.sh: run on octopus01, not $(hostname -s)" >&2; exit 1; }
W=/tmp/impg-paper/introgression
DEPS=$W/deps/prefix
IMPG_COMMIT=a4ea770
IMPG_SRC=$W/impg-$IMPG_COMMIT
IMPG=$W/target/release/impg
LAMBDA=lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235
FA=$W/input/yeast11.fa
# cores 32-47 only: another agent uses 0-31
TS="taskset -c 32-47"
T=16
export TMPDIR=$W/tmp
mkdir -p $W $TMPDIR
log() { echo "[$(date '+%F %T %Z')] $*"; }
# octopus01 has no /usr/bin/time: GNU time 1.9 from the Guix store
GTIME=/gnu/store/310psr9h9kzzd4lbssxrzjg53zhqjxrq-time-1.9/bin/time
# logs in MST (the laptop time zone, -0700); octopus01 runs in UTC
export TZ=MST7
