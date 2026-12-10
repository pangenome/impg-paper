# Shared settings for the --syng-max-chain-gap sweep (sourced by every script). Host: octopus01.
[ "$(hostname -s)" = octopus01 ] || { echo "config.sh: run on octopus01, not $(hostname -s)" >&2; exit 1; }
# SET=yeast11: 11 haplotypes (2026-12-08). SET=yeast11-cer: the 6 S. cerevisiae haplotypes, PAFs filtered to them (2026-12-09).
SET=${SET:-yeast11}
case $SET in yeast11) W=/tmp/impg-paper/syng-chain-gap ;; yeast11-cer) W=/tmp/impg-paper/syng-chain-gap-cer ;; *) echo "config.sh: unknown SET=$SET" >&2; exit 1 ;; esac
S=$W/scripts
D=$W/data
IMPG=$W/bin/impg
IMPG_COMMIT=$(cat $W/bin/COMMIT)
FA=$D/$SET.fa
SYNG=$D/syng/$SET.syng
WIN=$D/windows.tsv
GAPS="1 500 1000 2000 3000 5000 7500 10000 15000 20000 30000 50000 100000"
MODES="default raw"
P=16
TS="taskset -c 0-31"
export TMPDIR=$W/tmp
mkdir -p $TMPDIR
log() { echo "[$(TZ=America/Phoenix date '+%F %T %Z')] $*"; }
