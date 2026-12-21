# Shared settings of syng-offtarget-fixes (SYNG off-target fixes: scaffold-mass floor with flanks, seed frequency filters). Runs on lambda01.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$Y/ci-tmp/syng-offtarget-fixes                              # this experiment's work directory
FLANK=$Y/impg-scaffold-flank/target/release/impg              # impg feat/syng-scaffold-flank de62091 (floor read past the query edges)
FLOOR=$Y/impg-scaffold-mass/target/release/impg               # impg feat/syng-min-scaffold-mass 6b3c7e9 (floor inside the query only)
Y11=$Y/ci-tmp/window-offtarget-9d150ec/data                   # yeast11 FASTA and SYNG index (window-offtarget)
Y11W=$Y/ci-tmp/window-offtarget-scaffold-mass                 # yeast11 windows.tsv, queries.tsv and FastGA beds (window-offtarget c4a2e65)
S=$Y/ci-tmp/syng-vs-paf-settings                              # sub48 regions, truth and SYNG index (syng-vs-paf-settings), read only
FA48=$Y/ci-tmp/sub48/input/sub48.fa
CORES=64-127
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/logs $W/y11 $W/s48/runs
