# Shared settings of syng-seed-defaults (can one walk seed per syncmer and walk anchors 3 become impg defaults, and with which filter). Runs on lambda01.
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
W=$Y/ci-tmp/syng-seed-defaults                                # this experiment's work directory
S=$Y/ci-tmp/syng-vs-paf-settings                              # sub48 regions, minimap2 truth, SYNG index, scoring scripts (read only)
CH=$Y/ci-tmp/syng-cap-human                                   # human regions, PAF truth run, copy truth (read only)
GH=$Y/ci-tmp/genotype-human                                   # human SYNG indexes, COSIGT PAFs, partitions (read only)
FA48=$Y/ci-tmp/sub48/input/sub48.fa
SPECIES=$Y/ci-tmp/sub48/input/sub48.species.tsv
BASE=$Y/impg-9d150ec/target/release/impg                      # impg main 9d150ec
FIX=$Y/impg-syng-missing/target/release/impg                  # impg fix/syng-missing-pairs 3bb2a37: one walk seed per query syncmer
NEW=$Y/impg-seed-defaults/target/release/impg                 # impg exp/syng-seed-defaults 3232a52: 3bb2a37 + scaffold flank de62091
RATIO=$Y/impg-chain-ratio/target/release/impg                 # impg feat/syng-min-chain-ratio 5a666f2 (3bb2a37 + --syng-min-chain-ratio on the ratio alone)
RULE=$Y/impg-chain-rule/target/release/impg                   # the same branch at 667353b: ratio, 5 kb and query cover
TILED=$Y/impg-chain-rule-tiled/target/release/impg            # exp/syng-chain-rule-tiled ff28454: RULE with 3bb2a37 reverted (one walk seed every WALK syncmers, as main)
ADAPT=$Y/impg-syng-adaptive/target/release/impg                 # exp/syng-adaptive 9042ca6: TILED + --syng-seed-rescue-anchors (second search for haplotypes without a homolog)
SECOND=$Y/impg-second-search/target/release/impg              # impg feat/syng-second-search b9b09a4 (the PR): 4 then 3 and the filter as defaults, on main c9625d7
DOWN=$Y/impg-search-down/target/release/impg                  # impg exp/syng-search-down: SECOND + searches with one syncmer less each, down to --syng-seed-rescue-anchors
CORES=64-127,192-255
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/logs $W/human/runs $W/yeast/runs
