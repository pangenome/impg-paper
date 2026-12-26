set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new
for a in impgd impgw; do taskset -c 64-127,192-255 nice python3 -I maskall.py prep sv-hgsvc $a 10 > mask/prep.sv-hgsvc.$a.log 2>&1 & done; wait
while pgrep -u guarracino -f '^python3 -I maskall.py prep' > /dev/null; do sleep 5; done
tail -qn1 mask/prep.*.log
taskset -c 64-127,192-255 nice python3 -I maskall.py classify > maskall.txt 2> maskall.err; echo mask done
