#!/usr/bin/env bash
# fit.cpp with one constant changed by minus and plus 30 percent: fits/NAME/fit, and fits/list (name, parameter, value, inputs, 1 = the fits of the reads change too)
set -euxo pipefail
cd "$(dirname "$0")"; mkdir -p fits; : > fits/list
make() { # NAME PARAMETER VALUE INPUTS READS OLD NEW [OLD NEW]
  local n=$1 p=$2 v=$3 i=$4 r=$5; shift 5; mkdir -p "fits/$n"; cp rule/fit.cpp "fits/$n/fit.cpp"
  while [ $# -gt 0 ]; do python3 - "fits/$n/fit.cpp" "$1" "$2" <<< 'import sys; f, a, b = sys.argv[1:]; s = open(f).read(); assert s.count(a) == 1; open(f, "w").write(s.replace(a, b))'; shift 2; done
  g++ -O3 -march=haswell -std=c++17 -o "fits/$n/fit" "fits/$n/fit.cpp"; echo "$n $p $v $i $r" >> fits/list; }
G=impgd,impgw; A=$G,syng
make base base - $A 1
make mismatch- MISMATCH 1.4 $G 1 "MISMATCH = 2," "MISMATCH = 1.4,"; make mismatch+ MISMATCH 2.6 $G 1 "MISMATCH = 2," "MISMATCH = 2.6,"
make base- BASE 0.28 $G 1 "BASE = 0.4," "BASE = 0.28,"; make base+ BASE 0.52 $G 1 "BASE = 0.4," "BASE = 0.52,"
make absent- ABSENT 2.1 syng 1 "ABSENT = 3;" "ABSENT = 2.1;"; make absent+ ABSENT 3.9 syng 1 "ABSENT = 3;" "ABSENT = 3.9;"
make broken- BROKEN 2.8 $A 1 "OPEN = 4," "OPEN = 2.8," "exp(-4.)" "exp(-2.8)"; make broken+ BROKEN 5.2 $A 1 "OPEN = 4," "OPEN = 5.2," "exp(-4.)" "exp(-5.2)"
make near- NEAR 70 $A 1 "NEAR = 100," "NEAR = 70,"; make near+ NEAR 130 $A 1 "NEAR = 100," "NEAR = 130,"
make far- FAR 700 $A 1 "FAR = 1000;" "FAR = 700;"; make far+ FAR 1300 $A 1 "FAR = 1000;" "FAR = 1300;"
make read- READ 105 $A 0 "READ = 150," "READ = 105,"; make read+ READ 195 $A 0 "READ = 150," "READ = 195,"
make insert- INSERT 315 $A 0 "INSERT = 450," "INSERT = 315,"; make insert+ INSERT 585 $A 0 "INSERT = 450," "INSERT = 585,"
make step- STEP 21 $A 0 "STEP = 30," "STEP = 21,"; make step+ STEP 39 $A 0 "STEP = 30," "STEP = 39,"
