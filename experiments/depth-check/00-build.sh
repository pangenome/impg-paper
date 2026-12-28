#!/usr/bin/env bash
# Copies the scripts of this folder to octopus01 and compiles the C++ programs there (g++ 8.3.0).
# Usage: bash 00-build.sh   (on the laptop)
set -euxo pipefail
cd "$(dirname "$0")"
W=/moosefs/guarracino/tmp/impg-paper/depth-check
rsync -rt --include='*.sh' --include='*.py' --exclude='*' ./ octopus01:$W/scripts/
rsync -rt --include='*.cpp' --include='*.h' --exclude='*' ./ octopus01:$W/src/
ssh octopus01 "cd $W/src && for p in mask claims compare why kmers; do g++ -O3 -std=c++17 -Wall -Wextra -static -o ../bin/\$p \$p.cpp || exit 1; done; g++ --version | head -1; ls -l ../bin"
