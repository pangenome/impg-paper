#!/usr/bin/env bash
# Conda env on octopus07: mumemto 1.4.2 (bioconda), GNU time, curl; Shredtools v0.2.0 (3962c32, 2026-12-18) from GitHub (bioconda has only 0.1.0)
set -euxo pipefail
source $(dirname $0)/config.sh
mkdir -p $R
log "env create $ENV"
/moosefs/guarracino/miniconda3/bin/conda create -y -p $ENV -c conda-forge -c bioconda python=3.11 mumemto=1.4.2 time curl pip pysam tqdm matplotlib numpy
$ENV/bin/pip install --no-deps git+https://github.com/vikshiv/shredtools@v0.2.0
$ENV/bin/shredtools -h | head -5
$ENV/bin/python -c "import importlib.metadata as m; print('shredtools', m.version('shredtools'), 'mumemto', m.version('mumemto'), 'numpy', m.version('numpy'))"
$ENV/bin/time --version
log done
