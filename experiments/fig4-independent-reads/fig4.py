#!/usr/bin/env python3
"""Draw Fig. 4 as experiments/fig4-nodeweight/fig4_only.py (Fig. 4 block of experiments/figures/plot_figures.py, unchanged),
with GENOTYPE_SAMPLE set to the sample given here instead of 'sra.AIS'. Usage: fig4.py DATA_DIR OUT_DIR SAMPLE"""
import os, re, sys
sample = sys.argv.pop(3)
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures', 'plot_figures.py')).read()
old = "GENOTYPE_SAMPLE = 'sra.AIS'"
if src.count(old) != 1: sys.exit(f'plot_figures.py: expected one "{old}", found {src.count(old)}')
src = src.replace(old, f"GENOTYPE_SAMPLE = '{sample}'")
head = src[:src.index('# Fig. 2:')]
fig4 = src[src.index('# Fig. 4:'):src.index('# Fig. 5:')]
lens = [re.search(rf'\n({v} = .*)\n', src).group(1) for v in ('fai', 'clen')]
exec(compile(head + '\n'.join(lens) + '\n' + fig4, 'plot_figures.py (Fig. 4 only)', 'exec'))
