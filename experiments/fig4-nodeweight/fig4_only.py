#!/usr/bin/env python3
"""Draw only Fig. 4 with the code of experiments/figures/plot_figures.py (its setup up to the Fig. 2 block, the contig lengths of the
Fig. 3 block, and the Fig. 4 block), so that the other panels' inputs are not needed. Usage: fig4_only.py DATA_DIR OUT_DIR"""
import os, re
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures', 'plot_figures.py')).read()
head = src[:src.index('# Fig. 2:')]
fig4 = src[src.index('# Fig. 4:'):src.index('# Fig. 5:')]
lens = [re.search(rf'\n({v} = .*)\n', src).group(1) for v in ('fai', 'clen')]   # contig lengths, as in the Fig. 3 block
exec(compile(head + '\n'.join(lens) + '\n' + fig4, 'plot_figures.py (Fig. 4 only)', 'exec'))
