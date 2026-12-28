#!/usr/bin/env bash
# The other scans of the tune regions with the tables without single reads, a scan that fails is named in the log and the others go on.
set -uxo pipefail
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/depth; n=$1; cd "$D/scripts"; t="$D/tables"
r() { o=$1; shift; if "$@" > "$t/$o.tmp"; then mv "$t/$o.tmp" "$t/$o"; else echo "FAILED $o"; fi; }
for i in impgd impgw; do r comb.$i.tsv python comb.py $i "$n"; r comb.loo.$i.tsv python comb.py $i "$n" loo; r pp3.$i.tsv python pp3.py $i "$n"; done
r dec.impgw.tsv python dec.py impgw "$n"; r dec.loo.impgw.tsv python dec.py impgw "$n" loo
r pdepth.impgd.tsv python pdepth.py impgd "$n"; r pdepth.loo.impgd.tsv python pdepth.py impgd "$n" loo
r rob.impgd.tsv python rob.py impgd "$n"; r rob.loo.impgd.tsv python rob.py impgd "$n" loo
r nbin.impgd.tsv python nbin.py impgd "$n"; r post.impgd.tsv python post.py impgd "$n"; r loo.impgd.tsv python loo.py impgd "$n"
r eps.impgd.tsv python eps.py impgd "$n"; r eps.loo.impgd.tsv python eps.py impgd "$n" loo
r leff.impgd.tsv python leff.py impgd "$n"; r leff.loo.impgd.tsv python leff.py impgd "$n" loo
r leff3.impgd.tsv python leff3.py impgd "$n"; r leff3.loo.impgd.tsv python leff3.py impgd "$n" loo
r mix.impgd.tsv python mix.py impgd "$n"; r mix.loo.impgd.tsv python mix.py impgd "$n" loo
r absent.impgd.30X.tsv python absent.py impgd cmrg-hprc "$n"; r err.impgd.tsv python err.py impgd "$n"; r why4.impgd.tsv python why4.py impgd "$n"
r pp.impgd.tsv python pp.py impgd "$n"; r pp2.impgd.tsv python pp2.py impgd "$n"
r nearv.impgd.tsv python nearv.py impgd "$n"
