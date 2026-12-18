# Sets A, the impg query arguments of genotype-human/27-impg-graph-rebuild.sh for region $1 (sourced after config.sh).
r=$1; C=${r%%_*}; x=${r#*_}; ST=${x%_*}; EN=${x#*_}; R=$GH/cosigt-run/results
A=(-a "$R/minimap2/$C/$C.paf.gz" -i "$F/impg-index/$C.impg" -r "grch38#1#$C:$ST-$EN" -d 200000
   --subset-sequence-list "$F/graph/$r/subset.txt" --sequence-files "$PART/$C.fa.gz" "$GH/graph-ref/$C.grch38.fa.gz")
