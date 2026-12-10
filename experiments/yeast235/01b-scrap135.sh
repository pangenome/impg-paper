#!/usr/bin/env bash
# Step 1b: build the paper input scrap135.fa from 135 of the 142 ScRAP strains (O'Donnell et al. 2023, Supp. Table 1,
# scrap.supp_table1.tsv), downloaded from GenBank by assembly accession (user 2026-12-10); SGDref and 6 contig-level
# public assemblies are left out (EXCLUDE below, user 2026-12-10). One set of sequences per
# strain: the HP1 and HP2 rows of the 21 strains with "diploid assemblies", else the "haploid/collapsed assemblies" row,
# also for the 13 triploid/tetraploid strains (their *_HP files are not T2T and mix haplotypes).
# Source: NCBI FTP when NCBI has the accession version of the table, else the ENA WGS set (NCBI lacks the 21 HP1 sets).
# Names: SAMPLE#HAP#CONTIG, SAMPLE = standardized_name, HAP = 0 collapsed, 1 HP1, 2 HP2, CONTIG = chrI..chrXVI or chrMT
# when the record names one chromosome per contig, else the GenBank accession.
# Outgroups (user 2026-12-10): the 20 strains of other Saccharomyces species of ScRAP Supp. Table 4 with a GenBank
# assembly (outgroups.accessions.tsv; DG1768 has none), SAMPLE = strain, HAP = 0, into outgroups.fa. Aligners use
# scrap135-outgroups.fa, the concatenation of both.
set -euxo pipefail
export TZ=America/Phoenix
source "$(dirname "$0")/config.sh"
TABLE=$HERE/scrap.supp_table1.tsv
OGTABLE=$HERE/outgroups.accessions.tsv
OUT=$ROOT/input
RAW=$OUT/scrap142-raw
OGRAW=$OUT/outgroups-raw
mkdir -p "$RAW" "$OGRAW"
log "inputs: table $TABLE (sha256 $(sha256sum "$TABLE" | cut -d' ' -f1)), outgroups $OGTABLE (sha256 $(sha256sum "$OGTABLE" | cut -d' ' -f1)), raw downloads $RAW and $OGRAW, outputs $OUT/scrap135.fa, $OUT/outgroups.fa, $OUT/scrap135-outgroups.fa"

# 1. Select the assemblies. CEN.PK113-7D has GenBank records CP022966-CP022981 instead of an assembly accession in the
# table: NCBI links CP022966 to assembly GCA_002885995.1, and step 3 checks that its chromosomes are those records.
python3 -I - "$TABLE" > "$RAW/selection.tsv" <<'EOF'
import csv, sys, collections
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t'))
# Strains left out (user 2026-12-10). SGDref is S288C again (R64): the S288C assembly of Yue 2017 has 28 of 32
# telomeres (SGDref 21) and the 11-copy CUP1 array (SGDref 2). The other 6 are contig-level public assemblies that ScRAP
# curated (mitochondria, rDNA and redundant contigs removed) without depositing the curated version.
EXCLUDE = {'SGDref': 'same strain as S288C, less complete', **{s: 'contig-level public assembly, ScRAP curated version not public' for s in ('L1374', 'RM11', 'UWOPS052272', 'UWOPS837873', 'W303', 'YPS606')}}
by = collections.defaultdict(list)
for r in rows:
    if r['standardized_name'] in EXCLUDE: print(f'exclude strain {r["standardized_name"]} ({r["assembly"]}): {EXCLUDE[r["standardized_name"]]}', file=sys.stderr); continue
    by[r['standardized_name']].append(r)
print('strain\thap\tassembly\taccession\twgs\texpected_size\tploidy\tspecies')
n = collections.Counter()
for s, rs in by.items():
    hp = sorted((r for r in rs if r['assembly.type'] == 'diploid assemblies'), key=lambda r: r['assembly'])
    col = [r for r in rs if r['assembly.type'] == 'haploid/collapsed assemblies']
    drop = [r['assembly'] for r in rs if r not in hp and r not in col]
    if hp:
        assert [r['assembly'] for r in hp] == [s + '_HP1', s + '_HP2'], (s, hp)
        sel = [(1, hp[0]), (2, hp[1])]
        drop += [r['assembly'] for r in col]
        n['phased strains'] += 1
    else:
        assert len(col) == 1, (s, len(col))
        sel = [(0, col[0])]
        n['collapsed strains'] += 1
    for d in drop: print(f'drop {d}: {"collapsed of a phased strain" if hp else "polyploid _HP file"}', file=sys.stderr)
    n['dropped rows'] += len(drop)
    for hap, r in sel:
        f = [x.strip() for x in r['assembly_accession'].split(';')]
        acc, wgs = (f[1], f[0]) if len(f) == 2 else (('GCA_002885995.1', 'NA') if f[0] == 'CP022966-CP022981' else (f[0], 'NA'))
        assert acc.startswith('GCA_'), (s, f)
        print(s, hap, r['assembly'], acc, wgs, r['assembly_size'], r['ploidy'], 'Saccharomyces cerevisiae', sep='\t')
        n['assemblies'] += 1; n['bp'] += int(r['assembly_size'])
print(f'table rows {len(rows)}, strains {len(by)}, ' + ', '.join(f'{k} {v}' for k, v in n.items()), file=sys.stderr)
assert len(by) == 142 - len(EXCLUDE) and n['assemblies'] == 156 and n['phased strains'] == 21 and n['dropped rows'] == 197 - len(EXCLUDE) - 156
EOF
log "selected $(($(wc -l < "$RAW/selection.tsv") - 1)) assemblies"

# 2. Download. NCBI first: the dataset report says which accession versions NCBI has, whether they are current, and
# their total length (the expected size of the outgroups).
ncbi_report() {  # RAW ACCESSIONS...
  local raw=$1; shift
  curl -fsS --retry 5 -o "$raw/ncbi.dataset_report.json" \
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/$(echo "$@" | tr ' ' ,)/dataset_report?page_size=1000&filters.assembly_version=all_assemblies"
  python3 -I -c 'import json, sys; [print(r["accession"], r["current_accession"], r["assembly_info"]["assembly_status"], r["assembly_stats"]["total_sequence_length"], sep="\t") for r in json.load(open(sys.argv[1]))["reports"]]' \
    "$raw/ncbi.dataset_report.json" > "$raw/ncbi.versions.tsv"
  awk '$1 != $2 || $3 != "current"' "$raw/ncbi.versions.tsv" | tee "$raw/ncbi.not-current.tsv"
  log "$raw: NCBI has $(wc -l < "$raw/ncbi.versions.tsv") of $# accession versions, $(wc -l < "$raw/ncbi.not-current.tsv") not current"
}
download() {  # RAW, with RAW/selection.tsv
  local RAW=$1
  tail -n +2 "$RAW/selection.tsv" | while IFS=$'\t' read -r strain hap asm acc wgs size ploidy species; do
    d=$RAW/$asm; mkdir -p "$d"
    if grep -q -P "^$acc\t" "$RAW/ncbi.versions.tsv"; then
      url=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/${acc:4:3}/${acc:7:3}/${acc:10:3}
      p=$(curl -fsS --retry 5 "$url/" | grep -o "${acc}_[^/\"]*" | sort -u)
      [ "$(echo "$p" | wc -l)" -eq 1 ] && [ -n "$p" ] || { log "$asm: $acc has not one NCBI FTP directory: '$p'"; exit 1; }
      for f in genomic.fna.gz assembly_report.txt; do
        [ -s "$d/${p}_$f" ] || curl -fsS --retry 5 -o "$d/${p}_$f" "$url/$p/${p}_$f"
      done
      curl -fsS --retry 5 "$url/$p/md5checksums.txt" | grep -E "/${p}_(genomic.fna.gz|assembly_report.txt)$" | sed "s#\./${p}#${p}#" > "$d/md5checksums.txt"
      [ "$(wc -l < "$d/md5checksums.txt")" -eq 2 ] || { log "$asm: md5checksums.txt lacks the two files"; exit 1; }
      (cd "$d" && md5sum -c --quiet md5checksums.txt)
      echo -e "ncbi\t$d/${p}_genomic.fna.gz\t$d/${p}_assembly_report.txt" > "$d/source.tsv"
    else
      # ENA: the assembly XML must name this accession version and the WGS set of the table
      curl -fsS --retry 5 -o "$d/$acc.xml" "https://www.ebi.ac.uk/ena/browser/api/xml/$acc"
      got=$(grep -o -P '<ASSEMBLY accession="\K[^"]+' "$d/$acc.xml")
      set_=$(grep -o -P '<PREFIX>\K[^<]+' "$d/$acc.xml")$(grep -o -P '<VERSION>\K[^<]+' "$d/$acc.xml")
      latest=$(curl -fsS --retry 5 "https://www.ebi.ac.uk/ena/browser/api/xml/${acc%.*}" | grep -o -P '<ASSEMBLY accession="\K[^"]+')
      [ "$got" = "$acc" ] && [ "$set_" = "$wgs" ] || { log "$asm: ENA XML gives $got and WGS set $set_, table $acc and $wgs"; exit 1; }
      [ "$latest" = "$acc" ] || log "$asm: ENA latest version is $latest, table $acc"
      f=$d/$wgs.fasta.gz; p3=${wgs:0:3}
      [ -s "$f" ] || curl -fsS --retry 5 -o "$f" "http://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/${p3,,}/$wgs.fasta.gz"
      echo -e "ena\t$f\tNA" > "$d/source.tsv"
    fi
    gzip -t "$(cut -f2 "$d/source.tsv")"
    log "$asm ($strain#$hap, $acc): $(cut -f1 "$d/source.tsv"), $(stat -c %s "$(cut -f2 "$d/source.tsv")") bytes"
  done
  log "$RAW downloads: $(tail -n +2 "$RAW/selection.tsv" | cut -f3 | while read -r a; do cut -f1 "$RAW/$a/source.tsv"; done | sort | uniq -c | paste -sd' ')"
}
ncbi_report "$RAW" $(tail -n +2 "$RAW/selection.tsv" | cut -f4)
download "$RAW"
# Outgroups: all must be current GenBank assemblies at NCBI; expected size = NCBI total sequence length
ncbi_report "$OGRAW" $(tail -n +2 "$OGTABLE" | cut -f3)
{ echo -e 'strain\thap\tassembly\taccession\twgs\texpected_size\tploidy\tspecies'
  tail -n +2 "$OGTABLE" | while IFS=$'\t' read -r strain species acc note; do
    size=$(awk -v a="$acc" '$1 == a && $1 == $2 && $3 == "current" {print $4}' "$OGRAW/ncbi.versions.tsv")
    [ -n "$size" ] || { log "outgroup $strain: $acc is not a current NCBI assembly"; exit 1; }
    echo -e "$strain\t0\t$strain\t$acc\tNA\t$size\tNA\t$species"
  done; } > "$OGRAW/selection.tsv"
log "outgroups: $(($(wc -l < "$OGRAW/selection.tsv") - 1)) assemblies, $(tail -n +2 "$OGRAW/selection.tsv" | cut -f8 | sort | uniq -c | paste -sd, | tr -s ' ')"
download "$OGRAW"

# 3. Name and concatenate. Chromosome from the NCBI assembly report (Assigned-Molecule of assembled molecules) or from
# the submitter name of the contig (ScRAP: chrI, chrVII_2 for the 2nd contig of chrVII, chrVIII_chrXVI for a
# rearranged chromosome). Contigs without either keep their GenBank accession. Mitochondria become chrMT. Plasmids
# (the 2-micron of CEN.PK113-7D) are dropped: ScRAP counts 16 contigs for that assembly. Observed nuclear size (all
# kept contigs except chrMT) must equal assembly_size of the table, except for the 6 contig-level public assemblies
# below, which ScRAP curated after download: their GenBank records are larger by exactly the length of their
# mitochondrial, rDNA-only and small redundant contigs minus 5,000 bp per scaffold gap (FastGA against S288C,
# 2026-12-10). We keep their GenBank contigs and pin the observed sizes, so any other difference still fails.
# Outgroups: the FASTA length without mitochondria (dropped plasmids included) must equal the NCBI total sequence length,
# which counts the Primary Assembly unit only.
build() {  # PREFIX RAW SCOPE(nuclear|all) HAPLOTYPES
python3 -I - "$2/selection.tsv" "$2" "$OUT" "$1" "$3" <<'EOF'
import csv, gzip, hashlib, re, sys, collections
sel, raw, out, prefix, scope = sys.argv[1:]
ROMAN = 'I II III IV V VI VII VIII IX X XI XII XIII XIV XV XVI'.split()
CHR = re.compile(r'^chr(%s)(_chr(%s))*(_\d+)?$' % ('|'.join(ROMAN), '|'.join(ROMAN)))
def fasta(path):
    name, seq = None, []
    for line in gzip.open(path, 'rt'):
        if line.startswith('>'):
            if name: yield name, ''.join(seq)
            name, seq = line[1:].strip(), []
        else: seq.append(line.strip())
    if name: yield name, ''.join(seq)
fa = open(f'{out}/{prefix}.fa', 'w')
man = open(f'{out}/{prefix}.manifest.tsv', 'w')
ctg = open(f'{out}/{prefix}.contigs.tsv', 'w')
man.write('strain\thap\tspecies\tassembly\taccession\tsource\texpected_size\tobserved_size\tobserved_nuclear_size\tcontigs\tchromosome\tchromosome_fragment\trearranged\tmitochondrion\tunassigned\tdropped\tsha256\n')
ctg.write('name\tgenbank\tsubmitter_name\tcategory\tlength\n')
bad, tot = [], collections.Counter()
for r in csv.DictReader(open(sel), delimiter='\t'):
    src, fpath, rep = open(f'{raw}/{r["assembly"]}/source.tsv').read().rstrip('\n').split('\t')
    info = {}  # GenBank accession -> (submitter name, role, molecule, molecule type)
    if src == 'ncbi':
        for l in open(rep):
            if l.startswith('#'): continue
            f = l.rstrip('\n').split('\t')
            if f[4] != 'na': info[f[4]] = (f[0], f[1], f[2], f[3])
    seqs, allbp = {}, 0
    for h, s in fasta(fpath):
        allbp += len(s)
        acc = h.split()[0].split('|')[-1]
        if src == 'ena': info[acc] = (re.search(r'contig: (\S+)', h).group(1), 'unplaced-scaffold', 'na', 'na')
        seqs[acc] = s
    assert set(seqs) == set(info), (r['assembly'], 'FASTA and report differ', set(seqs) ^ set(info))
    if r['strain'] == 'CENPK1137D':
        got = sorted(a.split('.')[0] for a, i in info.items() if i[3] == 'Chromosome')
        assert got == [f'CP0229{n}' for n in range(66, 82)], got
    names, n = {}, collections.Counter()
    for acc, (sub, role, mol, typ) in info.items():
        if typ == 'Plasmid': n['dropped'] += 1; print(f'{r["assembly"]}: drop {acc} ({sub}, plasmid, {len(seqs[acc])} bp)', file=sys.stderr); continue
        if typ == 'Mitochondrion': name, cat = 'chrMT', 'mitochondrion'
        elif typ == 'Chromosome': name, cat = 'chr' + (ROMAN[int(mol) - 1] if mol.isdigit() else mol), 'chromosome'
        elif CHR.match(sub): name, cat = sub, ('rearranged' if sub.count('chr') > 1 else 'chromosome_fragment' if re.search(r'_\d+$', sub) else 'chromosome')
        else: name, cat = acc, 'unassigned'
        assert typ in ('na', 'Chromosome', 'Mitochondrion') and (cat != 'chromosome' or name[3:] in ROMAN), (r['assembly'], acc, sub, typ)
        names[acc] = [name, cat, sub]
    dup = collections.Counter(v[0] for v in names.values())
    for acc, v in names.items():
        if dup[v[0]] > 1:
            assert v[0] == 'chrMT', (r['assembly'], v)  # only the 3 mitochondrial contigs of W303 share a name
            v[0] = f'chrMT_{acc}'
    nuc = 0
    for acc, (name, cat, sub) in names.items():
        s = seqs[acc]; n[cat] += 1
        if cat != 'mitochondrion': nuc += len(s)
        fa.write(f'>{r["strain"]}#{r["hap"]}#{name}\n' + '\n'.join(s[i:i+80] for i in range(0, len(s), 80)) + '\n')
        ctg.write(f'{r["strain"]}#{r["hap"]}#{name}\t{acc}\t{sub}\t{cat}\t{len(s)}\n')
    obs = sum(len(seqs[a]) for a in names)
    sha = hashlib.sha256(open(fpath, 'rb').read()).hexdigest()
    cats = ['chromosome', 'chromosome_fragment', 'rearranged', 'mitochondrion', 'unassigned', 'dropped']
    man.write('\t'.join(map(str, [r['strain'], r['hap'], r['species'], r['assembly'], r['accession'], src, r['expected_size'], obs, nuc, len(names)] + [n[c] for c in cats] + [sha])) + '\n')
    print(f'{r["strain"]}#{r["hap"]} {r["assembly"]} {r["accession"]} {src}: {len(names)} contigs (' + ', '.join(f'{c} {n[c]}' for c in cats) + f'), nuclear {nuc} bp, all records {allbp} bp, expected {r["expected_size"]} bp ({scope})', file=sys.stderr)
    if scope == 'all':
        if allbp - (obs - nuc) != int(r['expected_size']): bad.append(f'{r["assembly"]} {r["accession"]}: records without mitochondria {allbp - (obs - nuc)} bp, NCBI {r["expected_size"]} bp')
    elif nuc != int(r['expected_size']): bad.append(f'{r["assembly"]} {r["accession"]}: observed nuclear {nuc} bp, table {r["expected_size"]} bp, difference {nuc - int(r["expected_size"])} bp')
    tot.update(n); tot['assemblies'] += 1; tot['bp'] += obs; tot['nuclear bp'] += nuc
print('total: ' + ', '.join(f'{k} {v}' for k, v in tot.items()), file=sys.stderr)
for b in bad: print('SIZE MISMATCH ' + b, file=sys.stderr)
sys.exit(f'{len(bad)} size mismatches' if bad else 0)
EOF
finish "$1" "$4"
}
finish() {  # PREFIX HAPLOTYPES: index, list haplotypes, check counts and unique names
  samtools faidx "$OUT/$1.fa"
  cut -f1 "$OUT/$1.fa.fai" | cut -d'#' -f1,2 | uniq > "$OUT/$1.haplotypes.txt"
  [ "$(sort -u "$OUT/$1.haplotypes.txt" | wc -l)" -eq "$2" ] && [ "$(cut -f1 "$OUT/$1.fa.fai" | sort | uniq -d | wc -l)" -eq 0 ]
  sha256sum "$OUT/$1.fa" | tee "$OUT/$1.fa.sha256"
  log "$1.fa: $(wc -l < "$OUT/$1.haplotypes.txt") haplotypes, $(wc -l < "$OUT/$1.fa.fai") contigs, $(awk '{s+=$2} END{print s}' "$OUT/$1.fa.fai") bp"
}
build scrap135 "$RAW" nuclear 156
build outgroups "$OGRAW" all 20
cat "$OUT/scrap135.fa" "$OUT/outgroups.fa" > "$OUT/scrap135-outgroups.fa"
finish scrap135-outgroups 176
