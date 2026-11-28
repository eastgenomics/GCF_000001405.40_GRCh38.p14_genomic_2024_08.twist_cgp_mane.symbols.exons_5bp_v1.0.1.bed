#!/usr/bin/env bash
# Verify a Twist CGP MANE BED v1.0.1: the v1.0.0 BED plus the two TERT promoter hotspot windows.
#
# Usage:
#   test.sh v1.0.0.bed v1.0.1.bed tert_hotspots.tsv genome.fasta.gz mane.gff.gz twist_targets.bed twist_probes.bed [panel_v1.0.1.bed]
#   test.sh --selftest     # prove build.sh and these checks on a small fixture
#
# The layout of v1.0.0 sets the expected layout: 4 columns (chrom, start, end, transcript) or 6 columns
# (chrom, start, end, symbol, transcript, exon). tert_hotspots.tsv holds the hotspot rows in the 6-column
# layout; for a 4-column BED they are cut to columns 1-3 and 5.
# genome.fasta.gz needs its .fai (and .gzi if bgzipped) alongside; the .fai also gives chromosome lengths.
# panel_v1.0.1.bed (6-column BEDs only) is the 4-column panel BED this file must match in columns 1-3 and 5.

set -uo pipefail
export LC_ALL=C
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

# TERT promoter hotspots from SOL-91 ("Updating of OPA hotspot rescue VCF"): 3 bp GRCh37 windows (1-based)
# centred on C228T (chr5:1295228) and C250T (chr5:1295250). GRCh38 = GRCh37 - 115 bp at this locus.
GRCH37_WINDOWS="1295227-1295229 1295249-1295251"
OFFSET=115
TERT_TX=NM_198253.3

PASS=0; FAIL=0
report() {  # report <exit-status> <description>
  if [ "$1" -eq 0 ]; then echo "  PASS  $2"; PASS=$((PASS+1))
  else                    echo "  FAIL  $2"; FAIL=$((FAIL+1)); fi
}

# Print a check's diagnostic lines indented under it
indent() { sed 's/^/        /'; }

run_checks() {
  local old=$1 new=$2 tert=$3 fasta=$4 mane=$5 targets=$6 probes=$7 panel=${8:-}
  local d ncol tcol nold nnew ntert ntx st tstrand tend
  d=$(mktemp -d -p "$WORK")
  PASS=0; FAIL=0

  ncol=$(head -1 "$old" | awk -F'\t' '{print NF}')
  if [ "$ncol" -eq 4 ]; then cut -f1-3,5 "$tert" > "$d/tert.bed"; tcol=4
  else cp "$tert" "$d/tert.bed"; tcol=5; fi
  ntert=$(wc -l < "$d/tert.bed")

  # 1. Removing the TERT rows gives back v1.0.0 byte for byte: nothing else changed
  grep -vxFf "$d/tert.bed" "$new" | cmp -s - "$old"
  report $? "1. v1.0.1 without the TERT hotspot rows is identical to v1.0.0"

  # 2. Each TERT row appears exactly once, and the file grew by exactly those rows
  nold=$(wc -l < "$old"); nnew=$(wc -l < "$new")
  awk 'NR==FNR {want[$0]; next} ($0 in want) {seen[$0]++}
       END {for (r in want) if (seen[r] != 1) {print "row present " seen[r]+0 " times: " r; bad=1}; exit bad}' \
    "$d/tert.bed" "$new" | indent
  st=${PIPESTATUS[0]}
  [ "$nnew" -eq $((nold + ntert)) ] || st=1
  report $st "2. each of the $ntert TERT hotspot rows present once; rows $nold -> $nnew"

  # 3. Same layout as v1.0.0: no header, every row has the same number of non-empty columns
  awk -F'\t' -v n="$ncol" '
    /^(#|track|browser)/ || NF != n {if (bad < 5) print "row " NR ": " NF " columns"; bad++; next}
    {for (i = 1; i <= NF; i++) if ($i == "") {if (bad < 5) print "row " NR ": column " i " empty"; bad++; break}}
    END {exit bad > 0}' "$new" | indent
  report "${PIPESTATUS[0]}" "3. no header; every row has $ncol non-empty tab-separated columns"

  # 4. Sorted as v1.0.0: chromosome in natural order (1-22, X, Y), then start, then end
  sort -c -s -k1,1V -k2,2n -k3,3n "$new" 2>&1 | indent
  report "${PIPESTATUS[0]}" "4. sorted by chromosome, start, end"

  # 5. Every chromosome is in the genome index and 0 <= start < end <= chromosome length
  awk -F'\t' 'NR==FNR {len[$1]=$2; next}
    !($1 in len) || !($2 >= 0 && $2 < $3 && $3 <= len[$1]) {if (bad < 5) print "row " FNR ": " $1 ":" $2 "-" $3; bad++}
    END {exit bad > 0}' "$fasta.fai" "$new" | indent
  report "${PIPESTATUS[0]}" "5. all intervals within GRCh38 chromosome bounds"

  # 6. No row appears twice
  sort "$new" | uniq -d | head -5 | indent
  [ -z "$(sort "$new" | uniq -d)" ]
  report $? "6. no duplicate rows"

  # 7. Same transcripts as v1.0.0 (TERT is a panel gene, so its transcript is already there),
  #    and the hotspot transcript is TERT's MANE Select transcript in MANE v1.4
  diff <(cut -f"$tcol" "$old" | sort -u) <(cut -f"$tcol" "$new" | sort -u) | indent
  st=${PIPESTATUS[0]}
  ntx=$(cut -f"$tcol" "$new" | sort -u | wc -l)
  zcat -f "$mane" | awk -F'\t' -v tx="$TERT_TX" '$3 == "mRNA" && $9 ~ ("transcript_id=" tx "(;|$)") && $9 ~ /;gene=TERT;/ && $9 ~ /tag=MANE Select/ {ok=1}
    END {exit !ok}' || st=1
  awk -F'\t' -v c="$tcol" -v tx="$TERT_TX" '$c != tx {print "TERT row with transcript " $c; bad=1} END {exit bad}' "$d/tert.bed" | indent
  [ "${PIPESTATUS[0]}" -eq 0 ] || st=1
  report $st "7. same $ntx transcripts as v1.0.0; hotspot rows use $TERT_TX, the TERT MANE Select transcript"

  # 8. The TERT rows are the GRCh37 windows moved by -115 bp, written as 0-based BED (start = 1-based start - 1)
  for w in $GRCH37_WINDOWS; do
    printf '5\t%d\t%d\n' $((${w%-*} - 1 - OFFSET)) $((${w#*-} - OFFSET))
  done > "$d/expected_coords"
  diff "$d/expected_coords" <(cut -f1-3 "$d/tert.bed") | indent
  report "${PIPESTATUS[0]}" "8. hotspot rows are GRCh37 chr5:${GRCH37_WINDOWS// /, } (1-based) minus $OFFSET bp, as BED $(awk '{printf "%s%s:%s-%s", (NR>1 ? ", " : ""), $1, $2, $3}' "$d/expected_coords")"

  # 9. Independent check on the liftover: the centre base of each GRCh38 window is G, the reference base of
  #    C228T and C250T (C>T on the TERT strand, G>A on the forward strand)
  st=0
  while IFS=$'\t' read -r c s e _; do
    seq=$(samtools faidx "$fasta" "$c:$((s + 1))-$e" | grep -v '^>' | tr -d '\n' | tr 'a-z' 'A-Z')
    echo "$c:$((s + 1))-$e = $seq (centre $c:$((s + 2)) = ${seq:1:1})" | indent
    [ "${#seq}" -eq 3 ] && [ "${seq:1:1}" = G ] || st=1
  done < "$d/tert.bed"
  report $st "9. centre base of each hotspot window is G in the GRCh38 reference"

  # 10. Both windows lie in the promoter: upstream of the TERT transcription start site and within 1 kb of it.
  #     NM_198253.3 is on the minus strand, so its TSS is its GFF end and upstream is higher coordinates.
  read -r tstrand tend < <(zcat -f "$mane" | awk -F'\t' -v tx="$TERT_TX" '$3 == "mRNA" && $9 ~ ("transcript_id=" tx "(;|$)") {print $7, $5; exit}')
  awk -F'\t' -v strand="${tstrand:-?}" -v tss="${tend:-0}" '
    {up = $2 + 1 - tss; print $1 ":" $2+1 "-" $3 " starts " up " bp upstream of the " strand " strand TSS at " tss
     if (strand != "-" || up < 1 || up > 1000) bad=1}
    END {exit bad}' "$d/tert.bed" | indent
  report "${PIPESTATUS[0]}" "10. hotspot windows lie within 1 kb upstream of the $TERT_TX TSS"

  # 11. The Twist CGP hg38 targets and probes cover every base of both windows (the Twist files use a chr prefix)
  st=0
  awk -F'\t' -v OFS='\t' '{print "chr" $1, $2, $3}' "$d/tert.bed" | sort -k1,1 -k2,2n > "$d/tert_chr.bed"
  for b in "$targets" "$probes"; do
    cut -f1-3 "$b" | sort -k1,1 -k2,2n > "$d/b.bed"
    bedtools coverage -a "$d/tert_chr.bed" -b "$d/b.bed" > "$d/cov"
    awk -v f="$(basename "$b")" '{print $1 ":" $2 "-" $3 " " $NF*100 "% covered by " f; if ($NF < 1) bad=1} END {exit bad}' "$d/cov" | indent
    [ "${PIPESTATUS[0]}" -eq 0 ] && [ -s "$d/cov" ] || st=1
  done
  report $st "11. Twist CGP hg38 targets and probes cover both hotspot windows"

  # 12. (6-column BED with its panel BED given) Columns 1-3 and 5 match the 4-column panel BED row for row
  if [ -n "$panel" ]; then
    cut -f1-3,5 "$new" | cmp -s - "$panel"
    report $? "12. columns 1-3 and 5 identical to $(basename "$panel")"
  fi

  echo "  -- $PASS passed, $FAIL failed"
  [ "$FAIL" -eq 0 ]
}

selftest() {
  local ok=0
  echo "#### 4-column layout (chrom, start, end, transcript)"
  selftest_layout 4 || ok=1
  echo
  echo "#### 6-column layout (chrom, start, end, symbol, transcript, exon)"
  selftest_layout 6 || ok=1
  echo
  [ "$ok" -eq 0 ] && echo "SELF-TEST OK" || echo "SELF-TEST FAILED"
  return "$ok"
}

selftest_layout() {  # selftest_layout <4|6>
  local n=$1 d=$WORK/fixture$1 here ok=0 cols=1-3,5
  [ "$n" -eq 6 ] && cols=1-6
  here=$(cd "$(dirname "$0")" && pwd)
  mkdir -p "$d"
  # Genome: chromosome 1 (1 kb) and chromosome 5 up to just past TERT, all N except G at the two hotspots
  awk 'BEGIN {
    print ">1"; for (i = 0; i < 1000; i += 50) print "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN"
    print ">5"; line = ""
    for (i = 1; i <= 1296000; i++) {
      line = line ((i == 1295113 || i == 1295135) ? "G" : "N")
      if (length(line) == 60) {print line; line = ""}
    }
    if (line != "") print line }' > "$d/genome.fa"
  samtools faidx "$d/genome.fa"
  printf '5\tBestRefSeq\tmRNA\t1253167\t1295068\t.\t-\t.\tID=rna-NM_198253.3;gene=TERT;tag=MANE Select;transcript_id=NM_198253.3\n' > "$d/mane.gff"
  printf 'chr5\t1294991\t1296625\tTERT_Promoter\n' > "$d/targets.bed"
  printf 'chr5\t1294880\t1296823\n' > "$d/probes.bed"
  printf '5\t1295111\t1295114\tTERT\tNM_198253.3\tHotSpotPromoter2\n5\t1295133\t1295136\tTERT\tNM_198253.3\tHotSpotPromoter1\n' > "$d/tert.tsv"
  printf '1\t100\t200\tGENE1\tNM_000001.1\t1\n5\t1293307\t1294671\tTERT\tNM_198253.3\t2\n5\t1294765\t1294994\tTERT\tNM_198253.3\t1\n' \
    | cut -f"$cols" > "$d/old.bed"
  # Hand-computed answer: the TERT rows go after the TERT exons on chromosome 5
  { cat "$d/old.bed"; cut -f"$cols" "$d/tert.tsv"; } > "$d/expected.bed"
  local args=("$d/tert.tsv" "$d/genome.fa" "$d/mane.gff" "$d/targets.bed" "$d/probes.bed")

  bash "$here/build.sh" "$d/old.bed" "$d/tert.tsv" "$d/new.bed"

  echo "== A. build.sh output matches the hand-computed answer"
  if diff "$d/new.bed" "$d/expected.bed"; then echo "  PASS"; else echo "  FAIL"; ok=1; fi

  echo "== B. all checks pass on the correct output"
  run_checks "$d/old.bed" "$d/new.bed" "${args[@]}" || ok=1

  negative() {  # negative <label> <bed> [genome] [targets]: the checks must fail
    echo "== $1"
    run_checks "$d/old.bed" "$2" "$d/tert.tsv" "${3:-$d/genome.fa}" "$d/mane.gff" "${4:-$d/targets.bed}" "$d/probes.bed" \
      && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"
  }
  awk -F'\t' -v OFS='\t' '$2 >= 1295111 {$2++; $3++} {print}' "$d/new.bed" > "$d/shifted.bed"
  negative "C. negative control: hotspot windows 1 bp off must be caught" "$d/shifted.bed"
  grep -v 1295133 "$d/new.bed" > "$d/missing.bed"
  negative "D. negative control: a missing hotspot row must be caught" "$d/missing.bed"
  awk 'NR == 1 {held = $0; next} {print} END {print held}' "$d/new.bed" > "$d/unsorted.bed"
  negative "E. negative control: unsorted rows must be caught" "$d/unsorted.bed"
  grep -v '^1' "$d/new.bed" > "$d/dropped.bed"
  negative "F. negative control: a v1.0.0 row dropped must be caught" "$d/dropped.bed"
  { cat "$d/new.bed"; tail -1 "$d/new.bed"; } | sort -s -k1,1V -k2,2n -k3,3n > "$d/duplicated.bed"
  negative "G. negative control: a duplicated hotspot row must be caught" "$d/duplicated.bed"
  sed '/^>5/,$ s/G/A/' "$d/genome.fa" > "$d/genome_A.fa"; samtools faidx "$d/genome_A.fa"
  negative "H. negative control: a reference without G at the hotspots must be caught" "$d/new.bed" "$d/genome_A.fa"
  printf 'chr5\t1295120\t1296625\tTERT_Promoter\n' > "$d/targets_short.bed"
  negative "I. negative control: Twist targets missing a hotspot must be caught" "$d/new.bed" "$d/genome.fa" "$d/targets_short.bed"
  if [ "$n" -eq 6 ]; then
    awk -F'\t' -v OFS='\t' '$6 == "HotSpotPromoter1" {$5 = "NM_001193376.3"} {print}' "$d/new.bed" > "$d/other_tx.bed"
    negative "J. negative control: a hotspot row on a non-MANE transcript must be caught" "$d/other_tx.bed"
    echo "== K. columns 1-3 and 5 match the panel BED built from the same rows"
    cut -f1-3,5 "$d/new.bed" > "$d/panel.bed"
    run_checks "$d/old.bed" "$d/new.bed" "${args[@]}" "$d/panel.bed" || ok=1
    sed '$d' "$d/panel.bed" > "$d/panel_short.bed"
    echo "== L. negative control: a panel BED that differs must be caught"
    run_checks "$d/old.bed" "$d/new.bed" "${args[@]}" "$d/panel_short.bed" \
      && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"
  fi
  return "$ok"
}

if [ "${1:-}" = "--selftest" ]; then selftest; exit $?; fi
if [ $# -lt 7 ]; then sed -n '2,13p' "$0"; exit 2; fi
for f in "$@"; do [ -r "$f" ] || { echo "cannot read $f" >&2; exit 2; }; done
echo "Checking $2 against $1"
run_checks "$@"
