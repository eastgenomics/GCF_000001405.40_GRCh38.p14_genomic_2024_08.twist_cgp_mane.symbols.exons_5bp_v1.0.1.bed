#!/usr/bin/env bash
# Check eggd_athena output from a run with the symbols BED v1.0.1 as exons_file and the 5 bp panel BED
# v1.0.1 as panel_bed.
#
# Usage: check_athena.sh symbols_v1.0.1.bed panel_v1.0.1.bed exon_stats.tsv gene_stats.tsv

set -uo pipefail
export LC_ALL=C
[ $# -eq 4 ] || { sed -n '5p' "$0"; exit 2; }
bed=$1 panel=$2 exon_stats=$3 gene_stats=$4

PASS=0; FAIL=0
report() {  # report <exit-status> <description>
  if [ "$1" -eq 0 ]; then echo "  PASS  $2"; PASS=$((PASS+1))
  else                    echo "  FAIL  $2"; FAIL=$((FAIL+1)); fi
}
indent() { sed 's/^/        /'; }

nexon=$(tail -n +2 "$exon_stats" | wc -l)
ntx_exon=$(tail -n +2 "$exon_stats" | cut -f5 | sort -u | wc -l)
ntx_gene=$(tail -n +2 "$gene_stats" | wc -l)
nbed=$(wc -l < "$bed")
ntx_panel=$(cut -f4 "$panel" | sort -u | wc -l)

# 1. One exon_stats row per BED row, and one gene_stats row per panel transcript
[ "$nexon" -eq "$nbed" ] && [ "$ntx_exon" -eq "$ntx_panel" ] && [ "$ntx_gene" -eq "$ntx_panel" ]
report $? "1. athena reports $nexon of $nbed exons and $ntx_gene of $ntx_panel transcripts"

# 2. Columns 1-6 of exon_stats (chrom, start, end, gene, transcript, exon) are exactly the BED rows
tail -n +2 "$exon_stats" | cut -f1-6 | sort | diff - <(sort "$bed") | head -10 | indent
report "${PIPESTATUS[3]}" "2. exon_stats rows labelled exactly as the BED (chrom, start, end, gene, transcript, exon)"

# 3. Both TERT promoter hotspots are reported, with their labels and coverage
head -1 "$exon_stats" | cut -f1-9 | indent
grep -P '\tHotSpotPromoter[12]\t' "$exon_stats" | cut -f1-9 | indent
[ "$(grep -cP '\tTERT\tNM_198253\.3\tHotSpotPromoter[12]\t' "$exon_stats")" -eq 2 ]
report $? "3. both TERT HotSpotPromoter rows reported with coverage"

echo "  -- $PASS passed, $FAIL failed"
[ "$FAIL" -eq 0 ]
