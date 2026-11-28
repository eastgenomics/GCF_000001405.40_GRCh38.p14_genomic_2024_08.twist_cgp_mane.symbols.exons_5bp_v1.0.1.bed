#!/usr/bin/env bash
# Build a Twist CGP MANE BED v1.0.1: the v1.0.0 BED plus the two TERT promoter hotspot windows.
#
# Usage: build.sh v1.0.0.bed tert_hotspots.tsv out.bed
#
# tert_hotspots.tsv is in the 6-column layout (chrom, start, end, symbol, transcript, exon). The layout of
# v1.0.0 sets the output layout: a 4-column BED (chrom, start, end, transcript) takes columns 1-3 and 5 of
# the hotspot rows, a 6-column BED takes them whole. Rows are sorted as in v1.0.0: chromosome (1-22, X, Y),
# start, end; -s keeps ties in input order.

set -euo pipefail
export LC_ALL=C
[ $# -eq 3 ] || { sed -n '4p' "$0"; exit 2; }

ncol=$(head -1 "$1" | awk -F'\t' '{print NF}')
case $ncol in
  4) cols=1-3,5 ;;
  6) cols=1-6 ;;
  *) echo "unexpected layout: $1 has $ncol columns" >&2; exit 1 ;;
esac

cat "$1" <(cut -f"$cols" "$2") | sort -s -k1,1V -k2,2n -k3,3n > "$3"
