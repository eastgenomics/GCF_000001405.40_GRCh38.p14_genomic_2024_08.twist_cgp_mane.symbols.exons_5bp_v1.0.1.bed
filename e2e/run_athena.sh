#!/usr/bin/env bash
# End-to-end test of the symbols BED v1.0.1 (exons_file) and 5 bp panel BED v1.0.1 (panel_bed) in
# eggd_athena v1.6.2, on CGP sample 26005Q0047 (run 260721_A01295_0811_BHGJ37DMX2).
#
# 1. Clone job-JG490X84Yjyf5jQb4pBpz9gx, the eggd_athena run used to test the v1.0.0 BEDs, changing only
#    exons_file and panel_bed; mosdepth coverage, thresholds and SNPs are inherited
# 2. SAK job: check_athena.sh on the exon_stats and gene_stats outputs
#
# Usage: bash e2e/run_athena.sh    (run from the repo root, logged in to DNAnexus). Writes results/e2e/.

set -euo pipefail
cd "$(dirname "$0")/.."

PROJ=project-JG3GG884YjyzxQFFf00YB8by        # 004_261125_GCF_000001405.40_GRCh38.p14_genomic_2024_08_atlas_panel_beds
FOLDER=/symbols.exons_5bp_v1.0.1/e2e
BASE=job-JG490X84Yjyf5jQb4pBpz9gx            # eggd_athena v1.6.2 test of the v1.0.0 BEDs
BED=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.symbols.exons_5bp_v1.0.1.bed
BED_ID=$PROJ:file-JG5KJ584005P4q8kVxZbJGb9
PANEL=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_5bp_v1.0.1.bed
PANEL_ID=$PROJ:file-JG5K8KQ4Q5JkYj5XK2555gY5
OUT=results/e2e
mkdir -p "$OUT"

job=$(dx run --clone "$BASE" -iexons_file="$BED_ID" -ipanel_bed="$PANEL_ID" \
  --destination "$PROJ:$FOLDER/athena/" --name eggd_athena_v1.6.2_26005Q0047_v1.0.1 \
  --priority high --cost-limit 5 -y --brief)
echo "eggd_athena: $job"
dx wait "$job"

# Inputs that differ from the cloned job: only exons_file and panel_bed
diff <(dx describe "$BASE" --json | python3 -c 'import sys,json; print(json.dumps(json.load(sys.stdin)["runInput"], indent=1, sort_keys=True))') \
     <(dx describe "$job" --json | python3 -c 'import sys,json; print(json.dumps(json.load(sys.stdin)["runInput"], indent=1, sort_keys=True))') \
  > "$OUT/athena_input_diff.txt" || true

stats=$(dx describe "$job" --json | python3 -c 'import sys,json; o=json.load(sys.stdin)["output"]; print(o["exon_stats"]["$dnanexus_link"], o["gene_stats"]["$dnanexus_link"])')
read -r exon_id gene_id <<< "$stats"
exon_name=$(dx describe "$exon_id" --json | python3 -c 'import sys,json; print(json.load(sys.stdin)["name"])')
gene_name=$(dx describe "$gene_id" --json | python3 -c 'import sys,json; print(json.load(sys.stdin)["name"])')

check=$(dx upload e2e/check_athena.sh --path "$PROJ:$FOLDER/inputs/" --parents --brief)
check_job=$(dx run app-swiss-army-knife/5.2.1 -iin="$check" -iin="$BED_ID" -iin="$PANEL_ID" \
  -iin="$PROJ:$exon_id" -iin="$PROJ:$gene_id" \
  -icmd="{ echo '## eggd_athena $job'; bash check_athena.sh $BED $PANEL '$exon_name' '$gene_name'; } | tee athena_check_26005Q0047.txt" \
  --destination "$PROJ:$FOLDER/check/" --instance-type mem1_ssd1_v2_x2 \
  --name "check eggd_athena output" --cost-limit 2 -y --brief)
echo "check job: $check_job"
dx wait "$check_job" || true
for f in $(dx describe "$check_job" --json | python3 -c 'import sys,json; [print(o["$dnanexus_link"]) for o in json.load(sys.stdin).get("output", {}).get("out", [])]'); do
  dx download "$PROJ:$f" -o "$OUT/" -f --no-progress
done
printf 'eggd_athena\t%s\ncheck job\t%s\n' "$job" "$check_job" | tee "$OUT/jobs.tsv"
