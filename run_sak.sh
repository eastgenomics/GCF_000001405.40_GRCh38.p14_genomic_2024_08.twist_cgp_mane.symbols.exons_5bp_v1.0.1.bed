#!/usr/bin/env bash
# Upload this repo's scripts to DNAnexus and run them in one app-swiss-army-knife job:
# self-test, build, then the tests on the built file. The job uploads the BED, test results and checksum.
#
# Usage: bash run_sak.sh    (run from the repo root, logged in to DNAnexus)

set -euo pipefail
cd "$(dirname "$0")"

PROJ=project-JG3GG884YjyzxQFFf00YB8by        # 004_261125_GCF_000001405.40_GRCh38.p14_genomic_2024_08_atlas_panel_beds
FOLDER=/symbols.exons_5bp_v1.0.1
OUT=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.symbols.exons_5bp_v1.0.1.bed

# Inputs
V100=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.symbols.exons_5bp_v1.0.0.bed
V100_ID=project-JG3GG884YjyzxQFFf00YB8by:file-JG48z3Q4YjyvvjZ7gVXGYx5Z
PANEL=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_5bp_v1.0.1.bed            # 4-column panel BED v1.0.1, built by its own repo (test 12)
PANEL_ID=project-JG3GG884YjyzxQFFf00YB8by:file-JG5K8KQ4Q5JkYj5XK2555gY5
FASTA=GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18_noChr.fasta.gz
FASTA_IDS="project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb757784XGyY3FPvkPQ74K9z project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb7578Q4XGyQ8xfvyxJkBgx7 project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb757984XGyQvyqQy20b6fP2"   # .fasta.gz, .fai, .gzi
MANE=MANE.GRCh38.v1.4.refseq_genomic.gff.gz
MANE_ID=project-JG3F1J04J0j73kfZP6B9GpGZ:file-JG3Q5j84B4X661v3Kg34ppK1
TWIST_ZIP=twist_Oncology_DNA_CGP_Panel_Bed_Files.zip
TWIST_ZIP_ID=project-JG3GG884YjyzxQFFf00YB8by:file-JG441p84Yjyy26qGZ0KbzjV6
TWIST="/tmp/twist/Twist Oncology DNA CGP Panel Bed Files"

scripts=$(dx upload build.sh test.sh tert_hotspots.tsv --path "$PROJ:$FOLDER/scripts/" --parents --brief)

ins=()
for f in $scripts $V100_ID $PANEL_ID $FASTA_IDS $MANE_ID $TWIST_ZIP_ID; do ins+=(-iin="$f"); done

cmd="set -o pipefail
bash test.sh --selftest > ${OUT%.bed}.selftest.txt
unzip -q $TWIST_ZIP -x '__MACOSX/*' -d /tmp/twist
bash build.sh $V100 tert_hotspots.tsv $OUT
{ bedtools --version; samtools --version | head -1
  bash test.sh $V100 $OUT tert_hotspots.tsv $FASTA $MANE '$TWIST/Twist Oncology DNA CGP_hg38.BED' '$TWIST/Probes_merged_ok_Twist_Oncology-DNA-CGP_hg38.bed' $PANEL
} | tee ${OUT%.bed}.tests.txt
sha256sum $OUT > ${OUT%.bed}.sha256"

dx run app-swiss-army-knife/5.2.1 "${ins[@]}" -icmd="$cmd" \
  --destination "$PROJ:$FOLDER/results/" \
  --instance-type mem1_ssd1_v2_x2 \
  --name "build and test $OUT" \
  --cost-limit 2 -y --brief
