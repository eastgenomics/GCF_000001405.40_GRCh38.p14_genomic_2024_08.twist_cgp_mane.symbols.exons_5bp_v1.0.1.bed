# GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.symbols.exons_5bp_v1.0.1.bed

Code to build and test the Twist CGP symbols exons BED v1.0.1, and the results of the DNAnexus job that ran it.

- Jira: [DI-4389](https://cuhbioinformatics.atlassian.net/browse/DI-4389) (epic DI-3197, Atlas solid cancer pipeline)
- Confluence: [controlled file page](https://cuhbioinformatics.atlassian.net/wiki/spaces/DV/pages/4888887448)
- Previous version: `GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.symbols.exons_5bp_v1.0.0.bed` (DI-4366)

## What the file is

The rows of the 5 bp panel BED v1.0.1 labelled for coverage reporting: coding exons (CDS ±5 bp) of the MANE v1.4
Select and Plus Clinical transcripts of the 560 Twist CGP genes, TERC and MALAT1, and the two TERT promoter
hotspots. 6 columns: chromosome, start (0-based), end, gene symbol (current HGNC symbol), transcript, exon number.
GRCh38, no `chr` prefix. Used as `exons_file` for eggd_athena, with the 5 bp panel BED as `panel_bed`.

## What's new in v1.0.1

Two 3 bp rows for the TERT promoter hotspots, on TERT's MANE Select transcript, with no flanking bases, labelled
`HotSpotPromoter1` / `HotSpotPromoter2` in the exon column as in the earlier GRCh38 exons BED v1.1.0:

| Row | Hotspot | GRCh37 (1-based) | GRCh38 (1-based) |
|---|---|---|---|
| `5  1295111  1295114  TERT  NM_198253.3  HotSpotPromoter2` | C228T, chr5:1295113 | chr5:1295227-1295229 | chr5:1295112-1295114 |
| `5  1295133  1295136  TERT  NM_198253.3  HotSpotPromoter1` | C250T, chr5:1295135 | chr5:1295249-1295251 | chr5:1295134-1295136 |

These are the windows used in the earlier GRCh38 BEDs (v1.1.0 of the `GCF_..._250806` exons and Atlas panel
BEDs), which lifted the GRCh37 SOL-91 hotspot rescue sites to GRCh38 (−115 bp at this locus). Every other row
is unchanged from v1.0.0.

## Files

| File | Purpose |
|---|---|
| `tert_hotspots.tsv` | The two hotspot rows (chrom, start, end, symbol, transcript, exon label); the single source for all v1.0.1 BEDs |
| `build.sh` | Appends the hotspot rows to v1.0.0 in its layout and sorts as v1.0.0 (chromosome, start, end) |
| `test.sh` | The tests, one numbered PASS/FAIL line each; `--selftest` proves `build.sh` and the tests on a fixture, including negative controls |
| `run_sak.sh` | Uploads the scripts and runs self-test, build and tests in one app-swiss-army-knife job |
| `results/` | Outputs of that job: the BED, `*.selftest.txt`, `*.tests.txt`, `*.sha256` |

`build.sh`, `test.sh` and `tert_hotspots.tsv` are identical in the repos for the 5 bp panel and 500 bp v1.0.1 BEDs.

`e2e/run_athena.sh` runs eggd_athena v1.6.2 with this file as `exons_file` and the 5 bp panel BED v1.0.1 as
`panel_bed`, and `e2e/check_athena.sh` checks its output.

## Reproduce

```bash
bash run_sak.sh      # logged in to DNAnexus with access to the input projects
```

Inputs (DNAnexus):

| Input | File ID |
|---|---|
| `..._symbols.exons_5bp_v1.0.0.bed` | `project-JG3GG884YjyzxQFFf00YB8by:file-JG48z3Q4YjyvvjZ7gVXGYx5Z` |
| `..._exons_5bp_v1.0.1.bed` (test 12) | `project-JG3GG884YjyzxQFFf00YB8by:file-JG5K8KQ4Q5JkYj5XK2555gY5` |
| GRCh38 GIABv3 noChr `.fasta.gz`, `.fai`, `.gzi` | `project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb757784XGyY3FPvkPQ74K9z`, `file-Gb7578Q4XGyQ8xfvyxJkBgx7`, `file-Gb757984XGyQvyqQy20b6fP2` |
| `MANE.GRCh38.v1.4.refseq_genomic.gff.gz` | `project-JG3F1J04J0j73kfZP6B9GpGZ:file-JG3Q5j84B4X661v3Kg34ppK1` |
| `twist_Oncology_DNA_CGP_Panel_Bed_Files.zip` | `project-JG3GG884YjyzxQFFf00YB8by:file-JG441p84Yjyy26qGZ0KbzjV6` |

## Results

Build and test: app-swiss-army-knife 5.2.1 job `job-JG5KB1j4YjyfFXbP2YkQP4JK` (bedtools v2.31.1, samtools 1.21),
in `project-JG3GG884YjyzxQFFf00YB8by:/symbols.exons_5bp_v1.0.1/`.

- Self-test: `SELF-TEST OK` (`results/*.selftest.txt`)
- Tests: 12 passed, 0 failed (`results/*.tests.txt`)
- Output: `project-JG3GG884YjyzxQFFf00YB8by:file-JG5KJ584005P4q8kVxZbJGb9`, 8,486 rows, 576 transcripts
- SHA-256: `de1ec827451b34671116c8816118c521220e9150297b3a3ac463f8287396418d`

eggd_athena v1.6.2 end-to-end (`results/e2e/`): job `job-JG5KP004YjyzpfQzp26kVGBf`, a clone of the v1.0.0 test job
`job-JG490X84Yjyf5jQb4pBpz9gx` differing only in `exons_file` and `panel_bed` (`athena_input_diff.txt`); checked by SAK
job `job-JG5KvX84Yjyz471QJX7k3Bbf`: 3 passed, 0 failed. athena reports all 8,486 exons and 576 transcripts, labelled
exactly as this file, including both TERT hotspots (mean coverage 1,151× and 1,112×).
