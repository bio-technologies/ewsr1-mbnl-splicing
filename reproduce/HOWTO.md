# How to repeat the analyses

There are three levels. Each level needs more files than the one before. `reproduce/SOURCES.md` describes the files.

## What you need

- Python 3.13 with numpy, pandas, scipy, pyarrow, h5py, pybigtools, zstandard and biopython. The versions that we used are in
  `environment_python.txt`.
- For levels 2 and 3: R 4.6.2 with DESeq2, corto, survival and estimate (versions in `environment_R.txt`). R is called by the
  blocks c09, c12, c16, c18, c19, c20, c21, c22, c23 and c27. If `Rscript` is not on the path, set the variable `FMS_RSCRIPT` to its full path.
- For levels 2 and 3: the program `curl` on the path.
- Only for the runs that are not in the Logan assemblies (level 3, block c25): `fastq-dump` of sra-tools 3.4.1. If it is not on
  the path, set the variable `FMS_FASTQ_DUMP` to its full path.
- Only to make again the three rMATS tables (level 3, `rmats_align.sh`): a Linux machine with about 60 GB of memory and 100 GB of
  disk. The script installs STAR 2.7.11b and rMATS 4.3.0 by itself if they are missing.

The analyses were run on Windows 11. The measurements were also run on Linux.

## Level 1: compare the numbers with the stored results

```
python reproduce/reproduce.py --no-compute
```

Nothing is recomputed. Every number written in the manuscript is compared with the value that the stored result files give.
Expected output, in a few seconds:

```
NUMBERS CHECKED: 807 equal out of 807
BLOCKS NOT VERIFIABLE: c00_signature c16_signature_text c18_mbnl_repression c19_patient_tumors
```

The blocks that are not verifiable at this level also read tables made from files of others, which are not stored here
(`master_regulators/icgc_counts.tsv.gz`, `meta.parquet`, `stjude_cloud/samples.tsv`). Their numbers are checked at level 2. For this reason the exit code of the command is 1 at level 1.

## Level 2: run every analysis again

Level 2 starts from the stored measurements (one small file per sequencing run) and redoes every calculation.

1. Download the public files that the calculations read (564 files, 90.0 GB):

   ```
   python reproduce/download.py calc
   ```

   Without arguments, `download.py` only lists the groups and what is already present. A file that is already present with the
   right size is not downloaded again. An interrupted download is resumed.

2. Put the gene counts of St. Jude Cloud in the folder `stjude_cloud/` (free account; see `reproduce/SOURCES.md`). They are read
   by the blocks c12 and c19. Without them, the preparation `stjude_cloud_tables` fails, the two commands of the block c12 that read its tables fail, and the block c19 is reported as not verifiable. The stored output files of the failed commands are kept, so all the other numbers are still checked. We ran this case on a copy of this repository.

3. Run all the blocks, or only some of them:

   ```
   python reproduce/reproduce.py
   python reproduce/reproduce.py c01 c17
   ```

   Some commands make intermediate files that are not stored here, and blocks that come later read them. For each of these files,
   `reproduce/not_distributed.txt` names the block that makes it. `reproduce.py` runs the blocks in the order of their names, so a
   run of all the blocks makes these files before they are read. If you run only some blocks, include the blocks that make the files
   they read: for example `python reproduce/reproduce.py c09 c19`, because the block c19 reads `tcga_sarcoma/expression.tsv`, which a
   command of the block c09 makes. Otherwise the command that reads a missing file fails, and its error names the file.

What happens:

- Before the commands of a block, `reproduce.py` runs the preparations that the block needs and whose output is missing. A
  preparation makes an intermediate table from the downloaded files (list in `reproduce/SOURCES.md`). The preparation `lincs`
  writes a temporary file of 23 GB in the system temporary folder (or in the folder given by the variable `FMS_TMP`) and deletes
  it at the end.
- Then it runs the commands of the block, in order, and compares each number with the manuscript.
- Three analyses query a public service when their saved answers are missing: `mbnl1_mbnl2_comparison.py` (block c24: Ensembl,
  UniProt, GTEx), `opentargets_genetics.py` (block c21: Open Targets) and `remap_binding.py` (block c22: UCSC, track ReMap 2022,
  43 queries, 481 MB). These services update their data: with a newer release the numbers of these three analyses can change. The
  releases that we used are in `reproduce/SOURCES.md`.

We ran level 2 on a copy of this repository. The copy contained only the files of `reproduce/data.tsv` with use `calc` and the gene counts of St. Jude Cloud, and the data folder was outside it. On our PC (Windows 11) level 2 took 2 h 33 min. In the first 35 minutes another test ran on the same PC, and 22 minutes went to download again the answers of ReMap. An earlier run, with an earlier version of this repository and no other test, took 1 h 35 min. All 934 numbers were equal, no command failed, and 14 preparation commands were run. None of the downloaded files was modified.

The result files stored here that the commands wrote again came out identical, except one log: in `dsrct_gene_ranking.log` two rows of a descriptive table came out in the other order. No number of the article comes from those rows.

Level 2 also writes 475 files that are not stored here, besides its report: intermediate tables, the figures, the file of the supplementary tables and the saved answers of the public services. We compared them with ours, made from the same public files. 400 were identical, byte for byte, and the other 75 were equal in content. They differ in their bytes for reasons that do not change the content: compressed and parquet files, the date written in the PDF figures and in the file of the supplementary tables, the time of the download in the answers of ReMap, the order of the rows in the answer of Open Targets, the order of the fields in the answer of Ensembl, the path of the folder in the table of the St. Jude Cloud samples, the running time in a log, and the names of the files printed in a log.

## Level 3: make the measurements again

Level 3 goes back to the raw public files: Logan unitigs, read files, single-cell matrices, recount3 junction files, the Snaptron
compilation.

```
python reproduce/download.py c02            # optional: the raw files of the block
python reproduce/reproduce.py c02 --from-scratch
```

With `--from-scratch` the stored measurements are ignored. Every measurement that a program asks for is made again from the raw file.
The measuring programs use the file in `dati/` when it is present. Otherwise they read the Logan unitigs and the ENA read files
remotely, as a stream, and they download each run of reads from SRA and delete it at the end. So for these kinds of file the
download step is optional: without it the block needs only the network. The single-cell matrices, the recount3 junction files and
the LINCS files must be downloaded first (`python reproduce/download.py geo r3 lincs`, or the single files).

A run that cannot be measured is an error: the command ends with exit code 1 and `reproduce.py` reports it.

| Block | What is measured again | Raw files |
|---|---|---|
| c00 | the comparisons between groups of samples of the public compilation; the screen of the public compilation (`signature_panel.csv`); the screen of the public compilation (`control_panel.csv`) | network only (Snaptron) |
| c01 | the signature in the experiments of the first ten Ewing sarcoma studies and of the four DSRCT studies (inside the commands) | group `c01`: 169 Logan unitig files (44.3 GB) |
| c02 | the MBNL1 dose curve (`logan_calibration/`); the second panel of exons, the control exons and exon 11 of INSR (`logan_events/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c02`: 18 Logan unitig files (7.5 GB); group `c09`: 124 Logan unitig files (42.5 GB) |
| c03 | the fusion transcript in the Ewing sarcoma experiments and in the CCLE Ewing sarcoma lines (`fusion_rna/dose/`); the fusion transcript in the DSRCT experiments (`dsrct_fusion_rna/colt/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c03`: 11 Logan unitig files (8.2 GB) |
| c04 | the signature in the experiments on the other fusion oncogenes (inside the commands); the second panel of exons, the control exons and exon 11 of INSR (`logan_events/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c04`: 168 Logan unitig files (23.7 GB); group `c09`: 124 Logan unitig files (42.5 GB) |
| c08 | all the cassette exons (`logan_all_exons/`) | group `c01`: 44 of the 169 Logan unitig files (12.3 GB) |
| c09 | the signature (`logan/`); the second panel of exons, the control exons and exon 11 of INSR (`logan_events/`); junctions and other targets counted in ENA read files (`pdx_tumors/results/`); the signature in ENA read files (`stjude/psi/`); the signature in ENA read files (`trabectedin_biopsies/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c09`: 124 Logan unitig files and 525 ENA read files (841.4 GB) |
| c10 | single cells with the fusion almost silent | the single-cell files of group `geo` with use `source` |
| c11 | the second panel of exons, the control exons and exon 11 of INSR (`logan_events/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c09`: 124 Logan unitig files (42.5 GB) |
| c12 | single cells and single nuclei of DSRCT and Ewing sarcoma tumors; the signature in ENA read files (`trabectedin_biopsies/`) | group `c09`: 41 of the 525 ENA read files (144.4 GB); the single-cell files of group `geo` with use `source` |
| c13 | the imprints of the splicing regulators; the exons of MBNL1 and MBNL2 (`logan_mbnl2_exon/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c02`: 18 Logan unitig files (7.5 GB); the junction files of group `r3` with use `source` |
| c16 | ten samples measured with both methods (Logan and Snaptron) (inside the commands) | group `c16`: 10 Logan unitig files (1.7 GB) |
| c17 | the experiments on the fusion oncogenes of leukemias and prostate cancer, and on MYCN (inside the commands); the signature in ENA read files (`cd44/psi/`); junctions and other targets counted in ENA read files (`cd44/idq/results/`); junctions and other targets counted in ENA read files (`fusion_rna/results/`) | group `c17`: 94 Logan unitig files and 8 ENA read files (61.6 GB) |
| c19 | the rhabdomyosarcomas of patients (inside the commands) | group `c19`: 74 Logan unitig files (80.2 GB) |
| c20 | the promyelocytic leukemia experiments and patients (`apl/incoming/results/`); the second panel of exons, the control exons and exon 11 of INSR (`logan_events/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c09`: 124 Logan unitig files (42.5 GB); group `c17`: 4 of the 94 Logan unitig files (0.8 GB); group `c20`: 519 Logan unitig files (208.8 GB) |
| c21 | the HDAC inhibitors in EW8 cells (inside the commands); the LINCS preparation; the exons of MBNL1 and MBNL2 (`logan_mbnl2_exon/`); all the cassette exons (`logan_all_exons/`) | group `c01`: 169 Logan unitig files (44.3 GB); group `c02`: 18 Logan unitig files (7.5 GB); group `c21`: 50 Logan unitig files (7.8 GB); group `lincs` |
| c22 | the signature and the fusion transcript (`study2025/results/`); the signature and the fusion transcript (`study2024/results/`) | group `c22`: 48 Logan unitig files (10.6 GB) |
| c23 | the signature in ENA read files (`stjude/psi/`); junctions and other targets counted in ENA read files (`ewing_extension/ena6/results/`) | group `c09`: 55 of the 525 ENA read files (101.7 GB); group `c25`: 12 ENA read files (11.7 GB) |
| c25 | the signature and the fusion transcript (`ewing_extension/results/`); the signature and the fusion transcript (`all_experiments/ewing/results/`; runs that are not in Logan from their reads, `all_experiments/ewing/ena/results/`); the signature and the fusion transcript (`all_experiments/ewing_before2020/results/`); the signature and the fusion transcript (`all_experiments/other_fusions/results/`; runs that are not in Logan from their reads, `all_experiments/other_fusions/ena/results/`); junctions and other targets counted in ENA read files (`ewing_extension/ena6/results/`) | group `c25`: 502 Logan unitig files and 12 ENA read files and 35 runs of reads from SRA (222.5 GB) |

In the blocks c01, c04, c16, c17, c19 and c21 the measurement is made inside the commands of the block. In the blocks c00, c02, c03, c04, c08, c09, c10, c11, c12, c13, c17, c19, c20, c21, c22, c23 and c25 there is a
separate list of commands (`MISURE` in the block file), which runs only with `--from-scratch`. A measuring command that is listed in
several blocks runs only once in a run of `reproduce.py`. Every stored measurement of a run can be made again with these
programs, and the raw file of each run is in `reproduce/data.tsv` with use `source`.

The single-cell commands of the blocks c10 and c12 skip the samples that already have a stored result; with `--from-scratch` they
measure every sample again.

The three rMATS tables in `rmats/` (block c16) were made with STAR and rMATS on Linux machines. No block runs this step.
`rmats_align.sh` makes the tables again: it runs on Linux, it needs about 60 GB of memory and 100 GB of disk, and it reads the
read files of the group `rmats` of `reproduce/data.tsv` (the comments at its start give the commands).

The per-line results of `mbnl2_promoter_binding_lines.py` (`chip/promoter_binding_*.pkl`) are read again from the remote tracks
only if the stored files are deleted.

Some programs keep options for analyses that are not part of this repository. The blocks never call them.

We checked level 3 on copies of this repository with an empty data folder, so that every raw file was read remotely. For each check we deleted a stored measurement and ran the program that makes it.

- With the previous version of this repository (3 December 2026): one run of the groups c01, c02, c04, c09, c16, c17, c19, c21 and c22, and for c25 two Logan runs and one run of SRA reads (12 runs). The programs that made them did not change in this version.
- With this version (3 December 2026): one run for each of the six measuring programs added in this version: `logan_events_measure.py`, `ewing_dose_measure.py`, `dsrct_dose_measure.py`, `logan_mbnl2_exon_measure.py`, `apl_measure.py` and `logan_psi4.py`. For `logan_psi4.py` the data folder contained only the genome `genomi/hg38.2bit`, a file with use `calc`: the program builds its targets from it.

The 18 new files were identical, byte for byte, to the stored ones, and no stored file changed. On our PC each Logan run took between 9 seconds and 2 minutes and 20 seconds, and the run of SRA reads (703 MB) took 38 minutes. `logan_mbnl2_exon_measure.py` also measures the 18 runs of the MBNL1 dose curve (group c02). In the first check these 18 measurements were missing from the copy, so the program made them again: all 18 were identical to ours, and they are now stored here.

Before that we had made again from the public files all 18 runs of the block c02 (identical), the single-cell results of the blocks c10 and c12 (identical) and the imprints of the block c13 (the same values). We did not make again the screen of the block c00, which queries the Snaptron service 192 times.

The two programs that read the read files of ENA, `reads_count_targets.py` and `reads_measure_signature.py` (groups c09, c17 and c25), share the stream reader `fastq_stream.py`. When a connection drops, the reader asks the server for the rest of the file and goes on.

With the previous version of this repository, `reads_measure_signature.py` read again from ENA the first 800 MB of `SRR40275451_1.fastq.gz`. The connection dropped 54 times. The program counted 9,590,601 reads, while the stored measurement, made with 2 dropped connections, has 11,803,574. The decompressed text had almost the same length (217 bytes less), but fewer lines, and there was no error. The counts of 5 of the 32 exons of the signature changed, and their total by 0.3%. We could not establish where the wrong bytes came from. Our tests show that the previous reader loses lines in the same way when the server sends wrong bytes after a dropped connection.

In this version the reader makes three checks. The server must answer with the requested range and with the same file size at every attempt. Every block of decompressed lines must have the FASTQ structure. When a check fails, the reader goes back to a saved point and reads again from there. The comments at the start of `fastq_stream.py` give the details. A wrong base that keeps the FASTQ structure is not detected.

We tested the reader with a local server. The server sends the first 30 MB of `SRR37175581_1.fastq.gz`, cuts the connection at random and, in some resumes, sends wrong bytes in seven different ways: shifted bytes with the right headers, the same shifted bytes at every request, changed bytes at the start or in the middle of the answer, a range that starts at the wrong byte, the whole file instead of the range, and an HTML page. 52 readings out of 52 gave exactly the counts of a reading without interruptions (653,512 reads). With shifted bytes and the right headers, the previous reader gave wrong counts in 6 readings out of 6, with no error.

We then checked all the 666 stored measurements made from read files, with `check_read_measurements.py`, in three ways. First, when a reading covers a whole file, the number of reads must be the number declared by ENA, or by NCBI for the 6 runs that ENA does not have: 538 readings of ENA files and 74 readings of NCBI SRA copies were checked, and one was different, `ewing_extension/ena6/results/SRR36910391_2.json` (37,247,780 reads instead of 37,467,496, with 20 resumes). Second, when two or more measurements read the same bytes of the same file, they must give the same number of reads: 13 groups, and one was different, `fusion_rna/results/CD44_SRR40275454_1.json` (7,869,324 reads, with 1 resume; the other two measurements of the same bytes have 12,442,457). Third, when a reading covers only the first part of a file, the number of reads must be in proportion to the bytes read: 54 readings, and only the same CD44 measurement (63% of the expected reads) and `stjude/psi/SRR37176217.json` (68%, with 3 resumes) were out of line. For a reading of the first part of a file that was made only once, this last check cannot exclude a loss of a few per cent of the reads.

In this version we made these three measurements again. We downloaded the same bytes of each file again, in pieces of 25 MB. A piece was kept only if the server answered with status 206, with the requested range and with the right length. `SRR36910391_2.fastq.gz` is read whole, and the md5 of its copy is the one published by ENA. We then read the local copies with the corrected reader, with no resume. The three measurements now have 37,467,496 reads (`ewing_extension/ena6/results/SRR36910391_2.json`, the number declared by ENA), 12,442,457 reads (`fusion_rna/results/CD44_SRR40275454_1.json`, as the other two measurements of the same bytes) and 20,953,368 reads (`stjude/psi/SRR37176217.json`, 100% of the expected reads). The counts of the targets changed in 6 of 48 targets for the first (their total by 0.51%), in 1 of 26 for the second (0.02%) and in none of 32 for the third.

We then ran again every program that reads these three files, and every program that reads their results. Only one experiment changed: in SRP665172 the shift S went from −1.8564 to −1.8565 and the statistic T from −2.9404 to −2.9397. No number checked by the blocks changed, and the tables made by `supplementary_tables.py` are identical, cell by cell, to the supplementary tables of the manuscript. The level-2 run described above was made on this version, with the three new measurements. Run again on this version, `check_read_measurements.py` checks the same 666 measurements and finds no difference.

We also read again from ENA, remotely and with the corrected reader, the first 800 MB of `SRR40275451_1.fastq.gz` with `reads_count_targets.py` (`cd44/idq/results/CD44_SRR40275451_1.json`). The reading resumed 3 times. The reads (11,803,574) and all the counts were the same as in the stored measurement, which had resumed 1 time. With `reads_measure_signature.py` (`cd44/psi/SRR40275451_1.json`) the same reading resumed 31 times, and the reads and the counts were again the same as in the stored measurement.

## How to read the output

| Line | Meaning |
|---|---|
| `ok  <command>` | the command ended without error |
| `ok  preparation <name>: <command>` | a preparation was run because its output was missing |
| `ERROR <command>` | the command failed; the last lines of its error output follow. If the command writes its output with `>`, the stored file is not replaced |
| `NOT VERIFIABLE: missing <file>` | the check of the block needs a file that is not there |
| `DIFFERENT <name>: recomputed X \| in the manuscript Y` | a number does not match |
| `NUMBERS CHECKED: N equal out of M` | the total |
| `COMMANDS FAILED: n` | how many commands failed |
| `BLOCKS NOT VERIFIABLE: ...` | the blocks whose numbers could not be checked |

With `-v` every number is printed, not only the different ones. The same information is written to `reproduce/report.tsv`.
The exit code is 0 only if every number is equal, no block is not verifiable and no command failed.

A command that fails can leave incomplete a result file that the program writes by itself (not with `>`). The check that reads
that file is then reported as not verifiable. `git status` lists the files that changed, and `git checkout -- <file>` restores
the stored version.

## Where the files go

`download.py` puts the files in the folder `dati/` inside the repository. Some files go directly into the folder of the programs:
in `reproduce/data.tsv` their destination starts with `@/`. To keep the data somewhere else, for example on another disk, set the variable `FMS_DATI` to that folder, with a final slash (for example `FMS_DATI=/data/ewsr1/`). `download.py`, `reproduce.py` and the analysis programs all use it. The files whose destination starts with `@/` always go into the folder of the programs (509 files with use `calc`, 7.6 GB).

## The blocks

| Block | What it covers | Commands | Measurements (`--from-scratch`) | Numbers checked |
|---|---|---:|---:|---:|
| `c00_signature` | The signature: panel of 32 exons and its three checks on the public archive | 2 | 3 | 19 |
| `c01_cell_lines` | Silencing of the fusion gene in culture: Ewing sarcoma and DSRCT tables, z per study, fusion expressed in normal cells | 3 | 0 | 56 |
| `c02_calibration` | Calibration on the MBNL1 dose curve and fraction of the shift explained by the amount of MBNL1 | 5 | 2 | — |
| `c03_dose` | Dose and effect: fusion transcript measured directly in the Ewing sarcoma and DSRCT experiments in culture | 2 | 2 | — |
| `c04_other_fusions` | Signature exons against control exons; silencing of the other fusion oncogenes, with MBNL expression in the same experiments | 3 | 1 | — |
| `c05_mbnl2` | MBNL1 and MBNL2 expression when the fusion is silenced or expressed: first 14 Ewing sarcoma experiments, DSRCT, atlas of 18 Ewing sarcoma cell lines, degradable fusion protein | 4 | 0 | — |
| `c06_stag2` | Loss of STAG2 in Ewing sarcoma cells: program of the fusion and MBNL2 (the fusion itself is not silenced) | 1 | 0 | — |
| `c08_sequences` | Sequence motifs around the exons that shift when the fusion is silenced (YGCY, GCATG): experiments up to 2019 and cell lines other than A673 | 2 | 1 | — |
| `c09_tumors` | In tumors the signature follows MBNL1: DSRCT patient tumors, sarcomas grown in mice, TCGA and cell lines, Ewing sarcoma biopsies; survival in the TCGA sarcomas | 11 | 5 | — |
| `c10_single_cells` | Single cells: tumor cells with the fusion almost silent (tumors grown in mice, single-nucleus atlas, DSRCT patient samples) | 1 | 10 | — |
| `c11_insulin_receptor` | Insulin receptor exon 11 (isoform A): Ewing sarcoma and DSRCT in culture, DSRCT patient tumors | 3 | 1 | — |
| `c12_patients` | Patients: activity of the fusion against MBNL in the tumors (DSRCT and Ewing sarcoma, whole tumors and single cells); chemotherapy in DSRCT; survival in four Ewing sarcoma cohorts | 9 | 8 | — |
| `c13_explained_fraction` | Checks on the explained fraction: slopes in the archive, residual per exon, imprints of the splicing regulators, specificity of the signature | 4 | 2 | — |
| `c16_signature_text` | Manuscript: methods, data table and the signature as a measure of MBNL (uses the results of c00, c02, c13) | 5 | 0 | 44 |
| `c17_fusion_silencing` | Manuscript: silencing the fusion returns splicing to the adult pattern; the other fusion oncogenes (uses c01, c03, c04) | 8 | 3 | 46 |
| `c18_mbnl_repression` | Manuscript: EWSR1 fusions repress the MBNL genes (uses c02, c04, c05) | 1 | 0 | 34 |
| `c19_patient_tumors` | Manuscript: in patient tumors splicing follows MBNL1; numbers of the discussion (uses c09) | 5 | 1 | 30 |
| `c20_supplementary_notes` | Manuscript: supplementary notes S1-S4 and estimate of deaths from myotonic dystrophy (uses c02, c10, c12, c19) | 9 | 2 | 46 |
| `c21_table_s3` | Manuscript: numbers of Table S3 (uses c06, c10, c12, c13, c16, c17, c19, c20) | 9 | 3 | 85 |
| `c22_mechanism` | Manuscript: two more studies, timing and dose of the MBNL2 response, DNA binding, further rows of Table S3 | 18 | 2 | 72 |
| `c23_controls` | Manuscript: gene ranking without the MBNL1 exon; survival per cohort | 3 | 2 | 27 |
| `c24_mbnl1_mbnl2` | Manuscript: MBNL1 and MBNL2 compared (Introduction, Results 3.4, Note S5) | 1 | 0 | 33 |
| `c25_all_experiments` | Manuscript: all the public experiments with the fusion silenced or expressed (search of 29-30 November 2026) | 7 | 5 | 95 |
| `c26_criteria` | Manuscript: criteria written before the measurements and their outcomes (Table S8; uses the results of the other blocks) | 0 | 0 | 262 |
| `c27_figures` | Manuscript: the figures, remade in R from the stored tables of the other blocks, and the supplementary tables | 10 | 0 | 85 |

The blocks c00, c01 and c16-c27 contain the checks. The blocks c02-c13 contain only commands: their results are checked by the
blocks c16-c25. The block c26 has no commands: it reads the results of the other blocks and checks the criteria that were written
before each test (Table S8). The block c27 makes the figures again with the R scripts and checks the numbers that the figures
show. The words "version 9" to "version 12" in the files of the blocks are the numbers of our drafts.

## Glossary

The messages of the analysis programs, the stored logs and many names are in Italian.

| Italian | English |
|---|---|
| `--no-compute` | without calculation: only compare the numbers |
| `--from-scratch` | from zero: make the measurements again |
| `COMANDI`, `MISURE`, `DATI`, `numeri` (in a block) | commands, measurements, data, numbers |
| `nome`, `esce`, `comandi`, `da`, `blocchi`, `prima` (in `prepare.py`) | name, output, commands, from, blocks, before |
| corsa, campione, gruppo | run, sample, group |
| misura, esito, atteso, ottenuto | measurement, outcome, expected, obtained |
| spento, acceso | silenced, expressed (the fusion oncogene) |
| fatta, fatto, già fatta | done, already done |
| errore, manca | error, missing |
