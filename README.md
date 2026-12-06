# Prostate cancer single-nucleus multiome: Gleason 4+3 against 3+4

Paired snATAC + snRNA (10x Multiome) profiling of primary prostate cancer in a cohort
enriched for African-American patients.

This repository holds the analysis code: the numbered scripts, the shared functions,
the checkers, the settings, and the figure and table registry. The data are
distributed through GEO and a controlled-access repository, listed under **Data**.

## Central question

> Which chromatin-regulatory and transcriptional programs distinguish Gleason 4+3 from
> Gleason 3+4 prostate cancer, and which of them are supported in independent prostate
> cancer cohorts?

## Cohort

11 patients. `R/01_describe_cohort.R` writes the single authoritative definition of
cohort membership, and every downstream script reads it; no script constructs a
cohort from a list of sample IDs. Race is as self-reported.

| Cohort | n | Role |
|---|---|---|
| `all_patients` | 11 | Atlas |
| **`gleason7_all_races`** | **10** | **The comparison (5 vs 5)** |
| `gleason_3plus4` | 5 | Comparison arm |
| `gleason_4plus3` | 5 | Comparison arm |
| (none) | 1 | Atlas only, higher grade |

## Analysis rules

1. **Patients, not cells, are the biological replicates** for every inferential test.
   `assert_patient_level()` blocks tests that violate this.
2. **QC thresholds are chosen blind to Gleason status** (`config/qc_thresholds.csv`).
3. **A single common ATAC peak set** is used for all cross-patient comparisons.
4. **Integrated / batch-corrected values are for visualization and annotation only**,
   never for differential testing.
5. **Which compartments may carry inference is decided empirically, in `R/13`, before
   any test is run.** A compartment qualifies only when at least 3 patients per Gleason
   arm contribute >= 20 nuclei. `R/13` records the decision for every compartment.
6. **Malignancy defines no analysis population.** `R/14` calls copy number with two
   independent callers and reports their concordance as evidence. The analysis
   population is epithelial nuclei as annotated, and pseudobulk is built per
   sample x cell type.
7. **Cell states are discovered without grade** (`R/17`), by rules committed before the
   run, and tested only after they are frozen (`R/18`).
8. **`35_build_figures.R` performs no statistics.** It reads finalized tables.
9. Findings are reported as `associated with` / `enriched in` / `characterized by` /
   `candidate`, which is what an observational design of this size supports.

## Upstream provenance

Recovered from the data files themselves and verified identical across all 11 tumors:

| | |
|---|---|
| Pipeline | `cellranger-arc-2.0.2` |
| Chemistry | `ARC-737K-arc-v1` |
| Reference | `refdata-cellranger-arc-GRCh38-2024-A` (version `2024-A`) |
| FASTA SHA-1 | `b6f131840f9f337e7b858c3d1e89d7ce0321b243` |
| GTF SHA-1 | `095eda2804bbb2df4dfcbdda4447659687ec73a6` |

The analysis starts from the filtered feature-barcode matrices and the ATAC
fragment files. Ambient RNA is estimated with DecontX, which works from the
filtered matrix.

## Data

| What | Where |
|---|---|
| Processed multiome data, 22 libraries | GEO [GSE355142](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355142). The records are private pending publication and are released when the paper appears, so this link does not resolve yet |
| Raw sequencing data, `data/primary/` | Available under controlled access; see the data availability statement in the paper |
| Public validation cohorts, `data/validation/` | GEO GSE181294, GSE171559, GSE169038, GSE54460, GSE70768, GSE70769, GSE130408; TCGA-PRAD from UCSC Xena and the NCI GDC |
| Reference files, `data/references/` | The prostate cell atlas, the ENCODE hg38 blacklist v2, copy-number genome tables |
| Pathology annotation of the Kiviaho sections, `annotations/` | In this repository. Made for this study, not part of the GSE278936 deposit |

## Layout

```
_targets.R         the pipeline: every step and what it depends on
renv.lock          R 4.5.1 and 561 packages
LICENSE            MIT
config/            analysis_settings.yml (every parameter), qc_thresholds.csv,
                   immune_state_labels.csv, tissue_state_labels.csv,
                   display_items.csv (the paper's figures and tables, in order),
                   public_release.csv (what this repository publishes)
R/01-58            the analysis, 48 numbered scripts in the order of the
                   Methods, every one of them a _targets.R step. The numbering
                   has gaps: R/47-54 are the GeoMx arm, which is in neither
                   the manuscript nor the supplementary methods and is
                   therefore not published, and there is no R/41
R/functions/       10 shared helpers; theme_publication.R is the only source of
                   plot style
R/tools/           24 files: the figure panel builders that R/56-58 compose,
                   spatial_map_core.R and fig2_common.R behind them,
                   gene_aliases.R, svg_join_text.py (every figure SVG is passed
                   through it), check_static.R (run before any long build),
                   rebuild_figures.R, and the fetches
                   fetch_prostate_chip_signal.R and fetch_erickson_spatial.py.
                   The working repository holds further checkers and the
                   submission tooling, which are withheld here because they
                   read the draft and the result tables; see
                   config/public_release.csv for each one and the reason
assets/bioicons/   16 CC0 icons the figure scripts read, with PROVENANCE.md
annotations/       the pathology annotation of the Kiviaho spatial sections,
                   made for this study and not part of any deposit:
                   qupath/ holds the drawn polygons, spot_annotations.csv
                   the grade group they give each spot
```

The run uses and writes four more directories:

```
data/              primary/ references/ validation/   placed from the sources
                   listed under Data
metadata/          the cohort definition, the input manifest and the analysis
                   registry, written by R/01 and R/02
results/           qc/ tables/ sensitivity/ tracks/ investigations/ figures/
                   resource/ reproducibility_check/
manuscript/        the draft, the reference list and the document builders
```

### The analysis

| Step | Script | What it does |
|---|---|---|
| 01 | `describe_cohort` | The cohort: samples.csv and the per-patient table (Table 1) |
| 03 | `check_multiome_files` | Input file integrity and upstream provenance |
| 04–08 | `calculate_rna_quality`, `calculate_atac_quality`, `apply_quality_filters`, `check_rna_contamination`, `identify_doublets` | Per-sample QC, thresholds blind to grade |
| 09 | `build_common_peak_set` | One ATAC peak set for all patients (ArchR + MACS3) |
| 10–12 | `build_multiome_object`, `build_cell_embeddings`, `assign_cell_types` | The atlas |
| 13 | `define_analysis_populations` | Freezes the groups and which compartments may carry inference |
| 14–15 | `identify_malignant_epithelial`, `infer_copy_number_from_atac` | Copy number three ways (~18 h, cached) |
| 16 | `compare_cell_proportions` | propeller, per patient |
| 17–20 | `define_cell_states`, `test_cell_states`, `check_cell_state_robustness`, `describe_cell_states` | Cell states found without grade, tested, checked, described; run for immune and tissue compartments |
| 21–24 | `compare_rna_expression`, `compare_chromatin_accessibility`, `test_peak_robustness`, `compare_tf_motif_activity` | Pseudobulk edgeR on genes and peaks; leave-one-patient-out; chromVAR |
| 25 | `permute_patient_labels` | Exact null: all 126 divisions of the ten patients |
| 26 | `estimate_detection_limits` | What the cohort could detect, by injecting known effects |
| 27 | `test_clinical_confounding` | Age- and stage-adjusted refits; pT3-only comparison |
| 28 | `characterize_candidate_regions` | The candidate regions: expression, Eksi et al. 2021, TCGA, tumor ChIP-seq |
| 29–31 | `test_rna_pathways`, `diagnose_rna_shift`, `score_programs_by_patient` | The transcriptional shift |
| 32–33 | `reanalyze_ambient_corrected_rna`, `reanalyze_depth_matched_rna` | Whether ambient RNA or depth explains the shift |
| 34 | `build_community_resource` | The published tables, with a manifest |
| 35 | `build_figures` | Manuscript and supplementary figures, genome tracks |
| 36 | `export_manuscript_tables` | The manuscript's tables |
| 37 | `locate_regions_in_states` | Which cell state carries each grade-associated region |
| 38 | `quantify_composition_trends` | How large the compositional differences are, how consistent between men, and the cohort size needed to test them |
| 39–40 | `validate_candidates_external_expression`, `validate_states_external` | The candidate genes between the two patterns in cohorts that record them separately, and in African-American men where race is recorded; the cell states scored across 160,000 cells someone else annotated |
| 42 | `partial_correlation_given_grade` | Separates the accessibility-expression correlation at the candidate regions from the grade contrast that selected them |
| 43–44 | `validate_candidates_outcome`, `discriminate_grade` | Prognostic information in Long 2014 and Rayford 2021, each gene's direction fixed in advance; then how well the genes report the 3+4 against 4+3 boundary itself |
| 45 | `check_focal_copy_number` | Whether the *ADIRF* element's lower accessibility is focal copy loss, 0.9 Mb from *PTEN*, rather than regulation |
| 46 | `validate_candidates_spatial` | *ADIRF* by pathologist-annotated grade in situ, and the same locus in a second, independently annotated spatial cohort |
| 55 | `adirf_patient_expression` | Per-patient *ADIRF* expression in every compartment where the transcript is detected |
| 56–58 | `build_candidate_region_figure`, `build_atlas_figure`, `build_spatial_figure` | Compose Figures 2, 1 and 3 from the panel builders in `R/tools/`. These scripts change layout only; the panel scripts are the source of truth and are not edited |

The model every comparison fits (pseudobulk, edgeR quasi-likelihood, gene ranking,
direction guard) is implemented once, in `R/functions/pseudobulk.R`.

Every result table carries `analysis_id`, `cohort`, `comparison`, per-group **patient**
counts, `method`, `model`, `covariates` and `software_version` on every row. Beside each
is a `.prov.json` sidecar recording the script, the input files, the random seed and the
git commit, and the table has a row in the analysis registry. The commit is kept in the
sidecar rather than in a column, because a value that changes with every commit would
make every table look rewritten, and a checker in the working repository enforces
that. The
published resource keeps the study columns and drops the internal ones.

## Before you start

You need R 4.5.1, about 70 GB of disk, and a machine that can run a build for
several hours. A full rebuild from the parsed fragment files took 3 h 8 min on
an Apple M-series laptop. Parsing the fragments is slower again and is done
once.

**1. Restore the R environment.** `renv.lock` pins R 4.5.1 and 561 packages.

```r
renv::restore()
```

**2. Put the data in place.** The inputs are 40 GB and are obtained from the
sources under **Data**, except the pathology annotation under `annotations/`,
which is in this repository because it was made for this study and cannot be
downloaded. `R/03_check_multiome_files.R` then verifies that the three
CellRanger-ARC files for every patient are internally consistent and mutually
compatible, and nothing downstream runs until those checks pass. Sizes and
sha256 sums of the full input set are recorded in the working repository
rather than here.

**3. Check before building.** `R/tools/check_static.R` takes seconds and
rejects faults that otherwise surface hours into a build.

## Reproducing

```bash
Rscript R/tools/check_static.R                   # seconds; catches most errors
Rscript R/tools/fetch_prostate_chip_signal.R     # once, needs the network
Rscript -e 'targets::tar_make()'                 # everything, in order
```

**What makes a step rerun.** Every script is a target whose value is the files it
writes. A step reruns when its own script, the shared helpers in `R/functions/`, the
settings file, or any upstream file changes, compared by content hash. The shared
statistical models (`pseudobulk.R`, `permutation.R`) are tracked separately, so changing
them reruns only the statistical steps, and plot style (`theme_publication.R`) rebuilds
only the figures. Every expensive cache is keyed on its inputs and on the code that fills
it (comments excluded), so a changed input or computation is never answered from a stale
cache.

**Determinism.** Every script runs in its own R process with numerical libraries pinned
to one thread. A reproducibility checker in the working repository rebuilds the
analysis from the parsed fragment files and requires every result table to agree, either
against the tables already in the tree or between two clean builds. It is not published
here because it compares the result tables, which are not published here. Run
`check_static.R` first: it takes seconds and rejects the kind of fault that otherwise
surfaces hours into a build.

Each numbered script also runs on its own, which is the easier way to debug a step:

```bash
Rscript R/21_compare_rna_expression.R
```

**Figures and tables.** `config/display_items.csv` lists every figure and table of the
paper under a stable id (`fig:design`, `sfig:immune_state_markers`,
`stab:qc_thresholds`, ...). A
row's position within its kind is its number: the figure code names files and panels by
id, the manuscript tables are keyed by id, and the draft cites items as `{id}` tokens that
the docx builder resolves. Renumbering is reordering that list. A checker in the working
repository fails unless the numbering is the order in which the text first cites each
item, every item is cited and has a legend, and no number is typed. It is not published
here because it reads the draft, which is not in this tree.

**What this repository publishes.** `config/public_release.csv` declares which
tracked files belong in the public repository, rule by rule, with the reason beside
each, and that file is published so a reader can see exactly what was withheld and on
what grounds. The checker that enforces it runs in the working repository on three
fronts: every tracked file must match a rule, every published file is read for patient
identifiers and credentials, and every repository path this README names must be one
that ships. This tree is its output.

**Numbers in the prose.** Every headline claim in the manuscript is recomputed from the
current tables and checked against the draft, so no number in the paper is typed by hand.
That checker is not published here: it names each claim, and it reads the draft and the
result tables, none of which are in this tree.

Environment is pinned with `renv.lock` (R 4.5.1, Bioconductor 3.22).
