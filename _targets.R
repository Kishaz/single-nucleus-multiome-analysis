# =============================================================================
# _targets.R — the analysis, end to end
#
# Purpose:          One dependency graph covering every step from the clinical
#                   record and the raw sequencing output to the manuscript's
#                   figures and tables. Every result in the paper is built here.
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-19
#
# RUNNING IT
#   Rscript -e 'targets::tar_make()'            run everything out of date
#   Rscript -e 'targets::tar_outdated()'        what would rerun, without running
#   Rscript -e 'targets::tar_visnetwork()'      see the graph
#   Rscript -e 'targets::tar_make(names = da)'  one step and its prerequisites
#
# ORDER
#   The scripts are numbered in the order of the analysis, which is the order of
#   the Methods: the cohort (01), the input files (02-03), quality control
#   (04-08), the shared regulatory regions and the atlas (09-12), the analysis
#   populations (13), malignant cells (14-15), composition and cell states
#   (16-20), the differential comparisons and their calibration (21-27), the
#   candidate regions (28), the transcriptional shift and its checks (29-33),
#   and the outputs (34-36). Nothing that compares Gleason 4+3 with 3+4 runs
#   before step 13 has frozen the groups; quality thresholds, the regulatory
#   regions and the cell states are all defined without any grade label.
#
# WHAT MAKES A STEP RERUN
#   Each step is a target whose value is the FILES it writes. It reruns when any
#   of these change, and only then:
#     - its own script            (its parsed code, as script_<step>)
#     - the shared helpers        (their parsed code, as `code`)
#     - the settings sections it reads   (as settings_<step>)
#     - any declared input, and the files its upstream steps wrote
#   Comparison is by content hash, not timestamp, and by what the code does
#   rather than how it is written: a comment, a blank line or a reformat
#   anywhere reruns nothing.
#
#   Those three digest targets are each fronted by a format = "file" target
#   (file_<step>, code_files, code_stats_files, code_figures_files,
#   settings_file) whose only job is to hash the BYTES. They are what makes
#   targets look at the files; the digests above are what decide, once it has
#   looked, whether a step actually reruns. Remove one and the step it belongs
#   to stops noticing its own source: see the note in step().
#
# DETERMINISM
#   Every script runs in its own R process with numerical libraries pinned to
#   one thread (R/functions/run_script.R, R/functions/init.R).
#
# WHAT EACH STEP DEPENDS ON
#   Every step: its script, R/functions (except the two below), the settings
#   sections it reads, and its upstream steps. Statistical steps also depend on
#   the shared model code (pseudobulk.R, permutation.R), and the figure step on
#   the plot style (theme_publication.R), so neither kind of edit reruns QC or
#   the atlas. Each step reads two to four of the twenty settings sections, so
#   editing one section reruns the steps that read it and no others.
#   External data are local files under data/, fetched once and tracked here.
# =============================================================================

library(targets)

.root <- getwd()
source(file.path(.root, "R", "functions", "paths.R"))
source(file.path(.root, "R", "functions", "provenance.R"))
source(file.path(.root, "R", "functions", "data_access.R"))
source(file.path(.root, "R", "functions", "run_script.R"))
source(file.path(.root, "R", "functions", "display_items.R"))

tar_option_set(format = "rds", memory = "transient", garbage_collection = TRUE,
               error = "abridge")

#' One analysis step = two targets: its script, tracked as a file, and the
#' step itself, which depends on that script, the shared helpers, and `deps`.
#' `env` passes environment variables to the script (the cell-state steps run
#' one script under two rule sets).
# A script target used to be format = "file", which hashes the bytes. A comment
# or a blank line then rebuilt the step and everything under it. This returns
# the path with a digest of the PARSED code attached, so the target changes
# when the code changes and not when the prose around it does. parse() drops
# comments; deparse makes the result a stable string. run_script() still gets a
# length-one character path and needs no change.
#
# It is called ON the file_<step> target, not on a path spelled out here. Called
# on a literal path it is a target with a constant command and no dependency, so
# targets never re-runs it and the digest below is computed once and never
# again. The byte-hashing target in front of it is not redundant.
script_code <- function(path) {
  stopifnot(file.exists(path))
  structure(path,
            code = digest::digest(deparse(parse(path, keep.source = FALSE))))
}

# The shared helpers were format = "file" targets too, which hash the bytes, so
# a comment or a reformat in any of them rebuilt all 47 steps. Of the last 25
# commits that touched R/functions, 14 changed no executable code at all; one
# was a correction to the author's name in a header. This keys them on the
# PARSED code, the way script_code() keys a script. The paths stay in the
# value, so adding, removing or renaming a helper still rebuilds.
helper_code <- function(paths) {
  stopifnot(length(paths) > 0L, all(file.exists(paths)))
  paths <- sort(paths)
  structure(paths,
            code = digest::digest(lapply(paths, function(p)
              deparse(parse(p, keep.source = FALSE)))))
}

# A step used to depend on the whole settings file, so adding an unrelated
# block rebuilt all 47. This gives each step only the sections it and the
# helpers it load actually read - two to four of the twenty - with a digest of
# their contents, so editing one section rebuilds only the steps that read it.
# settings_dependency() is shared with the cache fingerprints in data_access.R,
# deliberately: when the two layers disagreed, a step rebuilt and then read a
# cache it should have discarded. A script whose use of `settings` the scan
# cannot read falls back to the whole file and keeps rebuilding on any edit.
settings_used <- function(script, keys = NULL) {
  d <- settings_dependency(script, keys)
  structure(if (anyNA(d$keys)) "the whole settings file" else d$keys,
            settings = d$digest)
}

#' `settings_keys` names settings sections the scan cannot see, for the one
#' script that selects groups through a variable (R/35). A step run under
#' STATE_SET gets that section without being told: the environment variable
#' names it, so the declaration cannot drift from what the script reads.
step <- function(name, script, outputs, deps = character(), figure = FALSE,
                 stats = FALSE, env = character(), settings_keys = character()) {
  sname <- paste0("script_", name)
  cname <- paste0("settings_", name)
  fname <- paste0("file_", name)
  state_set <- sub("^STATE_SET=", "", grep("^STATE_SET=", env, value = TRUE))
  skeys <- sort(unique(c(settings_keys, state_set)))
  code_deps <- c("code", cname,
                 if (stats) "code_stats",
                 # Figure style is read only here, so restyling a figure never
                 # reruns the analysis beneath it.
                 if (figure) "code_figures")
  call <- c(list(as.name("run_script"), as.name(sname), outputs),
            lapply(c(deps, code_deps), as.name))
  if (length(env)) call <- c(call, list(env = env))
  list(
    # file_<step> exists so that targets WATCHES THE SCRIPT AT ALL, and must not
    # be removed. script_code() and settings_used() key a step on its parsed
    # code and on the settings sections it reads, which is what keeps a comment
    # from rebuilding an analysis. But targets re-runs a plain target only when
    # its command or an upstream target changes, and those commands are
    # constants: given `script_code(file.path(.root, "R", "46_....R"))` and no
    # dependency on the file, targets never re-ran it and so never saw the file
    # change. On 2026-10-20 a gene was removed from R/46 and the step kept its
    # old table; tar_outdated() listed nothing and tar_make() skipped it.
    #
    # format = "file" hashes the bytes, so an edit of any kind re-runs the two
    # cheap targets below. Their VALUES then decide whether the step itself
    # reruns: a comment costs one parse and stops there, a changed constant
    # changes the digest and rebuilds the step. That is the behavior the
    # digests were written for; it just had nothing waking them up.
    tar_target_raw(fname, bquote(file.path(.root, "R", .(script))), format = "file"),
    tar_target_raw(sname, bquote(script_code(.(as.name(fname))))),
    tar_target_raw(cname, bquote({
      settings_file   # bytes only: settings_dependency() reads the file itself
      settings_used(.(as.name(fname)), .(skeys))
    })),
    tar_target_raw(name, as.call(call), format = "file")
  )
}

list(
  # ---- Inputs --------------------------------------------------------------
  tar_target(clinical_file, path_primary("multiome_arc", "metadata.xlsx"), format = "file"),
  tar_target(fragment_files, unname(vapply(read_samples()$sample_id,
                                           path_sample_fragments, character(1))),
             format = "file"),
  tar_target(h5_files, unname(vapply(read_samples()$sample_id,
                                     path_sample_h5, character(1))), format = "file"),
  # References: the ENCODE blacklist (R/09), the reference prostate atlas for
  # cell-type annotation (R/12), and the genome tables for copy number (R/15).
  tar_target(reference_blacklist, path_references("blacklist", "hg38-blacklist.v2.bed"),
             format = "file"),
  tar_target(reference_atlas, path_references("prostate_portal_300921.RDS"), format = "file"),
  tar_target(reference_copyscat, list.files(path_references("copyscat"), full.names = TRUE),
             format = "file"),
  # Cell-state labels, given after the states were fixed (R/20 describes their evidence).
  tar_target(immune_state_labels, path_config("immune_state_labels.csv"), format = "file"),
  tar_target(tissue_state_labels, path_config("tissue_state_labels.csv"), format = "file"),
  # The paper's figures and tables in order (their numbers, file names and panel
  # names): read by the figure and table steps only.
  tar_target(display_registry, path_config("display_items.csv"), format = "file"),
  # The settings file's bytes. settings_<step> depends on this so that an edit
  # is noticed at all; which steps then rerun is decided by the per-section
  # digest in settings_used(), so editing one section does not rebuild the
  # steps that read another.
  tar_target(settings_file, path_config("analysis_settings.yml"), format = "file"),
  # Shared helpers: every step depends on these. Each helper_code() target is
  # fronted by a format = "file" target for the same reason as file_<step> in
  # step() above: without one, targets never re-runs the digest and so never
  # notices a helper was edited.
  tar_target(code_files, setdiff(
    list.files(file.path(.root, "R", "functions"), "[.]R$", full.names = TRUE),
    file.path(.root, "R", "functions",
              c("theme_publication.R", "pseudobulk.R", "permutation.R"))),
    format = "file"),
  tar_target(code, helper_code(code_files)),
  # The shared statistical models: only the statistical steps depend on these.
  tar_target(code_stats_files, file.path(.root, "R", "functions",
                                         c("pseudobulk.R", "permutation.R")),
             format = "file"),
  tar_target(code_stats, helper_code(code_stats_files)),
  # Figure style: only the figure step depends on it.
  tar_target(code_figures_files,
             file.path(.root, "R", "functions", "theme_publication.R"),
             format = "file"),
  tar_target(code_figures, helper_code(code_figures_files)),
  # External validation data, fetched once and stored locally.
  tar_target(validation_eksi, c(
    path_validation("GSE171559", paste0("GSE171559_prostateATAC.",
      c("binned.values.mtx.gz", "binned.features.txt.gz", "barcodes.txt.gz", "metaData.txt.gz"))),
    path_validation("ucsc", "hg38ToHg19.over.chain.gz")), format = "file"),
  tar_target(validation_chip, path_validation("GSE130408", "candidate_region_signal.tsv"),
             format = "file"),
  # Cohorts added for the external tests of the candidate genes and the states.
  tar_target(validation_states, c(
    path_validation("hirz2023_GSE181294", c("GSE181294_RAW.tar",
                                            "GSE181294_scRNAseq.ano.csv.gz")),
    proj_path("metadata", "external_state_expected_labels.csv")), format = "file"),
  tar_target(validation_spatial, c(
    path_validation("erickson2022_svw96g68dv", "H1_2",
                    c("filtered_feature_bc_matrix.h5", "H1_2_Final_Consensus_Annotations.csv")),
    path_validation("erickson2022_svw96g68dv", "H1_4",
                    c("filtered_feature_bc_matrix.h5", "H1_4_Final_Consensus_Annotations.csv")),
    path_validation("erickson2022_svw96g68dv", "H1_5",
                    c("filtered_feature_bc_matrix.h5", "H1_5_Final_Consensus_Annotations.csv")),
    path_validation("erickson2022_svw96g68dv", "H2_1",
                    c("filtered_feature_bc_matrix.h5", "H2_1_Final_Consensus_Annotations.csv")),
    path_validation("erickson2022_svw96g68dv", "H2_2",
                    c("filtered_feature_bc_matrix.h5", "H2_2_Final_Consensus_Annotations.csv")),
    path_validation("erickson2022_svw96g68dv", "H2_5",
                    c("filtered_feature_bc_matrix.h5", "H2_5_Final_Consensus_Annotations.csv")),
    # The second spatial cohort. Its per-spot pathology is NOT in the deposit:
    # spot_annotations.csv is the annotation made for this study, so it is
    # tracked under annotations/ rather than in the gitignored data/ tree, and
    # the figure and the tables are rebuilt from that one file.
    path_annotations("kiviaho2024_GSE278936", "spot_annotations.csv"),
    path_validation("kiviaho2024_GSE278936", "spots",
                    c("TRNA_14_spots.csv", "TRNA_1_spots.csv", "TRNA_2_spots.csv"))), format = "file"),
  tar_target(validation_expression, c(
    path_validation("rayford2021_GSE169038", "GSE169038_series_matrix.txt.gz"),
    path_validation("long2014_GSE54460", "GSE54460_FPKM.txt.gz"),
    path_validation("hgnc", "hgnc_complete_set.txt"),
    proj_path("metadata", "gpl5175_candidate_probes.csv")), format = "file"),
  tar_target(validation_tcga, c(
    path_validation("tcga", "atac", c("PRAD_raw_counts.txt.gz",
                                      "TCGA_identifier_mapping.txt.gz")),
    path_validation("tcga", c("TCGA_PRAD_HiSeqV2.gz", "TCGA_PRAD_metadata.tsv",
                              "TCGA_PRAD_clinical.tsv"))), format = "file"),

  # ---- 01-03 The cohort and the input files -----------------------------------
  # R/01 writes the design table and the covariates separately, and each is
  # exposed as its own file target below. A step depends on `samples` for ids,
  # race, Gleason and stage, and on `sample_covariates` as well only if it uses
  # age or another clinical measurement. Correcting an age then rebuilds the
  # steps that read covariates, not every step that reads the cohort.
  step("cohort", "01_describe_cohort.R",
       quote(c(path_metadata("samples.csv"), path_metadata("sample_covariates.csv"),
               path_tables("cohort_patient_characteristics.csv"))),
       "clinical_file"),
  tar_target(samples, { cohort; path_metadata("samples.csv") }, format = "file"),
  tar_target(sample_covariates, { cohort; path_metadata("sample_covariates.csv") },
             format = "file"),
  # The input-file inventory, R/02, is not a step of this pipeline as published.
  # It hashes the inputs into metadata/data_manifest.csv, which is withheld with
  # the rest of metadata/, and its source list describes the clinical source
  # files, which are not published either. The script remains in the working
  # repository and runs on its own.
  step("file_checks", "03_check_multiome_files.R",
       quote(c(path_qc("multiome_file_checks.csv"), path_metadata("upstream_provenance.csv"))),
       c("samples", "h5_files", "fragment_files")),

  # ---- 04-08 Quality control ----------------------------------------------------
  step("rna_qc", "04_calculate_rna_quality.R",
       quote(c(path_qc("rna_per_nucleus.csv.gz"), path_qc("rna_summary_by_sample.csv"))),
       c("file_checks", "h5_files")),
  step("atac_qc", "05_calculate_atac_quality.R",
       quote(c(path_qc("atac_per_nucleus.csv.gz"), path_qc("atac_summary_by_sample.csv"))),
       c("file_checks", "fragment_files")),
  step("qc_filter", "06_apply_quality_filters.R",
       quote(c(path_config("qc_thresholds.csv"), path_qc("qc_filter_decisions.csv.gz"),
               path_qc("qc_filter_summary.csv"))),
       c("rna_qc", "atac_qc", "sample_covariates")),
  step("ambient", "07_check_rna_contamination.R",
       quote(c(path_qc("decontx_per_nucleus.csv.gz"), path_qc("decontx_summary_by_sample.csv"))),
       "qc_filter"),
  step("doublets", "08_identify_doublets.R",
       quote(c(path_qc("doublet_calls.csv.gz"), path_qc("doublet_summary_by_sample.csv"))),
       "qc_filter"),

  # ---- 09-12 Shared regulatory regions and the atlas (no grade label) ---------
  step("peak_set", "09_build_common_peak_set.R",
       quote(c(path_results("tracks", "common_peak_set.rds"),
               path_results("tracks", "common_peak_set.bed"),
               path_tables("common_peak_set_summary.csv"))),
       c("doublets", "fragment_files", "reference_blacklist")),
  step("object_raw", "10_build_multiome_object.R",
       quote(path_results("_objects", "multiome_raw.rds")),
       c("peak_set", "doublets", "ambient", "h5_files")),
  step("object_embedded", "11_build_cell_embeddings.R",
       quote(c(path_results("_objects", "multiome_embedded.rds"),
               path_qc("lsi_depth_correlation.csv"), path_qc("embedding_comparison.csv"))),
       "object_raw"),
  step("object_annotated", "12_assign_cell_types.R",
       quote(c(path_results("_objects", "multiome_annotated.rds"),
               path_tables("cell_type_annotation.csv"),
               path_tables("cluster_annotation_evidence.csv"))),
       c("object_embedded", "reference_atlas")),

  # ---- 13 Freezing the groups: everything below may compare the grades -------
  step("populations", "13_define_analysis_populations.R",
       quote(c(path_results("_objects", "multiome_final.rds"),
               path_tables("analysis_cohorts.csv"),
               path_tables("compartment_inference_status.csv"))),
       c("object_annotated", "samples")),

  # ---- 14-15 Malignant cells (describe the atlas; define no population) -------
  step("malignancy", "14_identify_malignant_epithelial.R",
       quote(path_investigations(c("malignancy_calls.csv", "malignancy_summary_by_patient.csv",
                                   "malignancy_caller_concordance.csv"))),
       c("object_annotated", "samples")),
  step("copy_number_atac", "15_infer_copy_number_from_atac.R",
       quote(path_investigations(c("atac_cnv_calls.csv", "atac_cnv_arm_frequencies.csv",
                                   "atac_cnv_concordance.csv"))),
       c("malignancy", "populations", "fragment_files", "reference_copyscat")),

  # ---- 16-20 Composition and cell states ----------------------------------------
  step("composition", "16_compare_cell_proportions.R",
       quote(c(path_tables("composition_per_patient.csv"),
               path_tables("composition_propeller.csv"))), "populations"),
  # Cell states (R/17-R/20): the same four scripts under two rule sets in the
  # settings, the immune compartments and the tissue compartments.
  step("immune_substates_define", "17_define_cell_states.R",
       quote(path_investigations(paste0("immune_substate_", c("assignments", "clusters", "markers", "definitions"), ".csv"))),
       c("populations", "ambient"), env = "STATE_SET=immune_substates"),
  step("immune_substates_test", "18_test_cell_states.R",
       quote(path_investigations(paste0("immune_substate_", c("shares_by_patient", "grade_tests", "null"), ".csv"))),
       c("immune_substates_define", "populations", "sample_covariates"),
       env = "STATE_SET=immune_substates"),
  step("immune_substates_robustness", "19_check_cell_state_robustness.R",
       quote(path_investigations(paste0("immune_substate_", c("robustness", "robustness_summary"), ".csv"))),
       c("immune_substates_define", "populations", "ambient"), env = "STATE_SET=immune_substates"),
  step("immune_substates_describe", "20_describe_cell_states.R",
       quote(path_investigations(paste0("immune_substate_", c("marker_expression", "canonical_markers"), ".csv"))),
       c("immune_substates_define", "ambient", "immune_state_labels"), env = "STATE_SET=immune_substates"),
  step("tissue_states_define", "17_define_cell_states.R",
       quote(path_investigations(paste0("tissue_state_", c("assignments", "clusters", "markers", "definitions"), ".csv"))),
       c("populations", "ambient"), env = "STATE_SET=tissue_states"),
  step("tissue_states_test", "18_test_cell_states.R",
       quote(path_investigations(paste0("tissue_state_", c("shares_by_patient", "grade_tests", "null"), ".csv"))),
       c("tissue_states_define", "populations", "sample_covariates"),
       env = "STATE_SET=tissue_states"),
  step("tissue_states_robustness", "19_check_cell_state_robustness.R",
       quote(path_investigations(paste0("tissue_state_", c("robustness", "robustness_summary"), ".csv"))),
       c("tissue_states_define", "populations", "ambient"), env = "STATE_SET=tissue_states"),
  step("tissue_states_describe", "20_describe_cell_states.R",
       quote(path_investigations(paste0("tissue_state_", c("marker_expression", "canonical_markers"), ".csv"))),
       c("tissue_states_define", "ambient", "tissue_state_labels"), env = "STATE_SET=tissue_states"),

  # ---- 21-27 The grade comparison and its calibration --------------------------
  step("de", "21_compare_rna_expression.R", quote(path_tables("de_summary.csv")), "populations",
       stats = TRUE),
  step("da", "22_compare_chromatin_accessibility.R",
       quote(c(path_tables("da_summary.csv"), path_tables("da_direction_asymmetry.csv"),
               path_tables("da_promoter_baseline.csv"))),
       c("populations", "peak_set"), stats = TRUE),
  step("robustness", "23_test_peak_robustness.R",
       quote(c(path_sensitivity("lopo_da_summary.csv"),
               path_sensitivity("lopo_refits_da.csv"),
               path_tables("robust_differential_peaks.csv"))), "da", stats = TRUE),
  step("chromvar", "24_compare_tf_motif_activity.R",
       quote(c(path_tables("chromvar_summary.csv"),
               path_tables("chromvar_direction_asymmetry.csv"),
               path_results("_objects", "multiome_chromvar.rds"))), c("populations", "peak_set")),
  step("permutations", "25_permute_patient_labels.R",
       quote(c(path_tables("permutation_partitions.csv"),
               path_tables("permutation_statistics.csv"),
               path_tables("permutation_summary.csv"),
               path_tables("permutation_covariate_association.csv"))),
       c("de", "da", "chromvar", "populations", "sample_covariates"), stats = TRUE),
  step("detection", "26_estimate_detection_limits.R",
       quote(c(path_tables("detection_limits.csv"),
               path_tables("detection_limit_summary.csv"))),
       c("de", "da", "chromvar", "composition", "populations"), stats = TRUE),
  step("clinical", "27_test_clinical_confounding.R",
       quote(c(path_tables("clinical_collinearity.csv"),
               path_tables("adjusted_model_concordance.csv"),
               path_tables("candidate_features_adjusted.csv"),
               path_tables("pathway_direction_by_model.csv"))),
       c("de", "da", "robustness", "populations", "sample_covariates"), stats = TRUE),

  # ---- 28 The candidate regions --------------------------------------------------
  step("candidates", "28_characterize_candidate_regions.R",
       quote(c(path_tables("candidate_region_patient_values.csv"),
               path_tables("candidate_region_rna_concordance.csv"),
               path_tables("candidate_region_external_accessibility.csv"),
               path_tables("candidate_region_tcga_accessibility.csv"),
               path_tables("candidate_region_tcga_patient_values.csv"),
               path_tables("candidate_gene_tcga_expression.csv"),
               path_tables("candidate_region_chip_annotation.csv"))),
       c("robustness", "de", "da", "populations", "validation_eksi", "validation_chip",
         "validation_tcga", "sample_covariates"),
       stats = TRUE),

  # ---- 29-33 The transcriptional shift and the checks it was put through --------
  step("pathways", "29_test_rna_pathways.R",
       quote(c(path_tables("mt_decision.txt"), path_tables("fgsea_summary.csv"),
               path_tables("technical_confound_check.csv"),
               path_tables("pathway_direction_asymmetry.csv"),
               path_tables("pathway_ranking_sensitivity.csv"))),
       c("de", "populations"), stats = TRUE),
  step("rna_shift", "30_diagnose_rna_shift.R",
       quote(c(path_tables("rna_shift_gene_properties.csv"),
               path_tables("rna_shift_by_length_decile.csv"),
               path_tables("rna_shift_by_exonic_length_decile.csv"),
               path_tables("rna_shift_patient_axes.csv"),
               path_tables("rna_shift_axis_associations.csv"),
               path_tables("rna_shift_signatures.csv"),
               path_tables("rna_shift_leave_one_out.csv"))),
       c("de", "da", "pathways", "populations", "sample_covariates"), stats = TRUE),
  step("programs", "31_score_programs_by_patient.R",
       quote(c(path_tables("program_selection.csv"),
               path_tables("program_scores_by_patient.csv"),
               path_tables("program_grade_tests.csv"),
               path_tables("program_block_tests.csv"),
               path_tables("program_block_null.csv"),
               path_tables("program_cell_type_tests.csv"))),
       c("de", "pathways", "permutations", "populations"), stats = TRUE),
  step("reanalysis_ambient", "32_reanalyze_ambient_corrected_rna.R",
       quote(path_investigations("decontamination_comparison.csv")),
       c("ambient", "de", "pathways", "populations"), stats = TRUE),
  step("reanalysis_depth", "33_reanalyze_depth_matched_rna.R",
       quote(path_investigations("depth_matched_comparison.csv")),
       c("reanalysis_ambient", "de", "populations"), stats = TRUE),

  # Where the robust regions sit among the cell states of their own compartment.
  # Descriptive: the states are too small for a grade test (R/37 says why).
  step("region_states", "37_locate_regions_in_states.R",
       quote(path_tables("candidate_region_state_accessibility.csv")),
       c("populations", "robustness", "immune_substates_define", "tissue_states_define",
         "immune_substates_robustness", "tissue_states_robustness")),

  # Effect size, consistency and power for the compositional differences the
  # primary test cannot resolve. No new hypothesis test (R/38 says why).
  step("composition_trends", "38_quantify_composition_trends.R",
       quote(path_tables("composition_trend_power.csv")),
       c("composition", "detection", "populations")),

  # Candidate genes in two external cohorts that record 3+4 and 4+3 separately,
  # one of them 51 per cent African-American (R/39 says why these two).
  step("external_expression", "39_validate_candidates_external_expression.R",
       quote(path_tables("candidate_gene_external_expression.csv")),
       c("robustness", "candidates", "validation_expression")),

  # Do the cell states exist in an independent prostate cohort? Their markers
  # are scored across 66,000 cells someone else annotated (R/40 says why).
  step("external_states", "40_validate_states_external.R",
       quote(c(path_investigations("state_external_validation.csv"),
               path_investigations("state_external_scores_by_label.csv"))),
       c("immune_substates_define", "tissue_states_define",
         "immune_substates_robustness", "tissue_states_robustness", "validation_states")),

  # The same locus in tissue, by the grade a pathologist put on each 55-um spot
  # of one prostate, and whether its neighbors fall with it (R/46 says why one
  # patient is still worth having).
  step("spatial_validation", "46_validate_candidates_spatial.R",
       quote(c(path_tables("spatial_grade_spot_counts.csv"),
               path_tables("spatial_candidate_expression.csv"),
               path_tables("spatial_candidate_contrasts.csv"),
               path_tables("spatial_10q23_neighbors.csv"),
               path_tables("spatial_kiviaho_spot_counts.csv"),
               path_tables("spatial_kiviaho_adirf.csv"),
               path_tables("spatial_cohort_depth.csv"))),
       "validation_spatial"),

  # The GeoMx digital spatial profiling arm is not a step of this pipeline. It
  # is in neither the manuscript nor the supplementary methods, so it is not
  # among the methods this repository implements. Its eight scripts, R/47 to
  # R/54, remain in the working repository and run on their own.

  # Is the element deleted rather than closed? R/15 sees 10q only at arm level,
  # and PTEN is 0.9 Mb away (R/45 says why that matters).
  step("focal_copy_number", "45_check_focal_copy_number.R",
       quote(c(path_tables("candidate_region_focal_copy_number.csv"),
               path_tables("candidate_region_copy_number_windows.csv"),
               path_tables("candidate_region_copy_profile_10q23.csv"),
               path_tables("da_copy_number_confounding_10q23.csv"),
               path_tables("da_copy_number_confounding_summary.csv"))),
       c("populations", "peak_set", "fragment_files", "samples", "da")),

  # Per-patient ADIRF expression. R/28's per-patient expression column holds
  # whichever gene is FIRST in a region's promoter list, which for chr10 is
  # the antisense ADIRF-AS1; the figures name the locus ADIRF and need ADIRF's
  # own values (R/55 says so at length).
  step("adirf_expression", "55_adirf_patient_expression.R",
       quote(path_tables("adirf_patient_expression.csv")),
       c("de", "populations", "sample_covariates")),

  # The accessibility-expression correlation at the candidates, with the grade
  # contrast that selected them held constant (R/42 says why it must be).
  step("partial_correlation", "42_partial_correlation_given_grade.R",
       quote(path_tables("candidate_region_partial_correlation.csv")),
       "candidates"),

  # Does any of this reach outcome? The grade contrast itself against biochemical
  # recurrence, and the candidate genes in the direction already prespecified
  # (R/43 says why this is validation and not a prognostic model).
  step("candidate_outcome", "43_validate_candidates_outcome.R",
       quote(c(path_tables("candidate_outcome_association.csv"),
               path_tables("outcome_survival_curves.csv"),
               path_tables("adirf_threshold_scan.csv"),
               path_tables("adirf_tertile_recurrence.csv"))),
       c("robustness", "candidates", "validation_expression", "sample_covariates")),

  step("grade_discrimination", "44_discriminate_grade.R",
       quote(c(path_tables("grade_discrimination.csv"),
               path_tables("grade_discrimination_null.csv"))),
       c("robustness", "candidates")),

  # ---- 34-36 Outputs ------------------------------------------------------------
  step("resource", "34_build_community_resource.R",
       quote(file.path(path_results("resource"), "TABLE_MANIFEST.csv")),
       c("samples", "populations", "object_annotated", "da", "de", "chromvar", "robustness",
         "peak_set", "clinical", "permutations", "rna_shift", "detection", "candidates",
         "malignancy", "copy_number_atac", "reanalysis_ambient", "reanalysis_depth",
         "sample_covariates")),
  # fig:design, fig:candidate_regions, fig:spatial and the spatial-neighbour
  # supplementary are excluded: R/35 draws none of them. The three steps below
  # declare them instead, and the spatial step declares both of its outputs.
  step("figures", "35_build_figures.R",
       quote({
         .d <- display_items()
         .d <- .d[grepl("figure", .d$kind) &
                    !.d$id %in% c("fig:design", "fig:candidate_regions",
                                  "fig:spatial", "sfig:spatial_neighbours"), ]
         path_figures(ifelse(.d$kind == "figure", "manuscript", "supplementary"),
                      paste0(.d$file, ".png"))
       }),
       c("samples", "qc_filter", "ambient", "doublets", "object_embedded", "populations",
         "malignancy", "copy_number_atac", "composition",
         "immune_substates_test", "immune_substates_robustness", "immune_substates_describe",
         "tissue_states_test", "tissue_states_robustness", "tissue_states_describe",
         "de", "da", "chromvar", "robustness", "permutations", "detection", "clinical",
         "candidates", "pathways", "rna_shift", "programs", "reanalysis_ambient",
         "reanalysis_depth", "resource", "immune_state_labels", "tissue_state_labels",
         "display_registry", "external_states", "candidate_outcome", "sample_covariates"),
       # R/35 reads both state groups through a variable, so they are named here.
       figure = TRUE, settings_keys = c("immune_substates", "tissue_states")),
  # Figure 5, the candidate-region figure, redrawn. Its six panels are built by
  # R/tools/build_fig2_*.R, which this step reads; the panels stay there because
  # each is iterated on alone. It replaced the figure R/35 used to draw, so R/35
  # no longer declares it.
  # Figure 1, the merged design-atlas-populations figure. It replaced three
  # figures R/35 used to draw (fig:design, fig:atlas, fig:immune_states); the
  # last two were retired from the registry and what did not fit became
  # sfig:nuclei_per_patient and sfig:cell_states, which R/35 still draws.
  step("atlas_figure", "57_build_atlas_figure.R",
       quote(path_figures("manuscript",
                          paste0(display_items()$file[display_items()$id == "fig:design"],
                                 ".png"))),
       c("samples", "clinical", "populations", "object_embedded", "composition",
         "immune_substates_describe", "tissue_states_describe",
         "immune_state_labels", "tissue_state_labels", "display_registry"),
       figure = TRUE, settings_keys = c("immune_substates", "tissue_states")),

  step("candidate_region_figure", "56_build_candidate_region_figure.R",
       quote(path_figures("manuscript",
                          paste0(display_items()$file[display_items()$id == "fig:candidate_regions"],
                                 ".png"))),
       c("candidates", "robustness", "da", "focal_copy_number", "populations",
         "peak_set", "fragment_files", "display_registry"),
       figure = TRUE),

  # The tissue figure: ADIRF in situ across one annotated prostate (Visium).
  # Built by R/tools/build_spatial_map.R, which this step reads; it stays there
  # because it is iterated on alone. It was a staging tool until the figure was
  # registered, and this step is the home its own note pointed at. The GeoMx
  # panels were dropped from the paper; their builders remain in R/tools/.
  step("spatial_figure", "58_build_spatial_figure.R",
       quote(c(path_figures("manuscript",
                            paste0(display_items()$file[display_items()$id == "fig:spatial"], ".png")),
               path_figures("supplementary",
                            paste0(display_items()$file[display_items()$id == "sfig:spatial_neighbours"], ".png")))),
       c("spatial_validation", "display_registry"),
       figure = TRUE),

  step("tables", "36_export_manuscript_tables.R",
       quote(proj_path("manuscript", "tools", "tables.json")),
       c("samples", "qc_filter", "populations", "object_annotated", "malignancy",
         "copy_number_atac", "immune_substates_define", "immune_substates_test",
         "immune_substates_robustness", "immune_substates_describe", "tissue_states_define",
         "tissue_states_test", "tissue_states_robustness", "tissue_states_describe",
         "robustness", "permutations", "pathways", "rna_shift", "programs", "clinical",
         "reanalysis_ambient", "reanalysis_depth", "immune_state_labels", "tissue_state_labels",
         "display_registry", "external_states", "sample_covariates"))
)
