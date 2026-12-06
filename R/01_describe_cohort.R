# =============================================================================
# 01_describe_cohort.R
#
# Purpose:          Describe the cohort: build metadata/samples.csv, the single
#                   authoritative definition of cohort membership (every later
#                   step reads it through read_samples(); none builds a cohort
#                   from a list of sample IDs), and the per-patient table of the
#                   paper (Table 1).
# Inputs:           data/primary/multiome_arc/metadata.xlsx   (clinical record)
# Outputs:          metadata/samples.csv
#                   metadata/samples_data_dictionary.csv
#                   results/tables/cohort_patient_characteristics.csv
# Statistical unit: patient (one row per patient)
# Author:           Samuel Mwamburi
# Last reviewed:    2026-09-19
#
# COHORTS
#   all_patients        all 11 patients; the atlas
#   gleason7_all_races  the 10 patients with Gleason 3+4 or 4+3, five of each;
#                       the comparison. The eleventh is higher grade and is in
#                       the atlas only. Which specimen that is, and which arm
#                       each of the ten is in, is read from the cohort
#                       definition this script writes, never named in code.
#   Race is as self-reported.
# =============================================================================

.r <- getwd(); while (!file.exists(file.path(.r, "_targets.R"))) .r <- dirname(.r)
source(file.path(.r, "R", "functions", "init.R"))

suppressPackageStartupMessages({
  library(dplyr)
})

set.seed(PROJECT_SEED)

# ---- 1. Clinical metadata -------------------------------------------------
clin_file <- path_primary("multiome_arc", "metadata.xlsx")
stopifnot(file.exists(clin_file))
clin <- readxl::read_excel(clin_file) |> as.data.frame()
message("Clinical metadata: ", nrow(clin), " patients, columns: ",
        paste(names(clin), collapse = ", "))
stopifnot(nrow(clin) == 11L, !anyDuplicated(clin$sample_id))

# Parse "3+4=7" into components rather than trusting a free-text field.
parse_gleason <- function(x) {
  m <- regmatches(x, regexec("^\\s*(\\d)\\s*\\+\\s*(\\d)\\s*=\\s*(\\d+)\\s*$", x))
  prim <- vapply(m, function(z) if (length(z) == 4) as.integer(z[2]) else NA_integer_, integer(1))
  sec  <- vapply(m, function(z) if (length(z) == 4) as.integer(z[3]) else NA_integer_, integer(1))
  sum_ <- vapply(m, function(z) if (length(z) == 4) as.integer(z[4]) else NA_integer_, integer(1))
  stopifnot(!any(is.na(prim)), all(prim + sec == sum_))
  data.frame(gleason_primary = prim, gleason_secondary = sec, gleason_sum = sum_)
}
g <- parse_gleason(clin$gleason_score)

# ISUP / WHO grade group from the pattern pair (not from the sum alone).
grade_group <- function(p, s) {
  dplyr::case_when(
    (p + s) <= 6            ~ 1L,
    p == 3 & s == 4         ~ 2L,
    p == 4 & s == 3         ~ 3L,
    (p + s) == 8            ~ 4L,
    (p + s) %in% c(9L, 10L) ~ 5L,
    TRUE                    ~ NA_integer_
  )
}

# Pathologic stage strings are inconsistently formatted in the source
# ("pT3a N0", "pT3a pN1", "pT2X", "pT3bNX"). Parse defensively.
parse_stage <- function(x) {
  s <- toupper(gsub("\\s+", "", x))
  t_stage <- sub(".*?P?(T[0-9][A-C]?).*", "\\1", s)
  n_raw   <- regmatches(s, regexpr("N[0-9X]", s))
  n_stage <- rep(NA_character_, length(s))
  hit <- regexpr("N[0-9X]", s) > 0
  n_stage[hit] <- n_raw
  data.frame(pathologic_t_stage = t_stage, pathologic_n_stage = n_stage)
}
st <- parse_stage(clin$pathologic_stage)

samples <- data.frame(
  sample_id          = clin$sample_id,
  age                = as.integer(clin$age),
  self_reported_race = clin$race,
  stringsAsFactors   = FALSE
) |>
  cbind(g) |>
  cbind(st) |>
  mutate(
    grade_group   = grade_group(gleason_primary, gleason_secondary),
    gleason_group = paste0("gleason_", gleason_primary, "plus", gleason_secondary),
    stage_simplified = dplyr::case_when(
      grepl("^T2", pathologic_t_stage) ~ "organ_confined",
      grepl("^T3", pathologic_t_stage) ~ "extraprostatic",
      TRUE ~ NA_character_
    ),
    node_status = dplyr::case_when(
      pathologic_n_stage == "N0" ~ "negative",
      pathologic_n_stage == "N1" ~ "positive",
      pathologic_n_stage == "NX" ~ "not_assessed",
      TRUE ~ NA_character_
    )
  )

# ---- 2. Cohort membership -------------------------------------------------
samples <- samples |>
  mutate(
    analysis_all_patients = TRUE,
    # The comparison: every patient with Gleason 3+4 or 4+3, five of each.
    analysis_gleason7_all_races = gleason_sum == 7L
  )

# ---- 3. Metadata that is NOT AVAILABLE ------------------------------------
# These columns are created deliberately empty. They are the fields that must
# be recovered from the sequencing core / clinical records before the
# publication-readiness criteria are met. An absent column would silently hide
# the gap; an empty column makes it auditable.
missing_fields <- c("sequencing_run", "library_preparation_date", "processing_date",
                    "dissociation_batch", "preop_psa", "margin_status",
                    "bcr_status", "followup_days", "tumor_percent_pattern4")
for (f in missing_fields) samples[[f]] <- NA

# TU4 is absent from the cohort and the reason is not recorded anywhere on
# disk. This is tracked explicitly so it reaches the Methods sample-flow.
samples$notes <- NA_character_

# ---- 4. Assertions --------------------------------------------------------
stopifnot(
  nrow(samples) == 11L,
  !anyDuplicated(samples$sample_id),
  all(samples$gleason_primary + samples$gleason_secondary == samples$gleason_sum),
  sum(samples$analysis_gleason7_all_races) == 10L,
  sum(samples$analysis_gleason7_all_races & samples$gleason_group == "gleason_3plus4") == 5L,
  sum(samples$analysis_gleason7_all_races & samples$gleason_group == "gleason_4plus3") == 5L,
  sum(samples$self_reported_race == "EA") == 3L,
  # The one patient outside the comparison is exactly the one whose grade group
  # is neither of the two compared. Asserted on the grade field so that no
  # specimen identifier is paired with a grade in published source.
  identical(samples$analysis_gleason7_all_races,
            samples$gleason_group %in% c("gleason_3plus4", "gleason_4plus3"))
)

# Order columns for readability, ID first.
col_order <- c("sample_id", "age", "self_reported_race",
               "gleason_primary", "gleason_secondary", "gleason_sum",
               "gleason_group", "grade_group",
               "pathologic_t_stage", "pathologic_n_stage",
               "stage_simplified", "node_status",
               "analysis_all_patients", "analysis_gleason7_all_races",
               missing_fields, "notes")
samples <- samples[, col_order]
samples <- samples[order(as.integer(sub("^TU", "", samples$sample_id))), ]
rownames(samples) <- NULL

# The table is written in two parts, and the split is the point of it.
# samples.csv holds what identifies a patient and defines the comparison:
# ids, self-reported race, Gleason, grade group, stage, the analysis flags.
# sample_covariates.csv holds the clinical measurements that get corrected
# later - age, PSA, follow-up, batch. Sixteen scripts read the first; ten need
# the second. Separating them means correcting an age invalidates the ten, not
# the sixteen. _targets.R exposes one file target for each.
COVARIATE_COLS <- c("age", "preop_psa", "margin_status", "bcr_status",
                    "followup_days", "tumor_percent_pattern4", "sequencing_run",
                    "library_preparation_date", "processing_date",
                    "dissociation_batch", "notes")
.cov  <- intersect(COVARIATE_COLS, names(samples))
.design <- samples[, setdiff(names(samples), .cov), drop = FALSE]

out <- path_metadata("samples.csv")
write.csv(.design, out, row.names = FALSE)
write.csv(samples[, c("sample_id", .cov), drop = FALSE],
          path_metadata("sample_covariates.csv"), row.names = FALSE)
message("Wrote ", path_metadata("sample_covariates.csv"), ": ",
        length(.cov), " covariate columns")
message("\nWrote ", out)

# ---- 5. The cohort as described in the paper (Table 1) --------------------
# Study fields only: who each man is, his tumor, and his role in the study.
# Race is as self-reported; no inferred ancestry is used.
spec <- register_analysis(
  analysis_id = "cohort_description", cohort = "all_patients",
  comparison = "none (description)", cell_population = "patients",
  method = "Clinical metadata per patient; Gleason patterns and pathological stage parsed from the source record",
  model = "none", inference = "descriptive")
write_result_table(
  transmute(samples, sample_id, age, self_reported_race,
            gleason = paste0(gleason_primary, "+", gleason_secondary), gleason_group, grade_group,
            pathologic_t_stage, pathologic_n_stage,
            study_role = ifelse(analysis_gleason7_all_races, "grade comparison", "atlas only")),
  "cohort_patient_characteristics", spec)

# ---- 6. Data dictionary ---------------------------------------------------
dict <- read.csv(text = '
column,description,source,available
sample_id,Patient identifier (TU1-TU12; TU4 absent - reason unrecorded),metadata.xlsx,yes
age,Age at radical prostatectomy (years),metadata.xlsx,yes
self_reported_race,Self-reported race (AA/EA),metadata.xlsx,yes
gleason_primary,Primary Gleason pattern,parsed from metadata.xlsx,yes
gleason_secondary,Secondary Gleason pattern,parsed from metadata.xlsx,yes
gleason_sum,Total Gleason score,parsed from metadata.xlsx,yes
gleason_group,gleason_3plus4 / gleason_4plus3 / gleason_4plus5,derived,yes
grade_group,ISUP/WHO Grade Group derived from the pattern pair,derived,yes
pathologic_t_stage,Pathologic T stage,parsed from metadata.xlsx,yes
pathologic_n_stage,Pathologic N stage,parsed from metadata.xlsx,yes
stage_simplified,organ_confined (T2) vs extraprostatic (T3),derived,yes
node_status,negative / positive / not_assessed,derived,yes
analysis_all_patients,Member of the 11-patient atlas,derived,yes
analysis_gleason7_all_races,Member of the 10-patient all-race Gleason-7 PRIMARY comparison (5 vs 5),derived,yes
sequencing_run,Sequencing run identifier,NOT RECOVERED,no
library_preparation_date,Library prep date,NOT RECOVERED,no
processing_date,Tissue processing date,NOT RECOVERED,no
dissociation_batch,Nuclei isolation batch,NOT RECOVERED,no
preop_psa,Pre-operative serum PSA (ng/mL),NOT RECOVERED,no
margin_status,Surgical margin status,NOT RECOVERED,no
bcr_status,Biochemical recurrence event,NOT RECOVERED,no
followup_days,Follow-up duration (days),NOT RECOVERED,no
tumor_percent_pattern4,Percent Gleason pattern 4 in the specimen,NOT RECOVERED,no
notes,Free-text per-patient notes,manual,partial
', stringsAsFactors = FALSE, strip.white = TRUE)
write.csv(dict, path_metadata("samples_data_dictionary.csv"), row.names = FALSE)
message("Wrote ", path_metadata("samples_data_dictionary.csv"))

# ---- 7. Console summary ---------------------------------------------------
message("\n--- Cohort summary ---")
print(samples |>
  group_by(self_reported_race, gleason_group) |>
  summarise(n = n(), patients = paste(sample_id, collapse = ", "), .groups = "drop") |>
  as.data.frame())
message("\n--- The comparison (gleason7_all_races, n=10) ---")
print(samples[samples$analysis_gleason7_all_races,
              c("sample_id","age","gleason_group","pathologic_t_stage",
                "node_status")])
message("\nNo batch variable exists. Batch cannot be modelled or excluded as a confounder.")
