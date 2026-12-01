
###############################################################################
# Gene-wise Cox regression using gene expression followed by FGSEA
###############################################################################

#####################
## Load R packages ##
#####################

required_libraries <- c(
  "data.table",
  "dplyr",
  "ggplot2",
  "optparse",
  "survival",
  "ggpubr",
  "grid",
  "tools",
  "fgsea"
)

for (lib in required_libraries) {
  suppressPackageStartupMessages(
    library(lib, character.only = TRUE, quietly = TRUE)
  )
}

####################
## Read arguments ##
####################

option_list <- list(

  optparse::make_option(
    c("--expression_file"),
    type = "character",
    default = NULL,
    help = "Path to expression matrix.",
    metavar = "character"
  ),

  optparse::make_option(
    c("--samples_file"),
    type = "character",
    default = NULL,
    help = "Path to samples file. Sample IDs are expected in column 2.",
    metavar = "character"
  ),

  optparse::make_option(
    c("--clinical_file"),
    type = "character",
    default = NULL,
    help = "Path to clinical file.",
    metavar = "character"
  ),

  optparse::make_option(
    c("--pathway_gmt_file"),
    type = "character",
    default = NULL,
    help = "Path to pathway GMT file (.gmt).",
    metavar = "character"
  ),

  optparse::make_option(
    c("--covariates"),
    type = "character",
    default = NULL,
    help = paste(
      "Comma-separated list of covariate column names to adjust",
      "for in Cox models (e.g. 'age,sex')."
    ),
    metavar = "character"
  ),

  optparse::make_option(
    c("--survival_outcomes"),
    type = "character",
    default = NULL,
    help = paste(
      "Comma-separated list of outcome names to test",
      "(e.g. 'OS,PFS'). If not specified, all detected outcomes",
      "in clinical data are tested."
    ),
    metavar = "character"
  ),

  optparse::make_option(
    c("--cores"),
    type = "integer",
    default = 1,
    help = "Number of CPU cores for parallel processing.",
    metavar = "integer"
  ),

  optparse::make_option(
    c("--results_output_file"),
    type = "character",
    default = NULL,
    help = "Path to the results output file.",
    metavar = "character"
  ),

  optparse::make_option(
    c("--gsea_seed"),
    type = "integer",
    default = 12345L,
    help = "Random seed for GSEA.",
    metavar = "integer"
  ),

  optparse::make_option(
    c("--gsea_sample_size"),
    type = "integer",
    default = 1001L,
    help = "Sample size for GSEA.",
    metavar = "integer"
  ),

  optparse::make_option(
    c("--gsea_min_size"),
    type = "integer",
    default = 10L,
    help = "Minimum gene set size for GSEA.",
    metavar = "integer"
  ),

  optparse::make_option(
    c("--gsea_max_size"),
    type = "integer",
    default = 500L,
    help = "Maximum gene set size for GSEA.",
    metavar = "integer"
  )
)

opt_parser <- optparse::OptionParser(
  option_list = option_list
)

opt <- optparse::parse_args(opt_parser)

###############################################################################
# 1. Configuration
###############################################################################

EXPRESSION_FILE <- opt$expression_file
SAMPLES_FILE <- opt$samples_file
CLINICAL_FILE <- opt$clinical_file
PATHWAY_GMT_FILE <- opt$pathway_gmt_file
COVARIATES <- opt$covariates
OUTCOMES <- opt$survival_outcomes

NCORES <- as.integer(opt$cores)

RESULTS_OUTPUT_FILE <- opt$results_output_file

# GSEA settings
GSEA_SEED <- as.integer(opt$gsea_seed)
GSEA_SAMPLE_SIZE <- as.integer(opt$gsea_sample_size)
GSEA_MIN_SIZE <- as.integer(opt$gsea_min_size)
GSEA_MAX_SIZE <- as.integer(opt$gsea_max_size)

set.seed(GSEA_SEED)

if (is.na(NCORES) || NCORES < 1L) {
  NCORES <- 1L
}

if (.Platform$OS.type == "windows") {
  NCORES <- 1L
}

###############################################################################
# Check input arguments
###############################################################################

required_inputs <- list(
  expression_file = EXPRESSION_FILE,
  samples_file = SAMPLES_FILE,
  clinical_file = CLINICAL_FILE,
  pathway_gmt_file = PATHWAY_GMT_FILE
)

for (input_name in names(required_inputs)) {

  input_file <- required_inputs[[input_name]]

  if (is.null(input_file) || !file.exists(input_file)) {

    stop(
      "Missing or invalid input file: ",
      input_name
    )
  }
}

if (is.null(RESULTS_OUTPUT_FILE)) {
  stop("Please specify --results_output_file.")
}

dir.create(
  dirname(RESULTS_OUTPUT_FILE),
  recursive = TRUE,
  showWarnings = FALSE
)

cat("Arguments loaded successfully\n")

cat("EXPRESSION_FILE     :", EXPRESSION_FILE, "\n")
cat("SAMPLES_FILE        :", SAMPLES_FILE, "\n")
cat("CLINICAL_FILE       :", CLINICAL_FILE, "\n")
cat("PATHWAY_GMT_FILE    :", PATHWAY_GMT_FILE, "\n")

cat(
  "COVARIATES          :",
  paste(COVARIATES, collapse = ", "),
  "\n"
)

cat("OUTCOMES            :", OUTCOMES, "\n")
cat("NCORES              :", NCORES, "\n")
cat("RESULTS_OUTPUT_FILE :", RESULTS_OUTPUT_FILE, "\n")
cat("GSEA_SEED           :", GSEA_SEED, "\n")
cat("GSEA_SAMPLE_SIZE    :", GSEA_SAMPLE_SIZE, "\n")

###############################################################################
# 2. Load helper functions
###############################################################################

source("workflow/bin/helper_fn.R")

outcome_args <- if (!is.null(OUTCOMES)) {

  trimws(
    strsplit(OUTCOMES, ",")[[1]]
  )

} else {

  NULL
}

###############################################################################
# 3. Load expression matrix
###############################################################################

expression_dt <- fread(EXPRESSION_FILE)

if (ncol(expression_dt) < 2) {

  stop(
    "Expression file must contain a gene column plus sample columns."
  )
}

# Gene identifiers are stored in the first column
tars <- trimws(
  as.character(expression_dt[[1]])
)

# Expression values are stored in the remaining columns
expression_values <- expression_dt[
  ,
  -1,
  with = FALSE
]

# Check that expression values are numeric
if (!all(
  vapply(
    expression_values,
    is.numeric,
    logical(1)
  )
)) {

  stop(
    "Non-numeric columns detected in expression matrix."
  )
}

expression <- data.matrix(
  expression_values
)

###############################################################################
# 4. Load sample annotations
###############################################################################

samples <- fread(SAMPLES_FILE)

if (ncol(samples) < 2) {

  stop(
    "Samples file must contain at least two columns; sample IDs are ",
    "expected in column 2."
  )
}

if (ncol(expression) != nrow(samples)) {

  stop(
    "Expression matrix contains ",
    ncol(expression),
    " sample columns, while samples file contains ",
    nrow(samples),
    " rows."
  )
}

# Assign sample identifiers from the samples file
colnames(expression) <- trimws(
  as.character(samples[[2]])
)

# Assign gene identifiers
rownames(expression) <- tars

if (anyDuplicated(colnames(expression))) {

  stop(
    "Duplicated sample IDs found in expression matrix."
  )
}

if (anyNA(colnames(expression)) ||
    any(colnames(expression) == "")) {

  stop(
    "Missing sample IDs found in expression matrix."
  )
}

if (anyNA(rownames(expression)) ||
    any(rownames(expression) == "")) {

  stop(
    "Missing gene identifiers found in expression matrix."
  )
}

cat("\nOriginal expression dimensions:\n")

print(dim(expression))

cat("\nFirst expression sample identifiers:\n")

print(head(colnames(expression)))

cat("\nFirst expression gene identifiers:\n")

print(head(rownames(expression)))

cat(
  "\nDuplicated gene identifiers:",
  sum(duplicated(rownames(expression))),
  "\n"
)

# No expression transformation or additional filtering is applied

rm(expression_dt, expression_values)

###############################################################################
# 5. Read clinical data
###############################################################################

clinical <- fread(CLINICAL_FILE)

if (!"geo_accession" %in% colnames(clinical)) {

  stop(
    "Column 'geo_accession' not found in clinical data."
  )
}

clinical$geo_accession <- trimws(
  as.character(clinical$geo_accession)
)

clinical <- clinical[
  !is.na(geo_accession) &
  geo_accession != ""
]

if (anyDuplicated(clinical$geo_accession)) {

  stop(
    "Duplicated sample IDs in clinical data."
  )
}

cat("\nClinical records:", nrow(clinical), "\n")

###############################################################################
# 6. Match expression and clinical samples
###############################################################################

matched_samples <- intersect(
  colnames(expression),
  clinical$geo_accession
)

if (length(matched_samples) == 0) {

  stop(
    "No overlapping sample IDs."
  )
}

# Select expression columns corresponding to clinical samples
expression_matrix <- expression[
  ,
  matched_samples,
  drop = FALSE
]

storage.mode(expression_matrix) <- "numeric"

# Reorder clinical data to match the expression matrix
# Keep the original variable name for helper compatibility
clinical_indegree <- clinical[
  match(
    colnames(expression_matrix),
    clinical$geo_accession
  ),
]

stopifnot(
  identical(
    colnames(expression_matrix),
    clinical_indegree$geo_accession
  )
)

# Check patient uniqueness if patient IDs are available
if ("patient_id" %in% colnames(clinical_indegree)) {

  patient_ids <- as.character(
    clinical_indegree$patient_id
  )

  valid_patient_ids <- patient_ids[
    !is.na(patient_ids) &
    patient_ids != ""
  ]

  if (anyDuplicated(valid_patient_ids)) {

    stop(
      "Multiple matched samples per patient detected."
    )
  }
}

###############################################################################
# Sample matching diagnostics
###############################################################################

cat("\n=== SAMPLE MATCHING SUMMARY ===\n")

cat(
  "Expression samples:",
  ncol(expression),
  "\n"
)

cat(
  "Clinical samples:",
  nrow(clinical),
  "\n"
)

cat(
  "Matched samples:",
  ncol(expression_matrix),
  "\n"
)

cat(
  "Number of genes:",
  nrow(expression_matrix),
  "\n"
)

cat(
  "\nClinical samples missing from expression:\n"
)

print(
  setdiff(
    clinical$geo_accession,
    colnames(expression)
  )
)

cat(
  "\nExpression samples excluded from analysis:\n"
)

print(
  setdiff(
    colnames(expression),
    clinical$geo_accession
  )
)

cat("\nMatched expression dimensions:\n")

print(dim(expression_matrix))

# Save matched clinical data
fwrite(
  clinical_indegree,
  paste0(
    RESULTS_OUTPUT_FILE,
    ".matched_clinical.tsv"
  ),
  sep = "\t",
  na = "NA"
)

###############################################################################
# 7. Detect survival outcomes
###############################################################################

available_outcomes <- find_survival_pairs(
  clinical_indegree
)

if (nrow(available_outcomes) == 0) {

  stop(
    "No survival outcome pairs found."
  )
}

cat("\nAvailable survival outcomes:\n")

print(available_outcomes)

if (!is.null(outcome_args)) {

  missing_outcomes <- setdiff(
    outcome_args,
    available_outcomes$endpoint
  )

  if (length(missing_outcomes) > 0) {

    stop(
      "Requested outcomes not found: ",
      paste(missing_outcomes, collapse = ", ")
    )
  }

  outcomes_to_test <- available_outcomes %>%
    filter(
      .data$endpoint %in% outcome_args
    )

} else {

  outcomes_to_test <- available_outcomes
}

cat(
  "\nTesting outcomes:",
  paste(
    unique(outcomes_to_test$endpoint),
    collapse = ", "
  ),
  "\n"
)

###############################################################################
# 8. Prepare covariates
###############################################################################

# Correctly parse comma-separated covariates
all_covariates <- if (!is.null(COVARIATES)) {

  trimws(
    strsplit(COVARIATES, ",")[[1]]
  )

} else {

  character(0)
}

all_covariates <- unique(
  all_covariates[nzchar(all_covariates)]
)

# Stop rather than silently dropping unavailable covariates
missing_covariates <- setdiff(
  all_covariates,
  colnames(clinical_indegree)
)

if (length(missing_covariates) > 0) {

  stop(
    "Missing covariates: ",
    paste(missing_covariates, collapse = ", ")
  )
}

cat(
  "\nUsing covariates:",
  paste(all_covariates, collapse = ", "),
  "\n"
)

clinical_data <- clinical_indegree %>%
  rename(
    sample_id = geo_accession
  )

# Verify clinical and expression sample order
stopifnot(
  identical(
    colnames(expression_matrix),
    clinical_data$sample_id
  )
)

###############################################################################
# 9. Run gene-wise Cox regression
###############################################################################

all_outcome_results <- list()

gene_names <- rownames(expression_matrix)

# The existing helper uses gene names to retrieve matrix rows.
# Duplicate row names would make this lookup ambiguous.
if (anyDuplicated(gene_names)) {

  stop(
    "Duplicated gene identifiers detected. ",
    "Resolve these before running the gene-wise Cox models."
  )
}

for (i in seq_len(nrow(outcomes_to_test))) {

  outcome_name <- outcomes_to_test$endpoint[i]
  time_col <- outcomes_to_test$time_col[i]
  event_col <- outcomes_to_test$event_col[i]

  cat(
    "\n=== Processing outcome:",
    outcome_name,
    "(",
    time_col,
    ",",
    event_col,
    ") ===\n"
  )

  ###########################################################################
  # Survival diagnostics
  ###########################################################################

  event_values <- as.numeric(
    as.character(
      clinical_data[[event_col]]
    )
  )

  time_values <- as.numeric(
    as.character(
      clinical_data[[time_col]]
    )
  )

  invalid_events <- setdiff(
    unique(na.omit(event_values)),
    c(0, 1)
  )

  if (length(invalid_events) > 0) {

    stop(
      "Invalid event coding for ",
      outcome_name,
      ": ",
      paste(invalid_events, collapse = ", ")
    )
  }

  cat("\nEvent distribution:\n")

  print(
    table(
      event_values,
      useNA = "ifany"
    )
  )

  cat(
    "Patients with valid survival data:",
    sum(
      is.finite(time_values) &
      time_values >= 0 &
      event_values %in% c(0, 1)
    ),
    "\n"
  )

  ###########################################################################
  # Run Cox models using the original helper function
  ###########################################################################

  results_list <- if (NCORES > 1) {

    parallel::mclapply(
      gene_names,
      run_one_gene,
      mc.cores = NCORES
    )

  } else {

    lapply(
      gene_names,
      run_one_gene
    )
  }

  # Detect failed parallel jobs
  failed_jobs <- vapply(
    results_list,
    function(x) inherits(x, "try-error"),
    logical(1)
  )

  if (any(failed_jobs)) {

    stop(
      "Parallel Cox regression failed for ",
      sum(failed_jobs),
      " genes in ",
      outcome_name
    )
  }

  outcome_results <- bind_rows(
    results_list
  )

  all_outcome_results[[
    length(all_outcome_results) + 1
  ]] <- outcome_results

  cat("\nStatus breakdown:\n")

  print(
    table(
      outcome_results$status,
      useNA = "ifany"
    )
  )

  cat(
    "Successful Cox models:",
    sum(
      outcome_results$status == "ok",
      na.rm = TRUE
    ),
    "of",
    nrow(expression_matrix),
    "\n"
  )
}

###############################################################################
# 10. Combine Cox regression results
###############################################################################

all_results <- bind_rows(
  all_outcome_results
)

# Save all models, including failed models
fwrite(
  all_results,
  paste0(
    RESULTS_OUTPUT_FILE,
    ".cox_all.tsv"
  ),
  sep = "\t",
  na = "NA"
)

final_results <- all_results %>%

  filter(
    status == "ok",
    is.finite(z_score)
  ) %>%

  select(
    outcome,
    gene,
    z_score,
    p_value,
    hazard_ratio
  )

if (nrow(final_results) == 0) {

  stop(
    "No valid Cox models were fitted."
  )
}

cat("\n=== FINAL COX RESULTS ===\n")

print(
  table(final_results$outcome)
)

# Save successful Cox models
fwrite(
  final_results,
  paste0(
    RESULTS_OUTPUT_FILE,
    ".cox.tsv"
  ),
  sep = "\t",
  na = "NA"
)

###############################################################################
# 11. Prepare ranked lists
###############################################################################

ranked_lists <- final_results %>%

  group_split(outcome) %>%

  setNames(
    sapply(
      .,
      function(x) unique(x$outcome)
    )
  )

# Save Cox results to enable comparison between data types
cox_output_file <- paste0(
  RESULTS_OUTPUT_FILE,
  ".cox_rankings.rds"
)

saveRDS(
  ranked_lists,
  cox_output_file
)

cat(
  "\nSaved Cox rankings:",
  cox_output_file,
  "\n"
)

###############################################################################
# 12. Load pathways
###############################################################################

mypathway_pathways <- fgsea::gmtPathways(
  PATHWAY_GMT_FILE
)

cat(
  "\nLoaded",
  length(mypathway_pathways),
  "pathways\n"
)

# Test PD-1 pathway only
# Same selection as in regulatory targeting analysis
mypathway_pathways <- mypathway_pathways[
  grep(
    "PD_1",
    names(mypathway_pathways)
  )
]

if (length(mypathway_pathways) == 0) {

  stop(
    "No PD-1 pathway found in GMT file."
  )
}

cat(
  "Selected pathways:",
  paste(
    names(mypathway_pathways),
    collapse = ", "
  ),
  "\n"
)

# Check gene overlap with pathway
cat("\nPathway overlap with expression matrix:\n")

print(
  lapply(
    mypathway_pathways,
    function(genes) {

      intersect(
        genes,
        rownames(expression_matrix)
      )
    }
  )
)

###############################################################################
# 13. GSEA function
###############################################################################

run_one_gsea <- function(
  outcome_name,
  seed = GSEA_SEED
) {

  set.seed(seed)

  cat(
    "\nRunning GSEA for",
    outcome_name,
    "with seed",
    seed,
    "...\n"
  )

  ranked_df <- ranked_lists[[outcome_name]] %>%

    select(
      gene,
      z_score
    ) %>%

    filter(
      !is.na(gene),
      gene != "",
      !is.na(z_score),
      is.finite(z_score)
    )

  ###########################################################################
  # Diagnose duplicated gene identifiers
  ###########################################################################

  n_duplicate_genes <- sum(
    duplicated(ranked_df$gene)
  )

  cat(
    "Duplicated gene identifiers:",
    n_duplicate_genes,
    "\n"
  )

  ###########################################################################
  # Preserve original ranking strategy
  # Retain largest absolute z-score per gene
  # Add deterministic ordering for exact ties
  ###########################################################################

  ranked_df <- ranked_df %>%

    arrange(
      gene,
      desc(abs(z_score)),
      desc(z_score)
    ) %>%

    group_by(gene) %>%

    slice_head(n = 1) %>%

    ungroup() %>%

    arrange(
      desc(z_score),
      gene
    )

  if (nrow(ranked_df) < 2) {

    cat(
      "Too few genes for GSEA\n"
    )

    return(data.frame())
  }

  # Signed Cox Wald z-statistics
  ranks <- setNames(
    ranked_df$z_score,
    ranked_df$gene
  )

  if (length(unique(ranks)) < 2) {

    cat(
      "Insufficient variation in z-scores\n"
    )

    return(data.frame())
  }

  ###########################################################################
  # Ranking diagnostics
  ###########################################################################

  n_ties <- sum(
    duplicated(ranks)
  )

  pct_ties <- 100 * n_ties /
    length(ranks)

  cat(
    "Number of ranked genes:",
    length(ranks),
    "\n"
  )

  cat(
    "Number of tied statistics:",
    n_ties,
    "\n"
  )

  cat(
    "Percentage tied:",
    round(pct_ties, 2),
    "%\n"
  )

  if (pct_ties > 1) {

    warning(
      "More than 1% tied z-scores for ",
      outcome_name
    )
  }

  ###########################################################################
  # Save final ranked statistics
  ###########################################################################

  saveRDS(
    ranks,
    paste0(
      RESULTS_OUTPUT_FILE,
      ".",
      outcome_name,
      ".ranks.rds"
    )
  )

  ###########################################################################
  # Report pathway coverage after Cox regression
  ###########################################################################

  pathway_overlap <- lapply(
    mypathway_pathways,
    function(genes) {

      intersect(
        genes,
        names(ranks)
      )
    }
  )

  cat("\nNumber of ranked genes in each pathway:\n")

  print(
    lengths(pathway_overlap)
  )

  ###########################################################################
  # Multilevel GSEA
  ###########################################################################

  fgseaRes <- tryCatch(

    fgseaMultilevel(
      pathways = mypathway_pathways,
      stats = ranks,
      minSize = GSEA_MIN_SIZE,
      maxSize = GSEA_MAX_SIZE,
      sampleSize = GSEA_SAMPLE_SIZE,
      eps = 0,
      nproc = 1
    ),

    error = function(e) {

      cat(
        "GSEA failed for",
        outcome_name,
        ":",
        e$message,
        "\n"
      )

      return(NULL)
    }
  )

  if (is.null(fgseaRes) ||
      nrow(fgseaRes) == 0) {

    return(data.frame())
  }

  fgseaRes$outcome <- outcome_name

  ###########################################################################
  # Additional diagnostics
  ###########################################################################

  fgseaRes$n_ranked_genes <- length(ranks)

  fgseaRes$n_tied_stats <- n_ties

  fgseaRes$pct_tied_stats <- pct_ties

  fgseaRes$gsea_seed <- seed

  fgseaRes$gsea_sample_size <- GSEA_SAMPLE_SIZE

  cat("\nGSEA results:\n")

  print(
    fgseaRes[, .(
      pathway,
      outcome,
      size,
      ES,
      NES,
      pval,
      padj,
      log2err
    )]
  )

  return(
    as.data.frame(fgseaRes)
  )
}

###############################################################################
# 14. Run GSEA for each outcome
###############################################################################

outcome_names <- names(ranked_lists)

gsea_results <- if (NCORES > 1) {

  parallel::mclapply(

    seq_along(outcome_names),

    function(i) {

      run_one_gsea(
        outcome_name = outcome_names[i],
        seed = GSEA_SEED + i
      )
    },

    mc.cores = min(
      NCORES,
      length(outcome_names)
    ),

    mc.preschedule = FALSE
  )

} else {

  lapply(

    seq_along(outcome_names),

    function(i) {

      run_one_gsea(
        outcome_name = outcome_names[i],
        seed = GSEA_SEED + i
      )
    }
  )
}

names(gsea_results) <- outcome_names

failed_gsea_jobs <- vapply(
  gsea_results,
  function(x) inherits(x, "try-error"),
  logical(1)
)

if (any(failed_gsea_jobs)) {

  stop(
    "Parallel GSEA failed for: ",
    paste(
      outcome_names[failed_gsea_jobs],
      collapse = ", "
    )
  )
}

###############################################################################
# 15. Combine GSEA results
###############################################################################

all_gsea <- bind_rows(
  gsea_results
)

if (nrow(all_gsea) == 0) {

  stop(
    "No GSEA results were produced."
  )
}

# Identify analysis type for downstream comparison
all_gsea$data_type <- "expression"

###############################################################################
# 16. Save RDS results
###############################################################################

# Preserve leading-edge gene lists in their original format
saveRDS(
  all_gsea,
  paste0(
    RESULTS_OUTPUT_FILE,
    ".rds"
  )
)

###############################################################################
# 17. Convert list columns to character for TSV output
###############################################################################

all_gsea_output <- all_gsea %>%

  mutate(

    across(

      where(is.list),

      ~ vapply(

        .,

        function(x) {
          paste(
            x,
            collapse = ";"
          )
        },

        character(1)
      )
    )
  )

###############################################################################
# 18. Save results
###############################################################################

write.table(
  all_gsea_output,
  file = RESULTS_OUTPUT_FILE,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\n=== FINAL EXPRESSION GSEA RESULTS ===\n")

print(
  as.data.table(all_gsea)[, .(
    pathway,
    outcome,
    size,
    ES,
    NES,
    pval,
    padj,
    log2err
  )]
)

cat(
  "\nGSEA results saved to:",
  RESULTS_OUTPUT_FILE,
  "\n"
)

cat("\n=== EXPRESSION GSEA COMPLETE ===\n")
