###############################################################################
# PREPARE SU2C-MARK CLINICAL DATA
###############################################################################

#####################
## Load R packages ##
#####################

required_libraries <- c("optparse", "readxl")

for (lib in required_libraries) {
  suppressPackageStartupMessages(
    library(lib, character.only = TRUE, quietly = TRUE)
  )
}

####################
## Read arguments ##
####################

option_list <- list(
  make_option(
    "--clinical_file",
    type = "character",
    help = "Path to the clinical Excel file"
  ),
  make_option(
    "--output_file",
    type = "character",
    help = "Path to the output TSV file"
  )
)

opt <- parse_args(OptionParser(option_list = option_list))

CLINICAL_FILE <- opt$clinical_file
OUTPUT_FILE <- opt$output_file

if (is.null(CLINICAL_FILE) || is.null(OUTPUT_FILE)) {
  stop("Both --clinical_file and --output_file are required")
}
if (!file.exists(CLINICAL_FILE)) {
  stop("Clinical file not found: ", CLINICAL_FILE)
}

EXPECTED_N_SAMPLES <- 152L

###############################################################################
# 1. Read supplementary clinical annotations
###############################################################################

clinical <- as.data.frame(
  read_excel(
    CLINICAL_FILE,
    sheet = "Table_S1_Clinical_Annotations",
    skip = 2,
    col_types = "text",
    na = c("", "NA")
  ),
  check.names = FALSE
)

id_col <- "Harmonized_SU2C_RNA_Tumor_Sample_ID_v2"

# NOTE: "Agent_PD1_Category" is intentionally listed twice to preserve the
# duplicated treatment column present in the original output.
clinical_columns <- c(
  id_col,
  "Harmonized_Confirmed_BOR",
  "Agent_PD1_Category",
  "Patient_Age_at_Diagnosis",
  "Patient_Sex",
  "PDL1_TPS",
  "Patient_Smoking_Pack_Years_Harmonized",
  "Histology_Harmonized",
  "Agent_PD1_Category"
)

missing_columns <- setdiff(c("RNA_All", clinical_columns), names(clinical))
if (length(missing_columns) > 0) {
  stop("Missing columns: ", paste(missing_columns, collapse = ", "))
}

###############################################################################
# 2. Select RNA cohort and clinical variables
###############################################################################

clinical <- clinical[which(clinical$RNA_All == "1"), , drop = FALSE]

if (anyNA(clinical[[id_col]]) || anyDuplicated(clinical[[id_col]])) {
  stop("Missing or duplicated RNA sample identifiers")
}

clinical <- clinical[
  order(clinical[[id_col]], method = "radix"), ,
  drop = FALSE
]

clinical_filtered <- clinical[, clinical_columns, drop = FALSE]
# Subsetting with repeated names can mangle them; restore explicitly.
names(clinical_filtered) <- clinical_columns

###############################################################################
# 3. Harmonize sample IDs and response
###############################################################################

clinical_filtered$sample_id <- gsub(
  "-", ".", clinical_filtered[[id_col]],
  fixed = TRUE
)

bor <- clinical_filtered$Harmonized_Confirmed_BOR
clinical_filtered$response <- NA_character_
clinical_filtered$response[bor %in% c("CR", "PR")] <- "response"
clinical_filtered$response[bor %in% c("SD", "PD")] <- "resistance"

###############################################################################
# 4. Save clinical data
###############################################################################

message("RNA samples: ", nrow(clinical_filtered))
print(table(clinical_filtered$response, useNA = "always"))

if (nrow(clinical_filtered) != EXPECTED_N_SAMPLES) {
  warning(
    "Expected ", EXPECTED_N_SAMPLES,
    " RNA samples for the original SU2C-MARK cohort, found ",
    nrow(clinical_filtered)
  )
}

write.table(
  clinical_filtered,
  file = OUTPUT_FILE,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE,
  na = "NA"
)

message("Output: ", OUTPUT_FILE)