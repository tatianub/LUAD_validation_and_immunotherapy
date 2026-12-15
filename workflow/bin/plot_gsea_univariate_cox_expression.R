
#####################
## Load R packages ##
#####################

required_libraries <- c(
  "data.table",
  "dplyr",
  "ggplot2",
  "ggrepel",
  "optparse"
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
    c("-g", "--result_files"),
    type = "character",
    default = NULL,
    help = paste0(
      "Comma-separated paths ",
      "to expression GSEA univariate Cox result files."
    ),
    metavar = "character"
  ),

  optparse::make_option(
    c("-o", "--validation_plot_file"),
    type = "character",
    default = NULL,
    help = "Path to output validation plot PDF.",
    metavar = "character"
  ),
  optparse::make_option(
    c("-t", "--validation_table_file"),
    type = "character",
    default = NULL,
    help = "Path to output validation table.",
    metavar = "character"
  )
)

opt_parser <- optparse::OptionParser(
  option_list = option_list
)

opt <- optparse::parse_args(opt_parser)

#######################
## Initialize values ##
#######################

RESULT_FILES <- opt$result_files
VALIDATION_PLOT_FILE <- opt$validation_plot_file
VALIDATION_TABLE_FILE <- opt$validation_table_file
if (is.null(RESULT_FILES)) {
  stop("--result_files is required")
}

if (is.null(VALIDATION_PLOT_FILE)) {
  stop("--validation_plot_file is required")
}
if (is.null(VALIDATION_TABLE_FILE)) {
  stop("--validation_table_file is required")
}

dir.create(
  dirname(VALIDATION_PLOT_FILE),
  recursive = TRUE,
  showWarnings = FALSE
)

#######################
## Read result files ##
#######################

result_files <- trimws(
  unlist(strsplit(RESULT_FILES, ","))
)

missing_files <- result_files[
  !file.exists(result_files)
]

if (length(missing_files) > 0) {
  stop(
    "Missing result files:\n",
    paste(missing_files, collapse = "\n")
  )
}

# Extract dataset names from result filenames

result_files <- data.frame(
  original = result_files,
  dataset = sub(
    "_gsea_univariate_cox_expression_results\\.txt$",
    "",
    basename(result_files)
  ),
  stringsAsFactors = FALSE
)

cat("\nInput result files:\n")

print(result_files)

if (anyDuplicated(result_files$dataset)) {
  stop("Multiple result files found for the same dataset.")
}

# Read and combine results

res_all <- rbindlist(
  lapply(
    seq_len(nrow(result_files)),
    function(i) {

      res <- fread(
        result_files$original[i]
      )

      res$dataset <- result_files$dataset[i]

      return(res)
    }
  ),
  fill = TRUE
)

#############################
## Check and filter results ##
#############################

required_columns <- c(
  "dataset",
  "pathway",
  "outcome",
  "NES",
  "pval"
)

missing_columns <- setdiff(
  required_columns,
  colnames(res_all)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing result columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

# Select PD-1 signaling pathway only
res_all <- res_all %>%
  filter(
    pathway == "REACTOME_PD_1_SIGNALING",
    dataset != "TCGA_LUAD"
  )

# Harmonize endpoint names
res_all <- res_all %>%
  mutate(
    outcome = gsub("5yr", "5y", outcome)
  )

# Remove invalid GSEA results
res_all <- res_all %>%
  filter(
    is.finite(NES),
    is.finite(pval),
    pval > 0,
    pval <= 1
  )

if (nrow(res_all) == 0) {
  stop("No valid expression GSEA results found.")
}

# Ensure one result per dataset and outcome
if (anyDuplicated(res_all[, c("dataset", "outcome")])) {
  stop("Duplicated dataset-outcome combinations found.")
}

cat("\nAvailable expression GSEA results:\n")

print(
  as.data.table(res_all)[, .(
    dataset,
    outcome,
    size,
    NES,
    pval
  )]
)

#############################
## Prepare plotting data   ##
#############################

plot_df <- res_all %>%

  mutate(
    neglog10_pval = -log10(pval),
    NES_plot = NES,
    neglog10_pval_cap = pmin(neglog10_pval, 8)
  )

# Rename datasets for display

plot_df$dataset <- gsub(
  "LUAD_Chen",
  "OncoSG",
  plot_df$dataset
)

plot_df$dataset <- gsub(
  "LUAD_Okayama",
  "GSE31210",
  plot_df$dataset
)

plot_df$dataset <- gsub(
  "LUAD_GSE81089",
  "GSE81089",
  plot_df$dataset
)

plot_df$dataset <- gsub(
  "LUAD_Dolgalev",
  "GSE229705",
  plot_df$dataset
)

#############################
## Order datasets          ##
#############################

# Match the regulatory targeting validation plot
 dataset_order <- c(
  "GSE30219",
  "GSE13213",
  "OncoSG",
  "GSE50081",
  "GSE31210",
  "GSE81089",
  "GSE37745",
  "GSE229705",
  "GSE42127",
  "GSE41271"
)

plot_df <- plot_df %>%
  mutate(
    dataset = factor(
      dataset,
      levels = dataset_order
    )
  )

#############################
## Prepare NES color scale ##
#############################

# Use all NES values for symmetric color limits
nes_limit <- max(1, ceiling(max(abs(plot_df$NES_plot), na.rm = TRUE)))

##################
## Create plot  ##
##################

p <- ggplot(
  plot_df,
  aes(
    x = dataset,
    y = neglog10_pval
  )
) +

  # Significance threshold: P = 0.05
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    colour = "grey45",
    linewidth = 0.5
  ) +

  # Significance threshold: P = 0.1
  geom_hline(
    yintercept = -log10(0.1),
    linetype = "dotted",
    colour = "grey65",
    linewidth = 0.5
  ) +

  # Annotate significance thresholds
  annotate(
    "text",
    x = Inf,
    y = -log10(0.05),
    label = "italic(P) == 0.05",
    parse = TRUE,
    hjust = 1.05,
    vjust = -0.4,
    size = 3.2,
    colour = "grey45"
  ) +

  annotate(
    "text",
    x = Inf,
    y = -log10(0.1),
    label = "italic(P) == 0.1",
    parse = TRUE,
    hjust = 1.05,
    vjust = -0.4,
    size = 3.2,
    colour = "grey65"
  ) +

  # Points for all validation datasets
  geom_point(
    aes(
      fill = NES_plot,
      size = neglog10_pval_cap
    ),
    colour = "black",
    shape = 21,
    stroke = 0.35,
    alpha = 0.9
  ) +

  # Label all survival endpoints
  ggrepel::geom_text_repel(
    data = plot_df,
    aes(
      label = outcome,
      point.size = neglog10_pval_cap
    ),
    size = 3.2,
    colour = "black",
    seed = 123,
    box.padding = 0.5,
    point.padding = 0.5,
    force = 3,
    force_pull = 0.5,
    max.overlaps = Inf,
    max.iter = 50000,
    max.time = 5,
    min.segment.length = 0,
    segment.colour = "grey50",
    segment.size = 0.25,
    show.legend = FALSE
  ) +

  scale_size_continuous(
    name = expression(-log[10](italic(P))),
    range = c(2.5, 8),
    aesthetics = c("size", "point.size")
  ) +

  # NES color scale:
  # Negative NES: blue (better outcome)
  # Positive NES: red (worse outcome)

  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-nes_limit, nes_limit),
    breaks = c(-nes_limit, 0, nes_limit),
    labels = c(
      paste0(
        -nes_limit,
        " (Better\noutcome)"
      ),
      "0",
      paste0(
        nes_limit,
        " (Worse\noutcome)"
      )
    ),
    name = "NES"
  ) +

  # Additional space for labels
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(
      mult = c(0.05, 0.12)
    )
  ) +

  labs(
    x = NULL,
    y = expression(-log[10](italic(P))),
    title = "Gene expression"
  ) +

  coord_cartesian(
    clip = "off"
  ) +

  theme_bw(
    base_size = 13
  ) +

  theme(

    plot.title = element_text(
      size = 13,
      face = "bold",
      hjust = 0
    ),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      colour = "black",
      size = 11
    ),

    axis.text.y = element_text(
      colour = "black",
      size = 11
    ),

    axis.title.y = element_text(
      size = 13,
      margin = margin(r = 8)
    ),

    panel.grid.major.y = element_line(
      colour = "grey92",
      linewidth = 0.3
    ),

    panel.grid.major.x = element_blank(),

    panel.grid.minor = element_blank(),

    panel.border = element_blank(),

    axis.line = element_line(
      colour = "black",
      linewidth = 0.4
    ),

    axis.ticks = element_line(
      colour = "black",
      linewidth = 0.4
    ),

    legend.position = "right",

    legend.title = element_text(
      size = 11
    ),

    legend.text = element_text(
      size = 10
    ),

    legend.background = element_blank(),

    legend.key = element_blank(),

    legend.spacing.y = grid::unit(
      0.3,
      "cm"
    ),

    plot.margin = margin(
      t = 10,
      r = 15,
      b = 10,
      l = 10
    )
  )

#################################
## Display and save plot       ##
#################################

print(p)

ggsave(
  VALIDATION_PLOT_FILE,
  p,
  width = 8,
  height = 6,
  device = cairo_pdf
)

cat(
  "\nPlot saved to:",
  VALIDATION_PLOT_FILE,
  "\n"
)

cat("\n=== EXPRESSION VALIDATION PLOT COMPLETE ===\n")

#################################
## Save validation results     ##
#################################

validation_table <- plot_df %>%
  mutate(
    dataset = as.character(dataset),

    # Statistical significance based on nominal P-value
    significant = case_when(
      is.na(pval) ~ NA,
      pval < 0.05 ~ TRUE,
      TRUE ~ FALSE
    ),

    # Directionality regardless of significance
    direction = case_when(
      NES < 0 ~ "Favorable",
      NES > 0 ~ "Unfavorable",
      NES == 0 ~ "Neutral",
      TRUE ~ NA_character_
    ),

    # Directionality of significant associations only
    significant_direction = case_when(
      is.na(pval) | is.na(NES) ~ NA_character_,
      pval >= 0.05 ~ "Not significant",
      NES < 0 ~ "Favorable",
      NES > 0 ~ "Unfavorable",
      TRUE ~ "Neutral"
    )
  ) %>%
  select(
    dataset,
    outcome,
    any_of(c(
      "pathway",
      "gsea_sample_size",
      "size",
      "ES",
      "NES",
      "pval",
      "padj"
    )),
    significant,
    direction,
    significant_direction
  ) %>%
  arrange(dataset, outcome)

# Save all results
data.table::fwrite(
  validation_table,
  file = VALIDATION_TABLE_FILE,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

print(validation_table)

message(
  "Validation results saved to: ",
  VALIDATION_TABLE_FILE
)