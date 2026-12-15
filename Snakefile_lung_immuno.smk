###############################################################################
# NETWORK-BASED ANALYSIS OF ANTI-PD-1 RESPONSE IN LUNG ADENOCARCINOMA
# SU2C-MARK IMMUNOTHERAPY COHORT
###############################################################################
#
# WHAT THIS PIPELINE DOES
#
# Starting from the public SU2C-MARK RNA-seq (TPM) and clinical data, the
# pipeline studies gene regulatory networks (PANDA / LIONESS) in lung
# adenocarcinoma patients treated with anti-PD-1 therapy, with a focus on
# PD-1 signaling, its transcription factors and MYC.
#
#   1. Download                 SU2C-MARK expression, immune infiltration and
#                               supplementary clinical data; prepare the
#                               filtered clinical file.
#   2. Expression preprocessing Preprocess TPM expression and select the
#                               samples used as PANDA input; PCA QC figure.
#   3. Network post-processing  (OPTIONAL) Combine sample-specific LIONESS
#                               networks, quantile-normalize them and create
#                               the network edge file.
#   4. Network analysis         (OPTIONAL) In-degrees, out-degrees, target
#                               gene (CD274) network and in-degree PCA.
#   5. Immune infiltration      ESTIMATE immune/stromal scores and
#                               correlations of MYC / PD-1 pathway TF
#                               out-degrees and expression with immune
#                               infiltration.
#   6. Differential analysis    limma + FGSEA on in-degrees (several models)
#                               and on gene expression.
#   7. Differential networks    Differential edges, TF enrichment, PD-1
#                               pathway TF figures and MYC leading-edge
#                               targeting analysis.
#   8. Predictive modeling      Logistic models of response combining
#                               in-degrees, expression and immune scores,
#                               with and without TMB.
#
# The PANDA / LIONESS network inference itself is NOT part of this pipeline;
# the network inference step is performed separately.
#
# ZENODO
#   SU2C_MARK_data.zip (set zenodo_base_url in the config) holds the TF motif
#   prior and the precomputed network files used when steps 3 and 4 are off:
#   see workflow/rules/download_precomputed_SU2C_MARK.smk. The Reactome gene
#   sets are downloaded from MSigDB.
#
###############################################################################
# USAGE
###############################################################################
#   1. Load required modules:
#        module load snakemake/7.23.1-foss-2022a
#        module load R-bundle-Bioconductor/3.15-foss-2022a-R-4.2.1
#   2. Dry run:            snakemake --cores 1 -np
#   3. Source conda:       source ~/.bashrc          # conda version 24.1.2
#   4. Clean conda cache:  rm -rf .snakemake/conda
#   5. Execute pipeline:   snakemake --use-conda --conda-frontend conda --cores 1
#
###############################################################################
# OPTIONAL STEPS (steps 3 and 4)
###############################################################################
# run_network_post_processing / run_network_analysis in the config. When a
# step is off, the files it would create are extracted from SU2C_MARK_data.zip
# on Zenodo instead. Running step 3 needs the LIONESS networks in
# {networks_dir}/{dataset}/, which are not on Zenodo.
#

# (The in-degrees are used by the limma and predictive modeling rules; the
# out-degrees, normalized network and edge file by the immune infiltration
# and differential network rules.)
#
###############################################################################

## Libraries
import os
import sys
import glob
from pathlib import Path
import time

## Config
global CONFIG_PATH
CONFIG_PATH = "config_lung_immuno.yaml"
configfile: CONFIG_PATH

# Optional pipeline steps
RUN_NETWORK_POST_PROCESSING = config.get("run_network_post_processing", False)
RUN_NETWORK_ANALYSIS = config.get("run_network_analysis", False)

# Directories and datasets
DATA_DIR = config["data_dir"]
FIGURES_DIR = config["figures_dir"]
RESULTS_DIR = config["results_dir"]
PANDA_DIR = config["panda_dir"]
MERGED_NETWORKS_DIR = config["merged_networks_dir"]
NETWORKS_DIR = config.get("networks_dir", "networks")
PRIORS_DIR = config["prior_dir"]
DATASETS = config["datasets"]

# Analysis settings
COVARIATES = ["with_covariates", "no_covariates"]
GMT_TYPES = ["c2"]
SUBTYPES = ["adeno"]          # use ["all", "adeno"] to also run all subtypes
TREATMENTS = ["pd1"]          # use ["all", "pd1"] to also run all treatments
PATHWAY_GMT_FILE = os.path.join("resources", "c2.cp.reactome.v7.1.symbols.gmt")
GMT_FILES = {"c2": PATHWAY_GMT_FILE}
ALL_MODELS_SUMMARY_PATHWAY = config.get(
    "all_models_summary_pathway",
    "REACTOME_PD_1_SIGNALING"
)
MYC_CNV_SHEET = config.get("myc_cnv_sheet", "Table_S8_Gistic_Gene_Events")

###############################################################################
# INPUT FILES
###############################################################################

# Files produced by the download rules
IMMUNE_INFILTRATION_FILE = os.path.join(
    DATA_DIR,
    "immune_cohort/SU2C-MARK_Harmonized_Curated_Sets_SF_v1.txt"
)
IMMUNE_COHORT_TPM_FILE = os.path.join(
    DATA_DIR,
    "immune_cohort/SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct"
)
CLINICAL_FILE_EXTENDED_IMMUNO = os.path.join(
    DATA_DIR,
    "immune_cohort/41588_2023_1355_MOESM3_ESM.xlsx"
)
CLINICAL_FILE_IMMUNO = os.path.join(
    DATA_DIR,
    "immune_cohort/clinical_filtered.txt"
)

# Static input (from SU2C_MARK_data.zip on Zenodo)
MOTIF_PRIOR_FILE = os.path.join(PRIORS_DIR, "tf_prior_names_fixed.tsv")

###############################################################################
# OUTPUT FILES
###############################################################################

# Expression preprocessing
DATASET_EXPRESSION_PANDA_FILE = os.path.join(PANDA_DIR, "{dataset}_expression_for_PANDA.tsv")
DATASET_SAMPLES_PANDA_DATASET = os.path.join(PANDA_DIR, "{dataset}_samples_for_PANDA.tsv")
PCA_PLOTS_EXPRESSION_FILE = os.path.join(FIGURES_DIR, "{dataset}_pca_plots_expression.pdf")

# Network post-processing (optional step; provide the normalized network and
# edge file yourself when the step is off)
NETWORK_DIR_DATASET = os.path.join(NETWORKS_DIR, "{dataset}")
PANDA_NETWORK_FILE_DATASET = os.path.join(NETWORKS_DIR, "{dataset}", "panda_net.txt")
LIONESS_SAMPLE_MAPPING_DATASET = os.path.join(PANDA_DIR, "{dataset}_lioness_sample_mapping.txt")
MERGED_NETWORKS_FILE_DATASET = os.path.join(MERGED_NETWORKS_DIR, "{dataset}_merged_net_raw.RData")
MERGED_NETWORKS_FILE_DATASET_NORMALIZED = os.path.join(MERGED_NETWORKS_DIR, "{dataset}_merged_net_normalized.RData")
NETWORK_EDGE_FILE_DATASET = os.path.join(PANDA_DIR, "{dataset}_network_edges.txt")

# Network analysis (optional step; provide the in-/out-degrees yourself when
# the step is off)
PD1_NETWORK_DATASET = os.path.join(RESULTS_DIR, "{dataset}_network_CD274.RData")
INDEGREES_DATASET = os.path.join(RESULTS_DIR, "{dataset}_indegrees.txt")
OUTDEGREES_DATASET = os.path.join(RESULTS_DIR, "{dataset}_outdegrees.txt")
PCA_INDEGREES_DATASET = os.path.join(FIGURES_DIR, "{dataset}_PCA_indegrees.pdf")

# ESTIMATE
ESTIMATE_EXPRESSION_GCT_FILE = os.path.join(RESULTS_DIR, "{dataset}_estimate_expression.gct")
ESTIMATE_EXPRESSION_FILTERED_GCT_FILE = os.path.join(RESULTS_DIR, "{dataset}_estimate_expression_filtered.gct")
ESTIMATE_SCORES_GCT_FILE = os.path.join(RESULTS_DIR, "{dataset}_estimate_scores.gct")
ESTIMATE_SCORES_TRANSPOSED_FILE = os.path.join(RESULTS_DIR, "{dataset}_estimate_scores_transposed.tsv")

# Immune infiltration correlations
MYC_PD1_IMMUNE_PLOT_FILE = os.path.join(FIGURES_DIR, "{dataset}_MYC_PD1_outdegree_vs_immune_correlations.pdf")
MYC_PD1_IMMUNE_TABLE_FILE = os.path.join(RESULTS_DIR, "{dataset}_MYC_PD1_outdegree_vs_immune_correlations.tsv")
MYC_TOTAL_IMMUNE_PLOT_FILE = os.path.join(FIGURES_DIR, "{dataset}_MYC_total_outdegree_vs_immune_correlations.pdf")
MYC_TOTAL_IMMUNE_TABLE_FILE = os.path.join(RESULTS_DIR, "{dataset}_MYC_total_outdegree_vs_immune_correlations.tsv")
TF_PD1_IMMUNE_HEATMAP_FILE = os.path.join(FIGURES_DIR, "{dataset}_TF_PD1_outdegree_vs_immune_heatmap.pdf")
TF_PD1_IMMUNE_TABLE_FILE = os.path.join(RESULTS_DIR, "{dataset}_TF_PD1_outdegree_vs_immune_correlations.tsv")
MYC_EXPRESSION_IMMUNE_PLOT_FILE = os.path.join(FIGURES_DIR, "{dataset}_MYC_expression_vs_immune_correlations.pdf")
MYC_EXPRESSION_IMMUNE_TABLE_FILE = os.path.join(RESULTS_DIR, "{dataset}_MYC_expression_vs_immune_correlations.tsv")

# limma / FGSEA on in-degrees
LIMMA_RESULTS_FILE = os.path.join(
    RESULTS_DIR,
    "{dataset}_limma_results_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt"
)
FGSEA_RESULTS_FILE = os.path.join(
    RESULTS_DIR,
    "{dataset}_fgsea_results_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt"
)
LIMMA_RESULTS_FILE_ALL_MODELS = os.path.join(
    RESULTS_DIR,
    "{dataset}_limma_results_all_models_subtype_{subtype}_treatment_{treatment}_{gmt}.txt"
)
FGSEA_RESULTS_FILE_ALL_MODELS = os.path.join(
    RESULTS_DIR,
    "{dataset}_fgsea_results_all_models_subtype_{subtype}_treatment_{treatment}_{gmt}.txt"
)
FGSEA_ALL_MODELS_SUMMARY_FILE = os.path.join(
    RESULTS_DIR,
    "{dataset}_fgsea_summary_all_models_subtype_{subtype}_treatment_{treatment}_{gmt}.txt"
)

# limma / FGSEA on expression
LIMMA_RESULTS_FILE_EXPRESSION = os.path.join(
    RESULTS_DIR,
    "{dataset}_limma_results_expression_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt"
)
FGSEA_RESULTS_FILE_EXPRESSION = os.path.join(
    RESULTS_DIR,
    "{dataset}_fgsea_results_expression_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt"
)

# FGSEA results used as inputs by the predictive models
FGSEA_RESULTS_FILE_PD1 = os.path.join(
    RESULTS_DIR,
    "{dataset}_fgsea_results_subtype_adeno_treatment_pd1_with_covariates_c2.txt"
)
FGSEA_RESULTS_FILE_TMB_SUBSET = os.path.join(
    RESULTS_DIR,
    "{dataset}_fgsea_results_all_models_subtype_adeno_treatment_pd1_c2.txt"
)

# Predictive modeling
PREDICTIVE_MODEL_LOGISTIC_RESULTS_FILE = os.path.join(
    RESULTS_DIR,
    "{dataset}_predictive_model_logistic_results_subtype_{subtype}_treatment_{treatment}.tsv"
)
PREDICTIVE_MODEL_LOGISTIC_RESULTS_FILE_TMB_SUBSET = os.path.join(
    RESULTS_DIR,
    "{dataset}_predictive_model_logistic_results_tmb_subset_subtype_{subtype}_treatment_{treatment}.tsv"
)
PREDICTIVE_MODEL_ROC_RESULTS_FILE_TMB_SUBSET = os.path.join(
    RESULTS_DIR,
    "{dataset}_predictive_model_roc_results_tmb_subset_subtype_{subtype}_treatment_{treatment}.tsv"
)

# Differential network analysis
LIMMA_EDGES_FILE = os.path.join(
    RESULTS_DIR,
    "{dataset}_limma_results_on_edges_subtype_{subtype}_treatment_{treatment}_{gmt}.txt"
)
TF_ENRICHMENT_FILE = os.path.join(
    RESULTS_DIR,
    "{dataset}_tf_enrichment_subtype_{subtype}_treatment_{treatment}_{gmt}.txt"
)

# NOTE: the two paths below contain the literal dataset name "SU2C_MARK", so
# they only work when config["datasets"] is exactly ["SU2C_MARK"].
TF_ENRICHMENT_FILE_PD1_ADENO = os.path.join(
    RESULTS_DIR,
    "SU2C_MARK_tf_enrichment_subtype_adeno_treatment_pd1_c2.txt"
)
PATHWAY_ENRICHMENT_FILE_PD1_ADENO = os.path.join(
    RESULTS_DIR,
    "SU2C_MARK_fgsea_results_subtype_adeno_treatment_pd1_with_covariates_c2.txt"
)

# Figures and MYC leading-edge outputs
ENRICHMENT_PLOT_LOLLIPOP_PDF = os.path.join(FIGURES_DIR, "pathway_enrichment_tf_lollipop_plot.pdf")
TF_TARGET_EDGES_PD1_ADENO_PDF = os.path.join(
    FIGURES_DIR, "{dataset}_tf_target_edges_subtype_adeno_treatment_pd1_pd1_pathway.pdf"
)
TF_EXPRESSION_PD1_ADENO_PDF = os.path.join(
    FIGURES_DIR, "{dataset}_tf_expression_subtype_adeno_treatment_pd1_pd1_pathway.pdf"
)
MYC_LE_TARGETING_LINEAR_MODELS_FILE = os.path.join(RESULTS_DIR, "{dataset}_MYC_PD1_leading_edge_linear_models.tsv")
MYC_LE_TARGETING_LOGISTIC_MODELS_FILE = os.path.join(RESULTS_DIR, "{dataset}_MYC_PD1_leading_edge_logistic_models.tsv")
MYC_LE_TARGETING_LOGISTIC_LRT_FILE = os.path.join(RESULTS_DIR, "{dataset}_MYC_PD1_leading_edge_logistic_lrt.tsv")
MYC_LE_TARGETING_INTERACTION_RESULTS_FILE = os.path.join(RESULTS_DIR, "{dataset}_MYC_PD1_leading_edge_interaction_results.tsv")
MYC_LE_TARGETING_FOUR_PANEL_SUMMARY_FILE = os.path.join(FIGURES_DIR, "{dataset}_MYC_LE_targeting_four_panel_summary.pdf")

###############################################################################
# RULES
###############################################################################

include: "workflow/rules/download_SU2C_MARK.smk"
include: "workflow/rules/download_precomputed_SU2C_MARK.smk"
include: "workflow/rules/expression_preprocessing_SU2C_MARK.smk"

if RUN_NETWORK_POST_PROCESSING:
    include: "workflow/rules/network_post_processing_SU2C_MARK.smk"

if RUN_NETWORK_ANALYSIS:
    include: "workflow/rules/network_analysis_SU2C_MARK.smk"

include: "workflow/rules/immune_infiltration_SU2C_MARK.smk"
include: "workflow/rules/limma_indegrees_SU2C_MARK.smk"
include: "workflow/rules/limma_expression_SU2C_MARK.smk"
include: "workflow/rules/predictive_modeling_SU2C_MARK.smk"
include: "workflow/rules/differential_network_SU2C_MARK.smk"

###############################################################################
# TARGETS
###############################################################################

ALL_TARGETS = [
    rules.all_download_su2c_mark.input,
    rules.all_expression_preprocessing_su2c_mark.input,
    rules.all_immune_infiltration_su2c_mark.input,
    rules.all_limma_indegrees_su2c_mark.input,
    rules.all_limma_expression_su2c_mark.input,
    rules.all_predictive_modeling_su2c_mark.input,
    rules.all_differential_network_su2c_mark.input,
]

if RUN_NETWORK_POST_PROCESSING:
    ALL_TARGETS.append(rules.all_network_post_processing_su2c_mark.input)

if RUN_NETWORK_ANALYSIS:
    ALL_TARGETS.append(rules.all_network_analysis_su2c_mark.input)


rule all:
    default_target: True
    input:
        ALL_TARGETS
