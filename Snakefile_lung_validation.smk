# Required modules:
# module load snakemake/7.23.1-foss-2022a
# module load R-bundle-Bioconductor/3.15-foss-2022a-R-4.2.1
#
# Dry run:
# snakemake -s Snakefile_lung_validation.smk --cores 1 -np
#
# Execute:
# snakemake -s Snakefile_lung_validation.smk --cores 1

###############################################################################
# OPTIONAL NETWORK STEP
###############################################################################
# Network reconstruction (PANDA / LIONESS) is done outside of this pipeline,
# so the step that uses its output is optional (default: off):
#
#   run_network_post_processing   LIONESS mapping, merging, quantile
#                                 normalization, edge files, and network
#                                 analysis (in-degrees, out-degrees, CD274
#                                 network, PCA)
#
# Set it in config_lung_validation.yaml or on the command line, e.g.
#   snakemake -s Snakefile_lung_validation.smk --cores 1 \
#             --config run_network_post_processing=True
#
# When it is off, the precomputed in-degrees of the cohorts
#   {results_dir}/{dataset}_indegrees_norm.txt
# are downloaded from Zenodo (set zenodo_base_url in the config; see
# download_precomputed_indegrees_cohorts_validation.smk). They are the only
# network files used downstream. The TCGA_LUAD in-degrees are always
# downloaded this way (they are never computed by this pipeline).
#
# The clinical resource files (resources/clinical_TCGA_LUAD.txt and
# resources/GSE30129_clinical_data_pdf.txt) are downloaded from the same
# Zenodo record, in resources_validation.zip. The Reactome gene sets
# (resources/c2.cp.reactome.v7.1.symbols.gmt) are downloaded from MSigDB
# (see download_resources_validation.smk).
###############################################################################

###############################################################################
# LIBRARIES AND CONFIGURATION
###############################################################################

import os
import re

configfile: "config_lung_validation.yaml"

DATA_DIR = config["data_dir"]
RESULTS_DIR = config["results_dir"]

# Optional network step (see header). Network post-processing and network
# analysis are one step here: RUN_NETWORK_ANALYSIS only tells the download
# rules whether the cohort in-degrees are computed or downloaded.
RUN_NETWORK_POST_PROCESSING = config.get("run_network_post_processing", False)
RUN_NETWORK_ANALYSIS = RUN_NETWORK_POST_PROCESSING

# Zenodo record with the precomputed in-degrees and resource files
ZENODO_BASE_URL = config.get("zenodo_base_url", "")

###############################################################################
# FILE PATHS
###############################################################################

# LUAD_Chen

CHEN_DIR = os.path.join(DATA_DIR, "LUAD_Chen")

CHEN_ORIGINAL_EXPRESSION_FILE = os.path.join(
    CHEN_DIR, "Expr_tumor.txt"
)

LUAD_Chen_CLINICAL_FILE = os.path.join(
    CHEN_DIR, "meta_tumor.txt"
)

LUAD_Chen_CLINICAL_FILE_FROM_PUBLICATION = os.path.join(
    CHEN_DIR, "41588_2019_569_MOESM3_ESM.xlsx"
)


# GSE81089

GSE81089_DIR = os.path.join(DATA_DIR, "GSE81089")

LUAD_GSE81089_ORIGINAL_EXPRESSION_FILE = os.path.join(
    GSE81089_DIR,
    "GSE81089_norm_counts_TPM_GRCh38.p13_NCBI.tsv"
)

LUAD_GSE81089_SERIES_MATRIX = os.path.join(
    GSE81089_DIR,
    "GSE81089_series_matrix.txt"
)
LUAD_GSE81089_SAMPLES_FILE = os.path.join(
    GSE81089_DIR,
    "sample_annotation_GSE81089.txt"
)
LUAD_GSE81089_ANNOTATION_FILE = os.path.join(DATA_DIR, "cohorts_info",
    "Human.GRCh38.p13.annot.tsv"
)

# LUAD_Okayama

OKAYAMA_DIR = os.path.join(DATA_DIR, "LUAD_Okayama")

OKAYAMA_ORIGINAL_EXPRESSION_FILE = os.path.join(
    OKAYAMA_DIR,
    "Lung.cancer.ADENO.GSE31210.HGU133Plus2_EntrezCDF.data.RDS"
)

OKAYAMA_SERIES_MATRIX = os.path.join(
    OKAYAMA_DIR,
    "GSE31210_series_matrix.txt"
)

# LUAD_Dolgalev
DOLGALEV_DIR = os.path.join(DATA_DIR, "LUAD_Dolgalev")

LUAD_Dolgalev_CLINICAL_FILE = os.path.join(
    DOLGALEV_DIR, "meta_tumor_normal.txt"
)

# Standard GEO datasets

GEO_DATASETS = [
    "GSE13213",
    "GSE41271",
    "GSE42127",
    "GSE50081",
    "GSE37745",
    "GSE30219"
]

GEO_DATASET_PATTERN = "|".join(
    re.escape(dataset) for dataset in GEO_DATASETS
)

DATASET_ORIGINAL_EXPRESSION_FILE = os.path.join(
    DATA_DIR, "{dataset}", "{dataset}_expression.RData"
)

DATASET_ORIGINAL_PROBE_ANNOTATION_FILE = os.path.join(
    DATA_DIR, "{dataset}", "{dataset}_probe_annotation.RData"
)

DATASET_ORIGINAL_CLINICAL_FILE = os.path.join(
    DATA_DIR, "{dataset}", "{dataset}_clinical.RData"
)

DOLGALEV_ORIGINAL_EXPRESSION_FILE = os.path.join(
    DOLGALEV_DIR, "rna-counts-normalized-n246.csv"
)


# Feature annotation files
DATASET_PROBE_ANNOTATION_FILE = os.path.join(
    DATA_DIR, "{dataset}", "{dataset}_probe_annotation.RData"
)

DATASET_FEATURE_FILE = os.path.join(
    DATA_DIR, "cohorts_info", "{dataset}_features.txt"
)

GEO_FEATURE_DATASETS = [
    "GSE13213",
    "GSE41271",
    "GSE42127"
]

FEATURES_HGU133PLUS2 = os.path.join(DATA_DIR, "cohorts_info", "HGU133_features.txt")


# THIS FILE IS PROVIDED BY THE PUBLICATION AND MUST BE PLACED IN resources/ DIRECTORY
GSE30219_PUBLICATION_CLINICAL_RESOURCE = os.path.join(
    "resources", "GSE30129_clinical_data_pdf.txt"
)

GSE30219_PUBLICATION_CLINICAL = os.path.join(
    DATA_DIR, "GSE30219", "GSE30129_clinical_data_pdf.txt"
)


###############################################################################
# EXPRESSION PREPROCESSING PATHS
###############################################################################

FIGURES_DIR = config["figures_dir"]
PANDA_DIR = config["panda_dir"]

# Standard GEO datasets
EXPRESSION_PCA_FIGURE = os.path.join(
    FIGURES_DIR, "{dataset}_pca_analysis.pdf"
)

DATASET_EXPRESSION_PANDA_FILE = os.path.join(
    PANDA_DIR, "{dataset}_expression_for_PANDA.tsv"
)

DATASET_SAMPLES_PANDA_DATASET = os.path.join(
    PANDA_DIR, "{dataset}_samples_for_PANDA.tsv"
)

# LUAD_Dolgalev
DOLGALEV_OUTPUT_PCA_FILE = os.path.join(
    FIGURES_DIR, "LUAD_Dolgalev_pca_analysis.pdf"
)
DOLGALEV_EXPRESSION_PANDA = os.path.join(
    PANDA_DIR, "LUAD_Dolgalev_expression_for_PANDA.tsv"
)
DOLGALEV_SAMPLES_PANDA = os.path.join(
    PANDA_DIR, "LUAD_Dolgalev_samples_for_PANDA.tsv"
)

# LUAD_Chen
CHEN_OUTPUT_PCA_FILE = os.path.join(
    FIGURES_DIR, "LUAD_Chen_pca_analysis.pdf"
)
CHEN_EXPRESSION_PANDA = os.path.join(
    PANDA_DIR, "LUAD_Chen_expression_for_PANDA.tsv"
)
CHEN_SAMPLES_PANDA = os.path.join(
    PANDA_DIR, "LUAD_Chen_samples_for_PANDA.tsv"
)

# GSE81089
LUAD_GSE81089_OUTPUT_PCA_FILE = os.path.join(
    FIGURES_DIR, "GSE81089_pca_analysis.pdf"
)
GSE81089_EXPRESSION_PANDA = os.path.join(
    PANDA_DIR, "GSE81089_expression_for_PANDA.tsv"
)
GSE81089_SAMPLES_PANDA = os.path.join(
    PANDA_DIR, "GSE81089_samples_for_PANDA.tsv"
)

# LUAD_Okayama
OKAYAMA_OUTPUT_PCA_FILE = os.path.join(
    FIGURES_DIR, "LUAD_Okayama_pca_analysis.pdf"
)
OKAYAMA_EXPRESSION_PANDA = os.path.join(
    PANDA_DIR, "LUAD_Okayama_expression_for_PANDA.tsv"
)
OKAYAMA_SAMPLES_PANDA = os.path.join(
    PANDA_DIR, "LUAD_Okayama_samples_for_PANDA.tsv"
)

###############################################################################
# FEATURE FILE MAPPING
###############################################################################

FEATURES_GSE13213 = os.path.join(
    DATA_DIR, "cohorts_info", "GSE13213_features.txt"
)
FEATURES_GSE41271 = os.path.join(
    DATA_DIR, "cohorts_info", "GSE41271_features.txt"
)
FEATURES_GSE42127 = os.path.join(
    DATA_DIR, "cohorts_info", "GSE42127_features.txt"
)



DATASET_FEATURE_FILES = {
    "GSE13213": FEATURES_GSE13213,
    "GSE41271": FEATURES_GSE41271,
    "GSE42127": FEATURES_GSE42127,
    "GSE50081": FEATURES_HGU133PLUS2,
    "GSE37745": FEATURES_HGU133PLUS2,
    "GSE30219": FEATURES_HGU133PLUS2
}

PREPROCESS_EXPRESSION_DATASETS = [
    dataset for dataset in GEO_DATASETS
    if dataset in DATASET_FEATURE_FILES
]

PREPROCESS_EXPRESSION_DATASET_PATTERN = "|".join(
    re.escape(dataset)
    for dataset in PREPROCESS_EXPRESSION_DATASETS
)

def get_dataset_feature_file(wildcards):
    return DATASET_FEATURE_FILES[wildcards.dataset]


###############################################################################
# NETWORK POST-PROCESSING PATHS
###############################################################################
NETWORKS_DIR = config.get("networks_dir", "networks")
MERGED_NETWORKS_DIR = config.get("merged_networks_dir", "merged_networks")

NETWORK_DIR_DATASET = os.path.join(
    NETWORKS_DIR, "{dataset}"
)

LIONESS_SAMPLE_MAPPING_DATASET = os.path.join(
    PANDA_DIR, "{dataset}_lioness_sample_mapping.txt"
)

MERGED_NETWORKS_FILE_DATASET = os.path.join(
    MERGED_NETWORKS_DIR, "{dataset}_merged_net_raw.RData"
)

MERGED_NETWORKS_FILE_DATASET_NORMALIZED = os.path.join(
    MERGED_NETWORKS_DIR, "{dataset}_merged_net_norm.RData"
)

PANDA_NETWORK_FILE_DATASET = os.path.join(
    NETWORKS_DIR, "{dataset}", "panda_net.txt"
)

NETWORK_EDGE_FILE_DATASET = os.path.join(
    PANDA_DIR, "{dataset}_network_edges.txt"
)

###############################################################################
# CLINICAL PREPROCESSING PATHS
###############################################################################

# Output clinical file for each dataset
CLINICAL_FILE_OUTPUT = os.path.join(
    DATA_DIR, "{dataset}", "clinical_subset_all.txt"
)

# TCGA_LUAD clinical input 

# TCGA_LUAD clinical data provided in resources/
TCGA_LUAD_CLINICAL_RESOURCE = os.path.join(
    "resources", "clinical_TCGA_LUAD.txt"
)

TCGA_LUAD_CLINICAL_FILE = os.path.join(
    DATA_DIR, "TCGA_LUAD", "clinical_TCGA_LUAD.txt"
)


###############################################################################
# CLINICAL DATASET CONFIGURATION
###############################################################################

# Define clinical input files and R script arguments for each dataset.
# GEO datasets reuse the clinical file path defined in the download section.

VALIDATION_DATASETS = {
    "GSE30219": {
        "input": {
            "clinical_file": DATASET_ORIGINAL_CLINICAL_FILE.format(dataset="GSE30219"),
            "publication_clinical": GSE30219_PUBLICATION_CLINICAL,
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
            "--clinical_file_from_publication": "publication_clinical",
        },
    },

    "GSE13213": {
        "input": {
            "clinical_file": DATASET_ORIGINAL_CLINICAL_FILE.format(dataset="GSE13213"),
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
        },
    },

    "GSE41271": {
        "input": {
            "clinical_file": DATASET_ORIGINAL_CLINICAL_FILE.format(dataset="GSE41271"),
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
        },
    },

    "GSE42127": {
        "input": {
            "clinical_file": DATASET_ORIGINAL_CLINICAL_FILE.format(dataset="GSE42127"),
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
        },
    },

    "GSE50081": {
        "input": {
            "clinical_file": DATASET_ORIGINAL_CLINICAL_FILE.format(dataset="GSE50081"),
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
        },
    },

    "GSE37745": {
        "input": {
            "clinical_file": DATASET_ORIGINAL_CLINICAL_FILE.format(dataset="GSE37745"),
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
        },
    },

    "GSE81089": {
        "input": {
            "gse_series_matrix": LUAD_GSE81089_SERIES_MATRIX,
        },
        "arg_map": {
            "--gse_series_matrix_file": "gse_series_matrix",
        },
    },

    "LUAD_Dolgalev": {
        "input": {
            "clinical_file": LUAD_Dolgalev_CLINICAL_FILE,
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
        },
    },

    "LUAD_Okayama": {
        "input": {
            "gse_series_matrix": OKAYAMA_SERIES_MATRIX,
        },
        "arg_map": {
            "--gse_series_matrix_file": "gse_series_matrix",
        },
    },

    "LUAD_Chen": {
        "input": {
            "clinical_file": LUAD_Chen_CLINICAL_FILE,
            "publication_clinical": LUAD_Chen_CLINICAL_FILE_FROM_PUBLICATION,
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
            "--clinical_file_from_publication": "publication_clinical",
        },
    },

    "TCGA_LUAD": {
        "input": {
            "clinical_file": TCGA_LUAD_CLINICAL_FILE,
        },
        "arg_map": {
            "--clinical_file": "clinical_file",
        },
    },
}

###############################################################################
# NETWORK ANALYSIS PATHS
###############################################################################
NETWORK_POSTPROCESSING_DATASETS = [
    "GSE13213",
    "GSE41271",
    "GSE42127",
    "GSE50081",
    "GSE37745",
    "GSE30219",
    "GSE81089",
    "LUAD_Okayama",
    "LUAD_Chen",
    "LUAD_Dolgalev"
]

MERGED_NETWORKS_FILE_DATASET_NORM_RAW = os.path.join(
    MERGED_NETWORKS_DIR, "{dataset}_merged_net_{norm}.RData"
)

OUTDEGREES_DATASET = os.path.join(
    RESULTS_DIR, "{dataset}_outdegrees_{norm}.txt"
)

PCA_INDEGREES_DATASET = os.path.join(
    FIGURES_DIR, "{dataset}_PCA_indegrees_{norm}.pdf"
)

PD1_NETWORK_DATASET = os.path.join(
    RESULTS_DIR, "{dataset}_network_CD274_{norm}.RData"
)

###############################################################################
# PD-1 PATHWAY VALIDATION PATHS
###############################################################################

# Reactome pathway definitions
PATHWAY_GMT_FILE = os.path.join(
    "resources", "c2.cp.reactome.v7.1.symbols.gmt"
)

# Network indegree results
INDEGREES_DATASET = os.path.join(
    RESULTS_DIR, "{dataset}_indegrees_{norm}.txt"
)

# Cohort-specific Cox regression and GSEA results
GSEA_UNIVARIATE_COX_RESULTS_DATASET = os.path.join(
    RESULTS_DIR, "{dataset}_gsea_univariate_cox_results_{norm}.txt"
)

# Combined PD-1 pathway validation figure
PD1_VALIDATION_PLOT = os.path.join(
    FIGURES_DIR, "gsea_univariate_cox_results_validation.pdf"
)
PD1_VALIDATION_TABLE_INDEGREE = os.path.join(
    RESULTS_DIR, "gsea_univariate_cox_results_validation_table_indegree.txt"
)
PD1_VALIDATION_TABLE_EXPRESSION = os.path.join(
    RESULTS_DIR, "gsea_univariate_cox_results_validation_table_expression.txt"
)

# for expression

GSEA_UNIVARIATE_COX_EXPRESSION_RESULTS_DATASET = os.path.join(
    RESULTS_DIR, "{dataset}_gsea_univariate_cox_expression_results.txt"
)

FIGURE_GSEA_UNIVARIATE_COX_EXPRESSION_VALIDATION = os.path.join(
    FIGURES_DIR, "gsea_univariate_cox_results_validation_expression.pdf"
)

###############################################################################
# CLINICAL PREPROCESSING HELPER FUNCTIONS
###############################################################################

# Construct dataset-specific command-line arguments for the R scripts.
def make_clinical_args(wildcards, input):
    return " ".join(
        f"{flag} {input[input_name]}"
        for flag, input_name in VALIDATION_DATASETS[wildcards.dataset]["arg_map"].items()
    )
    

include: "workflow/rules/download_expression_data_cohorts_validation.smk"
include: "workflow/rules/preprocess_expression_data_cohorts_validation.smk"
include: "workflow/rules/download_precomputed_indegrees_cohorts_validation.smk"
include: "workflow/rules/download_resources_validation.smk"

if RUN_NETWORK_POST_PROCESSING:
    include: "workflow/rules/network_post_processing_cohorts_validation.smk"

include: "workflow/rules/preprocess_clinical_data_cohorts_validation.smk"
include: "workflow/rules/pd1_pathway_validation_cohorts.smk"


ALL_TARGETS = [
    rules.all_download.input,
    rules.all_expression.input,
    rules.all_clinical.input,
    rules.all_pd1_validation.input,
]

if RUN_NETWORK_POST_PROCESSING:
    ALL_TARGETS.append(rules.all_network_postprocessing.input)


rule all:
    default_target: True
    input:
        ALL_TARGETS
