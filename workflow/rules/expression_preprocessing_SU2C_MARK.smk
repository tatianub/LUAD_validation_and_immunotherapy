###############################################################################
# EXPRESSION PREPROCESSING — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Preprocess TPM expression data from the SU2C-MARK immunotherapy cohort
# for PANDA.
#
# Raw input files (static, produced by rules/download_SU2C_MARK.smk):
#   - SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct        (RNA-seq TPM matrix)
#   - clinical_filtered.txt                          (filtered clinical metadata)
#
# Rules:
#   - all_expression_preprocessing_su2c_mark: target rule requesting all
#     preprocessing outputs for every dataset
#   - immune_cohort_data_preprocessing: preprocesses TPM expression for PANDA
#
# Outputs for each dataset:
#   - {dataset}_expression_for_PANDA.tsv  (processed gene expression)
#   - {dataset}_samples_for_PANDA.tsv     (samples retained for PANDA)
#   - {dataset}_pca_plots_expression.pdf  (PCA quality-control figure)
#
# Script: immune_cohort_data_preprocessing.R
###############################################################################

rule all_expression_preprocessing_su2c_mark:
    """
    Target rule: requests the preprocessed expression, sample and PCA files
    for every dataset listed in the config.
    """
    input:
        expand(DATASET_EXPRESSION_PANDA_FILE, dataset=DATASETS),
        expand(DATASET_SAMPLES_PANDA_DATASET, dataset=DATASETS),
        expand(PCA_PLOTS_EXPRESSION_FILE, dataset=DATASETS)


rule immune_cohort_data_preprocessing:
    input:
        tpm_file = IMMUNE_COHORT_TPM_FILE,
        clinical_file = CLINICAL_FILE_IMMUNO
    output:
        expression_output_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_output_file = DATASET_SAMPLES_PANDA_DATASET,
        pca_plot_file = PCA_PLOTS_EXPRESSION_FILE
    log:
        "logs/immune_cohort_data_preprocessing_{dataset}.log"
    message:
        "Preprocessing immune cohort TPM expression for {wildcards.dataset}"
    params:
        bin = config["bin"]
    shell:
        """
        Rscript {params.bin}/immune_cohort_data_preprocessing.R \
            --tpm_file {input.tpm_file} \
            --clinical_file {input.clinical_file} \
            --expression_output_file {output.expression_output_file} \
            --samples_output_file {output.samples_output_file} \
            --pca_plot_file {output.pca_plot_file} \
            &> {log}
        """