###############################################################################
# DIFFERENTIAL EXPRESSION ANALYSIS — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Differential gene expression (limma) followed by pathway enrichment (FGSEA)
# on the PANDA expression matrix, for the adenocarcinoma / anti-PD-1 subsets.
# This is the expression-level counterpart of the in-degree analysis in
# rules/limma_indegrees_SU2C_MARK.smk.
#
# Inputs:
#   - {dataset}_expression_for_PANDA.tsv     (expression preprocessing)
#   - {dataset}_samples_for_PANDA.tsv        (expression preprocessing)
#   - clinical_filtered.txt                  (static input)
#   - c2.cp.reactome.v7.1.symbols.gmt        (static pathway gene sets)
#
# Rules:
#   - all_limma_expression_su2c_mark: target rule requesting all outputs
#   - lung_immuno_limma_expression: limma + FGSEA on expression for each
#     subtype / treatment / covariate / gene-set combination
#
# Outputs for each dataset:
#   - {dataset}_limma_results_expression_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt
#   - {dataset}_fgsea_results_expression_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt
#
# Script: lung_immuno_exp_limma.R
###############################################################################

rule all_limma_expression_su2c_mark:
    """
    Target rule: requests limma and FGSEA expression results for the
    adeno / PD-1 subset, with and without covariates.
    """
    input:
        expand(
            LIMMA_RESULTS_FILE_EXPRESSION,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"],
            covariates=COVARIATES,
            gmt=GMT_TYPES
        ),
        expand(
            FGSEA_RESULTS_FILE_EXPRESSION,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"],
            covariates=COVARIATES,
            gmt=GMT_TYPES
        )


rule lung_immuno_limma_expression:
    """
    limma on gene expression followed by FGSEA, for one subtype / treatment /
    covariate / gene-set combination.
    """
    input:
        expression_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET,
        clinical_file = CLINICAL_FILE_IMMUNO,
        pathway_gmt = lambda wc: GMT_FILES[wc.gmt]
    output:
        limma_results_file = LIMMA_RESULTS_FILE_EXPRESSION,
        fgsea_results_file = FGSEA_RESULTS_FILE_EXPRESSION
    log:
        "logs/limma_analysis_expression_{dataset}_{subtype}_{treatment}_{covariates}_{gmt}.log"
    message:
        "Performing limma analysis on expression for subtype={wildcards.subtype}, treatment={wildcards.treatment}, covariates={wildcards.covariates}, gmt={wildcards.gmt}"
    params:
        bin = config["bin"],
        subtype = lambda wc: wc.subtype,
        treatment = lambda wc: wc.treatment,
        covariates = lambda wc: "TRUE" if wc.covariates == "with_covariates" else "FALSE"
    wildcard_constraints:
        subtype = "all|adeno",
        treatment = "all|pd1",
        covariates = "with_covariates|no_covariates",
        gmt = "c2"
    shell:
        """
        Rscript {params.bin}/lung_immuno_exp_limma.R \
            --expression_file {input.expression_file} \
            --samples_file {input.samples_file} \
            --clinical_file {input.clinical_file} \
            --pathway_gmt_file {input.pathway_gmt} \
            --limma_results_file {output.limma_results_file} \
            --fgsea_results_file {output.fgsea_results_file} \
            --subtype_type {params.subtype} \
            --treatment_type {params.treatment} \
            --covariates {params.covariates} \
            &> {log}
        """