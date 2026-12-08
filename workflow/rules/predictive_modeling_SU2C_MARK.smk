###############################################################################
# PREDICTIVE MODELING — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Logistic-regression models predicting response to anti-PD-1 therapy in
# lung adenocarcinoma, combining network in-degrees, expression and ESTIMATE
# immune scores.
#
# Inputs:
#   - {dataset}_indegrees.txt                       (network analysis)
#   - {dataset}_expression_for_PANDA.tsv            (expression preprocessing)
#   - {dataset}_samples_for_PANDA.tsv               (expression preprocessing)
#   - {dataset}_estimate_scores_transposed.tsv      (immune infiltration)
#   - {dataset}_fgsea_results_subtype_adeno_treatment_pd1_with_covariates_c2.txt
#                                                   (limma in-degrees)
#   - {dataset}_fgsea_results_all_models_subtype_adeno_treatment_pd1_c2.txt
#                                                   (limma in-degrees, all models)
#   - clinical_filtered.txt, 41588_2023_1355_MOESM3_ESM.xlsx,
#     c2.cp.reactome.v7.1.symbols.gmt               (static inputs)
#
# Rules:
#   - all_predictive_modeling_su2c_mark: target rule requesting all outputs
#   - predictive_modeling_without_tmb_with_immune: model without TMB, with
#     immune covariates, on the full adeno / PD-1 cohort
#   - predictive_modeling_tmb_subset: models on the subset with TMB data,
#     including ROC comparisons
#
# Outputs for each dataset:
#   - {dataset}_predictive_model_logistic_results_subtype_adeno_treatment_pd1.tsv
#   - {dataset}_predictive_model_logistic_results_tmb_subset_subtype_adeno_treatment_pd1.tsv
#   - {dataset}_predictive_model_roc_results_tmb_subset_subtype_adeno_treatment_pd1.tsv
#
# Scripts: predictive_modeling_without_TMB_with_immune_updated.R,
#          predictive_modeling_TMB_subset.R
###############################################################################

rule all_predictive_modeling_su2c_mark:
    """
    Target rule: requests the logistic-regression and ROC results of the
    predictive models for the adeno / PD-1 subset.
    """
    input:
        expand(
            PREDICTIVE_MODEL_LOGISTIC_RESULTS_FILE,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"]
        ),
        expand(
            PREDICTIVE_MODEL_LOGISTIC_RESULTS_FILE_TMB_SUBSET,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"]
        ),
        expand(
            PREDICTIVE_MODEL_ROC_RESULTS_FILE_TMB_SUBSET,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"]
        )


rule predictive_modeling_without_tmb_with_immune:
    """
    Logistic models of response without TMB, using in-degrees, expression
    and ESTIMATE immune scores.
    """
    input:
        indegree_file = INDEGREES_DATASET,
        clinical_file = CLINICAL_FILE_IMMUNO,
        expression_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET,
        immune_estimate = ESTIMATE_SCORES_TRANSPOSED_FILE,
        fgsea_results = FGSEA_RESULTS_FILE_PD1
    output:
        logistic_results = PREDICTIVE_MODEL_LOGISTIC_RESULTS_FILE
    log:
        "logs/predictive_modeling_without_tmb_with_immune_{dataset}_{subtype}_{treatment}.log"
    message:
        "Running predictive modeling without TMB with immune covariates for dataset={wildcards.dataset}, subtype={wildcards.subtype}, treatment={wildcards.treatment}"
    params:
        bin = config["bin"],
        subtype = lambda wc: wc.subtype,
        treatment = lambda wc: wc.treatment,
        seed = 2026
    wildcard_constraints:
        subtype = "adeno",
        treatment = "pd1"
    shell:
        """
        Rscript {params.bin}/predictive_modeling_without_TMB_with_immune_updated.R \
            --indegree_file {input.indegree_file} \
            --clinical_file {input.clinical_file} \
            --expression_file {input.expression_file} \
            --samples_file {input.samples_file} \
            --immune_estimate {input.immune_estimate} \
            --subtype_type {params.subtype} \
            --treatment_type {params.treatment} \
            --fgsea_results {input.fgsea_results} \
            --results_logistic_models {output.logistic_results} \
            > {log} 2>&1
        """


rule predictive_modeling_tmb_subset:
    """
    Predictive models on the subset of samples with TMB data, with ROC
    comparisons between models.
    """
    input:
        indegree_file = INDEGREES_DATASET,
        clinical_file = CLINICAL_FILE_IMMUNO,
        clinical_file_extended = CLINICAL_FILE_EXTENDED_IMMUNO,
        expression_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET,
        immune_estimate = ESTIMATE_SCORES_TRANSPOSED_FILE,
        pathway_gmt_file = PATHWAY_GMT_FILE,
        fgsea_results_tmb_subset = FGSEA_RESULTS_FILE_TMB_SUBSET
    output:
        logistic_results = PREDICTIVE_MODEL_LOGISTIC_RESULTS_FILE_TMB_SUBSET,
        roc_results = PREDICTIVE_MODEL_ROC_RESULTS_FILE_TMB_SUBSET
    log:
        "logs/predictive_modeling_tmb_subset_{dataset}_{subtype}_{treatment}.log"
    message:
        "Running predictive modeling for the TMB subset dataset={wildcards.dataset}, subtype={wildcards.subtype}, treatment={wildcards.treatment}"
    params:
        bin = config["bin"],
        subtype = lambda wc: wc.subtype,
        treatment = lambda wc: wc.treatment,
        seed = 2026
    wildcard_constraints:
        subtype = "adeno",
        treatment = "pd1"
    shell:
        """
        Rscript {params.bin}/predictive_modeling_TMB_subset.R \
            --indegree_file {input.indegree_file} \
            --clinical_file {input.clinical_file} \
            --clinical_file_extended {input.clinical_file_extended} \
            --expression_file {input.expression_file} \
            --samples_file {input.samples_file} \
            --immune_estimate {input.immune_estimate} \
            --subtype_type {params.subtype} \
            --treatment_type {params.treatment} \
            --pathway_gmt_file {input.pathway_gmt_file} \
            --fgsea_results_tmb_subset {input.fgsea_results_tmb_subset} \
            --results_logistic_models {output.logistic_results} \
            --results_roc_comparisons {output.roc_results} \
            > {log} 2>&1
        """