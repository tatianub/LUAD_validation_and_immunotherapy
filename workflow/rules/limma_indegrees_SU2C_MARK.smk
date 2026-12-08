###############################################################################
# DIFFERENTIAL IN-DEGREE ANALYSIS — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Differential analysis of gene in-degrees (limma) followed by pathway
# enrichment (FGSEA), for the adenocarcinoma / anti-PD-1 subsets.
#
# Inputs:
#   - {dataset}_indegrees.txt                       (network analysis)
#   - {dataset}_expression_for_PANDA.tsv            (expression preprocessing)
#   - {dataset}_samples_for_PANDA.tsv               (expression preprocessing)
#   - clinical_filtered.txt                         (static input)
#   - 41588_2023_1355_MOESM3_ESM.xlsx               (static input, extended clinical)
#   - c2.cp.reactome.v7.1.symbols.gmt               (static pathway gene sets)
#
# Rules:
#   - all_limma_indegrees_su2c_mark: target rule requesting all outputs
#   - lung_immuno_limma: limma + FGSEA for each subtype / treatment /
#     covariate / gene-set combination
#   - lung_immuno_indegree_all_models: fixed set of limma models (base model
#     plus covariate and sensitivity models) + FGSEA, adeno / PD-1 only
#   - summarise_all_models_fgsea: summarises one pathway across all models
#
# Outputs for each dataset:
#   - {dataset}_limma_results_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt
#   - {dataset}_fgsea_results_subtype_{subtype}_treatment_{treatment}_{covariates}_{gmt}.txt
#   - {dataset}_limma_results_all_models_subtype_adeno_treatment_pd1_{gmt}.txt
#   - {dataset}_fgsea_results_all_models_subtype_adeno_treatment_pd1_{gmt}.txt
#   - {dataset}_fgsea_summary_all_models_subtype_adeno_treatment_pd1_{gmt}.txt
#
# Scripts: lung_immuno_limma_indegrees.R, lung_immuno_indegree_all_models.R,
#          summarise_all_models_fgsea.R
###############################################################################

rule all_limma_indegrees_su2c_mark:
    """
    Target rule: requests limma and FGSEA results for all subtype, treatment,
    covariate and gene-set combinations, plus the all-models outputs
    (adeno / PD-1 only).
    """
    input:
        expand(
            LIMMA_RESULTS_FILE,
            dataset=DATASETS,
            subtype=SUBTYPES,
            treatment=TREATMENTS,
            covariates=COVARIATES,
            gmt=GMT_TYPES
        ),
        expand(
            FGSEA_RESULTS_FILE,
            dataset=DATASETS,
            subtype=SUBTYPES,
            treatment=TREATMENTS,
            covariates=COVARIATES,
            gmt=GMT_TYPES
        ),
        expand(
            LIMMA_RESULTS_FILE_ALL_MODELS,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"],
            gmt=GMT_TYPES
        ),
        expand(
            FGSEA_RESULTS_FILE_ALL_MODELS,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"],
            gmt=GMT_TYPES
        ),
        expand(
            FGSEA_ALL_MODELS_SUMMARY_FILE,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"],
            gmt=GMT_TYPES
        )


rule lung_immuno_limma:
    """
    limma on in-degrees followed by FGSEA, for one subtype / treatment /
    covariate / gene-set combination.
    """
    input:
        indegree_file = INDEGREES_DATASET,
        clinical_file = CLINICAL_FILE_IMMUNO,
        pathway_gmt = lambda wc: GMT_FILES[wc.gmt]
    output:
        limma_results_file = LIMMA_RESULTS_FILE,
        fgsea_results_file = FGSEA_RESULTS_FILE
    log:
        "logs/limma_analysis_{dataset}_{subtype}_{treatment}_{covariates}_{gmt}.log"
    message:
        "Performing limma analysis for subtype={wildcards.subtype}, treatment={wildcards.treatment}, covariates={wildcards.covariates}, gmt={wildcards.gmt}"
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
        Rscript {params.bin}/lung_immuno_limma_indegrees.R \
            --indegree_file {input.indegree_file} \
            --clinical_file {input.clinical_file} \
            --pathway_gmt_file {input.pathway_gmt} \
            --limma_results_file {output.limma_results_file} \
            --fgsea_results_file {output.fgsea_results_file} \
            --subtype_type {params.subtype} \
            --treatment_type {params.treatment} \
            --covariates {params.covariates} \
            &> {log}
        """


rule lung_immuno_indegree_all_models:
    """
    Fixed set of limma models (base model plus covariate and sensitivity
    models) on in-degrees, followed by FGSEA. No covariates flag is used.
    """
    input:
        indegree_file = INDEGREES_DATASET,
        clinical_file = CLINICAL_FILE_IMMUNO,
        clinical_file_extended = CLINICAL_FILE_EXTENDED_IMMUNO,
        expression_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET,
        pathway_gmt = lambda wc: GMT_FILES[wc.gmt]
    output:
        limma_results_file = LIMMA_RESULTS_FILE_ALL_MODELS,
        fgsea_results_file = FGSEA_RESULTS_FILE_ALL_MODELS
    log:
        "logs/limma_all_models_{dataset}_{subtype}_{treatment}_{gmt}.log"
    message:
        "Running fixed all-model limma set (M0 + covariate/sensitivity models; no covariates flag) for subtype={wildcards.subtype}, treatment={wildcards.treatment}, gmt={wildcards.gmt}"
    params:
        bin = config["bin"],
        subtype = lambda wc: wc.subtype,
        treatment = lambda wc: wc.treatment
    wildcard_constraints:
        subtype = "adeno",
        treatment = "pd1",
        gmt = "c2"
    shell:
        """
        Rscript {params.bin}/lung_immuno_indegree_all_models.R \
            --indegree_file {input.indegree_file} \
            --clinical_file {input.clinical_file} \
            --clinical_file_extended {input.clinical_file_extended} \
            --expression_file {input.expression_file} \
            --samples_file {input.samples_file} \
            --pathway_gmt_file {input.pathway_gmt} \
            --limma_results_file {output.limma_results_file} \
            --fgsea_results_file {output.fgsea_results_file} \
            --subtype_type {params.subtype} \
            --treatment_type {params.treatment} \
            &> {log}
        """


rule summarise_all_models_fgsea:
    """
    Summarise FGSEA results for one pathway across all limma models.
    """
    input:
        fgsea_results_file = FGSEA_RESULTS_FILE_ALL_MODELS
    output:
        summary_table = FGSEA_ALL_MODELS_SUMMARY_FILE
    log:
        "logs/summarise_all_models_fgsea_{dataset}_{subtype}_{treatment}_{gmt}.log"
    message:
        "Summarising all-model FGSEA for pathway={params.pathway}, subtype={wildcards.subtype}, treatment={wildcards.treatment}, gmt={wildcards.gmt}"
    params:
        bin = config["bin"],
        pathway = ALL_MODELS_SUMMARY_PATHWAY
    wildcard_constraints:
        subtype = "adeno",
        treatment = "pd1",
        gmt = "c2"
    shell:
        """
        Rscript {params.bin}/summarise_all_models_fgsea.R \
            --fgsea_results_file {input.fgsea_results_file} \
            --pathway {params.pathway} \
            --output_table {output.summary_table} \
            &> {log}
        """