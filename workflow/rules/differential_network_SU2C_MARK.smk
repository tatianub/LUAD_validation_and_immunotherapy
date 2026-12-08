###############################################################################
# DIFFERENTIAL NETWORK ANALYSIS — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Differential edge analysis (limma) and TF enrichment (FGSEA) between
# responders and non-responders, followed by figures and MYC leading-edge
# targeting analysis for PD-1 pathway TFs in lung adenocarcinoma.
#
# Inputs:
#   - {dataset}_merged_net_normalized.RData   (network post-processing)
#   - {dataset}_network_edges.txt             (network post-processing)
#   - {dataset}_expression_for_PANDA.tsv      (expression preprocessing)
#   - {dataset}_samples_for_PANDA.tsv         (expression preprocessing)
#   - {dataset}_fgsea_results_subtype_adeno_treatment_pd1_with_covariates_c2.txt
#                                             (limma in-degrees)
#   - clinical_filtered.txt, 41588_2023_1355_MOESM3_ESM.xlsx,
#     c2.cp.reactome.v7.1.symbols.gmt, tf_prior_names_fixed.tsv
#                                             (static inputs)
#
# Rules:
#   - all_differential_network_su2c_mark: target rule requesting all outputs
#   - differential_network_analysis: limma on edges + FGSEA on TFs
#   - plot_tf_pathway_enrichment: lollipop plot of TF and pathway enrichment
#     for PD-1 signaling (adeno / PD-1)
#   - plot_pd1_tf_edges_expression_adeno: boxplots of PD-1 pathway TF-edge
#     weights and TF expression
#   - myc_le_targeting_analysis: models of MYC targeting of PD-1 pathway
#     leading-edge genes
#
# Outputs:
#   - {dataset}_limma_results_on_edges_subtype_adeno_treatment_pd1_{gmt}.txt
#   - {dataset}_tf_enrichment_subtype_adeno_treatment_pd1_{gmt}.txt
#   - pathway_enrichment_tf_lollipop_plot.pdf
#   - {dataset}_tf_target_edges_subtype_adeno_treatment_pd1_pd1_pathway.pdf
#   - {dataset}_tf_expression_subtype_adeno_treatment_pd1_pd1_pathway.pdf
#   - {dataset}_MYC_PD1_leading_edge_{linear_models,logistic_models,
#     logistic_lrt,interaction_results}.tsv
#   - {dataset}_MYC_LE_targeting_four_panel_summary.pdf
#
# Scripts: differential_edges_TFs.R, plot_PD1_signaling_TF_enrichment_results.R,
#          plot_pd1_TF_edges_expression.R, MYC_LE_targeting_analysis.R
###############################################################################

rule all_differential_network_su2c_mark:
    """
    Target rule: requests the differential network results, enrichment
    figures and MYC leading-edge targeting outputs.
    """
    input:
        expand(
            LIMMA_EDGES_FILE,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"],
            gmt=GMT_TYPES
        ),
        expand(
            TF_ENRICHMENT_FILE,
            dataset=DATASETS,
            subtype=["adeno"],
            treatment=["pd1"],
            gmt=GMT_TYPES
        ),
        ENRICHMENT_PLOT_LOLLIPOP_PDF,
        expand(TF_TARGET_EDGES_PD1_ADENO_PDF, dataset=DATASETS),
        expand(TF_EXPRESSION_PD1_ADENO_PDF, dataset=DATASETS),
        expand(MYC_LE_TARGETING_LINEAR_MODELS_FILE, dataset=DATASETS),
        expand(MYC_LE_TARGETING_LOGISTIC_MODELS_FILE, dataset=DATASETS),
        expand(MYC_LE_TARGETING_LOGISTIC_LRT_FILE, dataset=DATASETS),
        expand(MYC_LE_TARGETING_INTERACTION_RESULTS_FILE, dataset=DATASETS),
        expand(MYC_LE_TARGETING_FOUR_PANEL_SUMMARY_FILE, dataset=DATASETS)


rule differential_network_analysis:
    """
    limma on network edges followed by FGSEA on TFs, for one subtype /
    treatment / gene-set combination.
    """
    input:
        network = MERGED_NETWORKS_FILE_DATASET_NORMALIZED,
        edges = NETWORK_EDGE_FILE_DATASET,
        clinical = CLINICAL_FILE_IMMUNO,
        gmt_file = lambda wc: GMT_FILES[wc.gmt]
    output:
        limma_res_edges = LIMMA_EDGES_FILE,
        fgsea_res_TFs = TF_ENRICHMENT_FILE
    log:
        "logs/differential_network_analysis_{dataset}_{subtype}_{treatment}_{gmt}.log"
    message:
        "Performing differential network analysis for {wildcards.dataset} with subtype={wildcards.subtype}, treatment={wildcards.treatment}, gmt={wildcards.gmt}"
    params:
        bin = config["bin"],
        subtype = lambda wc: wc.subtype,
        treatment = lambda wc: wc.treatment,
        cores = 30
    shell:
        """
        Rscript {params.bin}/differential_edges_TFs.R \
            --network_file {input.network} \
            --edges_file {input.edges} \
            --gmt_file {input.gmt_file} \
            --clinical_file {input.clinical} \
            --subtype_type {params.subtype} \
            --treatment_type {params.treatment} \
            --limma_results_edges {output.limma_res_edges} \
            --fgsea_results {output.fgsea_res_TFs} \
            --num_cores {params.cores} \
            &> {log}
        """


rule plot_tf_pathway_enrichment:
    """
    Lollipop plot combining TF enrichment and pathway enrichment results
    for PD-1 signaling in lung adenocarcinoma.
    """
    input:
        tf_res = TF_ENRICHMENT_FILE_PD1_ADENO,
        path_res = PATHWAY_ENRICHMENT_FILE_PD1_ADENO,
        motif = MOTIF_PRIOR_FILE
    output:
        lollipop_figure = ENRICHMENT_PLOT_LOLLIPOP_PDF
    log:
        "logs/plot_tf_pathway_enrichment.log"
    message:
        "Plotting TF and pathway enrichment for PD1 signaling in adenocarcinoma"
    params:
        bin = config["bin"],
        padj_path = 0.05,
        padj_tfs = 0.01,
        es_path = 0.5,
        es_tfs = 0.5
    shell:
        """
        Rscript {params.bin}/plot_PD1_signaling_TF_enrichment_results.R \
            --results_enrichment_tfs {input.tf_res} \
            --results_enrichment_pathways {input.path_res} \
            --motif_prior {input.motif} \
            --output_file {output.lollipop_figure} \
            --padj_threshold_pathways {params.padj_path} \
            --padj_threshold_tfs {params.padj_tfs} \
            --es_threshold_pathways {params.es_path} \
            --es_threshold_tfs {params.es_tfs} \
            &> {log}
        """


rule plot_pd1_tf_edges_expression_adeno:
    """
    Boxplots of PD-1 pathway TF-target edge weights and TF expression
    in adenocarcinoma, anti-PD-1 treated samples.
    """
    input:
        clinical_file = CLINICAL_FILE_IMMUNO,
        gmt_file = PATHWAY_GMT_FILE,
        network_file = MERGED_NETWORKS_FILE_DATASET_NORMALIZED,
        edges_file = NETWORK_EDGE_FILE_DATASET,
        expression_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET
    output:
        tf_target_edges_plot = TF_TARGET_EDGES_PD1_ADENO_PDF,
        tf_expression_plot = TF_EXPRESSION_PD1_ADENO_PDF
    log:
        "logs/plot_pd1_tf_edges_expression_adeno_{dataset}.log"
    message:
        "Plotting PD1 pathway TF-edge and TF-expression boxplots for adeno subtype"
    params:
        bin = config["bin"],
        histo_subtype = "adeno",
        treatment_type = "pd1",
        seed = 2025
    shell:
        """
        Rscript {params.bin}/plot_pd1_TF_edges_expression.R \
            --clinical_file {input.clinical_file} \
            --gmt_file {input.gmt_file} \
            --network_file {input.network_file} \
            --edges_file {input.edges_file} \
            --expression_file {input.expression_file} \
            --samples_file {input.samples_file} \
            --histo_subtype {params.histo_subtype} \
            --treatment_type {params.treatment_type} \
            --seed {params.seed} \
            --tf_target_edges_pd1_boxplot {output.tf_target_edges_plot} \
            --tf_expression_boxplot {output.tf_expression_plot} \
            &> {log}
        """


rule myc_le_targeting_analysis:
    """
    Linear and logistic models of MYC targeting of PD-1 pathway
    leading-edge genes, with a four-panel summary figure.
    """
    input:
        clinical_file = CLINICAL_FILE_IMMUNO,
        network_file = MERGED_NETWORKS_FILE_DATASET_NORMALIZED,
        edges_file = NETWORK_EDGE_FILE_DATASET,
        expression_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET,
        clinical_file_cnv = CLINICAL_FILE_EXTENDED_IMMUNO,
        tf_fgsea_file = TF_ENRICHMENT_FILE_PD1_ADENO
    output:
        linear_models = MYC_LE_TARGETING_LINEAR_MODELS_FILE,
        logistic_models = MYC_LE_TARGETING_LOGISTIC_MODELS_FILE,
        logistic_lrt = MYC_LE_TARGETING_LOGISTIC_LRT_FILE,
        interaction_results = MYC_LE_TARGETING_INTERACTION_RESULTS_FILE,
        four_panel_summary = MYC_LE_TARGETING_FOUR_PANEL_SUMMARY_FILE
    log:
        "logs/myc_le_targeting_analysis_{dataset}.log"
    message:
        "Analyzing MYC leading-edge targeting for {wildcards.dataset}"
    params:
        bin = config["bin"],
        histo_subtype = "adeno",
        treatment_type = "pd1",
        cnv_sheet = MYC_CNV_SHEET
    shell:
        """
        Rscript {params.bin}/MYC_LE_targeting_analysis.R \
            --clinical_file {input.clinical_file} \
            --network_file {input.network_file} \
            --edges_file {input.edges_file} \
            --expression_file {input.expression_file} \
            --samples_file {input.samples_file} \
            --clinical_file_cnv {input.clinical_file_cnv} \
            --cnv_sheet {params.cnv_sheet} \
            --tf_fgsea_file {input.tf_fgsea_file} \
            --histo_subtype {params.histo_subtype} \
            --treatment_type {params.treatment_type} \
            --linear_models_file {output.linear_models} \
            --logistic_models_file {output.logistic_models} \
            --logistic_lrt_file {output.logistic_lrt} \
            --interaction_results_file {output.interaction_results} \
            --four_panel_summary_file {output.four_panel_summary} \
            &> {log}
        """