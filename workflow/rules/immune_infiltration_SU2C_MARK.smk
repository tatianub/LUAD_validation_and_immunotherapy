###############################################################################
# IMMUNE INFILTRATION — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Estimate immune/stromal scores with ESTIMATE and correlate TF/MYC network
# activity and expression with immune infiltration.
#
# Inputs:
#   - {dataset}_expression_for_PANDA.tsv      (expression preprocessing)
#   - {dataset}_samples_for_PANDA.tsv         (expression preprocessing)
#   - {dataset}_merged_net_normalized.RData   (network post-processing)
#   - {dataset}_network_edges.txt             (network post-processing)
#   - {dataset}_outdegrees.txt                (network analysis)
#   - clinical_filtered.txt, c2.cp.reactome.v7.1.symbols.gmt,
#     SU2C-MARK_Harmonized_Curated_Sets_SF_v1.txt   (static inputs)
#
# Rules:
#   - all_immune_infiltration_su2c_mark: target rule requesting all outputs
#     for every dataset
#   - estimate_scores: runs ESTIMATE on the PANDA expression matrix
#   - tf_immune_infiltration_correlations: correlates MYC / PD-1 pathway TF
#     out-degrees and MYC expression with immune infiltration
#
# Outputs for each dataset:
#   ESTIMATE:
#     - {dataset}_estimate_expression.gct            (expression in GCT format)
#     - {dataset}_estimate_expression_filtered.gct   (common-gene filtered GCT)
#     - {dataset}_estimate_scores.gct                (ESTIMATE scores)
#     - {dataset}_estimate_scores_transposed.tsv     (scores, samples as rows)
#   Correlations:
#     - {dataset}_MYC_PD1_outdegree_vs_immune_correlations.{pdf,tsv}
#     - {dataset}_MYC_total_outdegree_vs_immune_correlations.{pdf,tsv}
#     - {dataset}_TF_PD1_outdegree_vs_immune_heatmap.pdf
#     - {dataset}_TF_PD1_outdegree_vs_immune_correlations.tsv
#     - {dataset}_MYC_expression_vs_immune_correlations.{pdf,tsv}
#
# Scripts: estimate.R, tf_immune_infiltration_correlations.R
###############################################################################

rule all_immune_infiltration_su2c_mark:
    """
    Target rule: requests the ESTIMATE scores and all immune infiltration
    correlation outputs for every dataset listed in the config.
    """
    input:
        expand(ESTIMATE_EXPRESSION_GCT_FILE, dataset=DATASETS),
        expand(ESTIMATE_EXPRESSION_FILTERED_GCT_FILE, dataset=DATASETS),
        expand(ESTIMATE_SCORES_GCT_FILE, dataset=DATASETS),
        expand(ESTIMATE_SCORES_TRANSPOSED_FILE, dataset=DATASETS),
        expand(MYC_PD1_IMMUNE_PLOT_FILE, dataset=DATASETS),
        expand(MYC_PD1_IMMUNE_TABLE_FILE, dataset=DATASETS),
        expand(MYC_TOTAL_IMMUNE_PLOT_FILE, dataset=DATASETS),
        expand(MYC_TOTAL_IMMUNE_TABLE_FILE, dataset=DATASETS),
        expand(TF_PD1_IMMUNE_HEATMAP_FILE, dataset=DATASETS),
        expand(TF_PD1_IMMUNE_TABLE_FILE, dataset=DATASETS),
        expand(MYC_EXPRESSION_IMMUNE_PLOT_FILE, dataset=DATASETS),
        expand(MYC_EXPRESSION_IMMUNE_TABLE_FILE, dataset=DATASETS)


rule estimate_scores:
    """
    Run ESTIMATE to compute stromal, immune and ESTIMATE scores per sample.
    """
    input:
        expr_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET
    output:
        expression_gct = ESTIMATE_EXPRESSION_GCT_FILE,
        expression_filtered_gct = ESTIMATE_EXPRESSION_FILTERED_GCT_FILE,
        scores_gct = ESTIMATE_SCORES_GCT_FILE,
        scores_tsv = ESTIMATE_SCORES_TRANSPOSED_FILE
    log:
        "logs/estimate_scores_{dataset}.log"
    message:
        "Running ESTIMATE for {wildcards.dataset}"
    params:
        bin = config["bin"]
    shell:
        """
        Rscript {params.bin}/estimate.R \
            --expr_file {input.expr_file} \
            --samples_file {input.samples_file} \
            --output_expression_gct_file {output.expression_gct} \
            --output_expression_gct_file_filtered {output.expression_filtered_gct} \
            --output_estimate_scores_gct_file {output.scores_gct} \
            --output_estimate_scores_tsv_file_transposed {output.scores_tsv} \
            > {log} 2>&1
        """


rule tf_immune_infiltration_correlations:
    """
    Correlate MYC / PD-1 pathway TF out-degrees and MYC expression with
    immune infiltration in the adenocarcinoma, anti-PD-1 treated samples.
    """
    input:
        clinical_file = CLINICAL_FILE_IMMUNO,
        gmt_file = PATHWAY_GMT_FILE,
        network_file = MERGED_NETWORKS_FILE_DATASET_NORMALIZED,
        edges_file = NETWORK_EDGE_FILE_DATASET,
        expression_file = DATASET_EXPRESSION_PANDA_FILE,
        samples_file = DATASET_SAMPLES_PANDA_DATASET,
        immune_file = IMMUNE_INFILTRATION_FILE,
        outdegree_file = OUTDEGREES_DATASET
    output:
        myc_pd1_immune_plot = MYC_PD1_IMMUNE_PLOT_FILE,
        myc_pd1_immune_table = MYC_PD1_IMMUNE_TABLE_FILE,
        myc_total_immune_plot = MYC_TOTAL_IMMUNE_PLOT_FILE,
        myc_total_immune_table = MYC_TOTAL_IMMUNE_TABLE_FILE,
        tf_pd1_immune_heatmap = TF_PD1_IMMUNE_HEATMAP_FILE,
        tf_pd1_immune_table = TF_PD1_IMMUNE_TABLE_FILE,
        myc_expression_immune_plot = MYC_EXPRESSION_IMMUNE_PLOT_FILE,
        myc_expression_immune_table = MYC_EXPRESSION_IMMUNE_TABLE_FILE
    log:
        "logs/tf_immune_infiltration_correlations_{dataset}.log"
    message:
        "Running TF/MYC immune infiltration correlation analyses for {wildcards.dataset}"
    params:
        bin = config["bin"],
        histo_subtype = "adeno",
        treatment_type = "pd1",
        seed = 2025
    shell:
        """
        Rscript {params.bin}/tf_immune_infiltration_correlations.R \
            --clinical_file {input.clinical_file} \
            --gmt_file {input.gmt_file} \
            --network_file {input.network_file} \
            --edges_file {input.edges_file} \
            --expression_file {input.expression_file} \
            --samples_file {input.samples_file} \
            --immune_file {input.immune_file} \
            --outdegree_file {input.outdegree_file} \
            --histo_subtype {params.histo_subtype} \
            --treatment_type {params.treatment_type} \
            --seed {params.seed} \
            --myc_pd1_immune_plot {output.myc_pd1_immune_plot} \
            --myc_pd1_immune_table {output.myc_pd1_immune_table} \
            --myc_total_immune_plot {output.myc_total_immune_plot} \
            --myc_total_immune_table {output.myc_total_immune_table} \
            --tf_pd1_immune_heatmap {output.tf_pd1_immune_heatmap} \
            --tf_pd1_immune_table {output.tf_pd1_immune_table} \
            --myc_expression_immune_plot {output.myc_expression_immune_plot} \
            --myc_expression_immune_table {output.myc_expression_immune_table} \
            &> {log}
        """