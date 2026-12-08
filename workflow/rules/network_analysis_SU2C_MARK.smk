###############################################################################
# NETWORK ANALYSIS — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Basic analysis of the quantile-normalized LIONESS networks: target gene
# network extraction, in-degrees, out-degrees and a PCA of the in-degrees.
#
# Inputs (produced by rules/network_post_processing_SU2C_MARK.smk):
#   - {dataset}_merged_net_normalized.RData   (normalized merged networks)
#   - {dataset}_network_edges.txt             (PANDA network edge list)
#
# Rules:
#   - all_network_analysis_su2c_mark: target rule requesting all network
#     analysis outputs for every dataset
#   - network_analysis: computes the target gene network, degrees and PCA
#
# Outputs for each dataset:
#   - {dataset}_network_CD274.RData       (CD274 / PD-L1-specific network)
#   - {dataset}_indegrees.txt             (gene in-degrees per sample)
#   - {dataset}_outdegrees.txt            (TF out-degrees per sample)
#   - {dataset}_PCA_indegrees.pdf         (PCA of in-degrees)
#
# Script: network_analysis.R
###############################################################################

rule all_network_analysis_su2c_mark:
    """
    Target rule: requests the target network, in-degree, out-degree and PCA
    files for every dataset listed in the config.
    """
    input:
        expand(PD1_NETWORK_DATASET, dataset=DATASETS),
        expand(INDEGREES_DATASET, dataset=DATASETS),
        expand(OUTDEGREES_DATASET, dataset=DATASETS),
        expand(PCA_INDEGREES_DATASET, dataset=DATASETS)


rule network_analysis:
    """
    Basic network analysis

    Output files:
    - Target gene specific network (.RData)
    - Network indegrees (.txt)
    - Network outdegrees (.txt)
    - PCA plot of indegrees (.pdf)
    """
    input:
        network = MERGED_NETWORKS_FILE_DATASET_NORMALIZED,
        edges = NETWORK_EDGE_FILE_DATASET
    output:
        target_network = PD1_NETWORK_DATASET,
        indegrees = INDEGREES_DATASET,
        outdegrees = OUTDEGREES_DATASET,
        pca_plot = PCA_INDEGREES_DATASET
    log:
        "logs/network_analysis_{dataset}.log"
    message:
        "Performing basic network analysis on {wildcards.dataset} dataset with normalized network"
    params:
        bin = config["bin"],
        target_gene = "CD274",
        seed = 2025
    shell:
        """
        Rscript {params.bin}/network_analysis.R \
            --network_file {input.network} \
            --edges_file {input.edges} \
            --target_network {output.target_network} \
            --indegrees {output.indegrees} \
            --outdegrees {output.outdegrees} \
            --pca_plot {output.pca_plot} \
            --target_gene {params.target_gene} \
            --seed {params.seed} \
            &> {log}
        """