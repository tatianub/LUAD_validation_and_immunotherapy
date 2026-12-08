###############################################################################
# NETWORK POST-PROCESSING — IMMUNE COHORT (SU2C-MARK)
###############################################################################
# Post-process PANDA/LIONESS networks for the SU2C-MARK cohort.
#
# Inputs (not produced by rules in this file):
#   - {dataset}_samples_for_PANDA.tsv     (from expression preprocessing)
#   - {networks_dir}/{dataset}/           (sample-specific LIONESS networks)
#   - {networks_dir}/{dataset}/panda_net.txt  (PANDA network)
#   The network files come from the external PANDA/LIONESS run.
#
# Rules:
#   - all_network_post_processing_su2c_mark: target rule requesting all
#     post-processing outputs for every dataset
#   - create_lioness_mapping: maps LIONESS network files to samples
#   - combine_lioness_networks: merges sample-specific networks into one RData
#   - normalize_networks: quantile-normalizes the merged networks
#   - create_network_edge_file: creates the PANDA network edge file
#
# Outputs for each dataset:
#   - {dataset}_lioness_sample_mapping.txt      (sample-to-network mapping)
#   - {dataset}_merged_net_raw.RData            (merged raw networks)
#   - {dataset}_merged_net_normalized.RData     (quantile-normalized networks)
#   - {dataset}_network_edges.txt               (edge list)
#
# Scripts: create_lioness_sample_mapping_file.R, combine_networks.R,
#          quantile_normalize_networks.R, create_edge_file.R
###############################################################################

rule all_network_post_processing_su2c_mark:
    """
    Target rule: requests the mapping, merged, normalized and edge files
    for every dataset listed in the config.
    """
    input:
        expand(LIONESS_SAMPLE_MAPPING_DATASET, dataset=DATASETS),
        expand(MERGED_NETWORKS_FILE_DATASET, dataset=DATASETS),
        expand(MERGED_NETWORKS_FILE_DATASET_NORMALIZED, dataset=DATASETS),
        expand(NETWORK_EDGE_FILE_DATASET, dataset=DATASETS)


rule create_lioness_mapping:
    input:
        samples_file = DATASET_SAMPLES_PANDA_DATASET,
        networks_dir = NETWORK_DIR_DATASET
    output:
        mapping = LIONESS_SAMPLE_MAPPING_DATASET
    log:
        "logs/create_lioness_sample_mapping_{dataset}.log"
    message:
        "Creating LIONESS sample mapping file for {wildcards.dataset}"
    params:
        bin = config["bin"]
    shell:
        """
        Rscript {params.bin}/create_lioness_sample_mapping_file.R \
            --network_dir {input.networks_dir} \
            --samples_panda_file {input.samples_file} \
            --output_file {output.mapping} \
            > {log} 2>&1
        """


rule combine_lioness_networks:
    """
    Save LIONESS sample-specific networks to cohort-specific RData files.
    """
    input:
        network_dir = NETWORK_DIR_DATASET,
        lioness_sample_mapping = LIONESS_SAMPLE_MAPPING_DATASET
    output:
        output_file = MERGED_NETWORKS_FILE_DATASET
    log:
        "logs/save_cancer_specific_lioness_networks_{dataset}.log"
    message:
        "Saving LIONESS networks to RData file for {wildcards.dataset}"
    params:
        bin = config["bin"]
    shell:
        """
        Rscript {params.bin}/combine_networks.R \
            --network_dir {input.network_dir} \
            --lioness_sample_mapping {input.lioness_sample_mapping} \
            --output_file {output.output_file} \
            > {log} 2>&1
        """


rule normalize_networks:
    """
    Apply quantile normalization to LIONESS networks.
    """
    input:
        network_file = MERGED_NETWORKS_FILE_DATASET
    output:
        output_file = MERGED_NETWORKS_FILE_DATASET_NORMALIZED
    log:
        "logs/quantile_normalize_network_{dataset}.log"
    message:
        "Applying quantile normalization to network for {wildcards.dataset}"
    params:
        bin = config["bin"]
    shell:
        """
        Rscript {params.bin}/quantile_normalize_networks.R \
            --network_file "{input.network_file}" \
            --output_file {output.output_file} \
            > {log} 2>&1
        """


rule create_network_edge_file:
    """
    Create a network edge file from the PANDA network file.
    """
    input:
        panda_input = PANDA_NETWORK_FILE_DATASET
    output:
        edge_file = NETWORK_EDGE_FILE_DATASET
    log:
        "logs/create_network_edge_file_{dataset}.log"
    message:
        "Creating network edge file for {wildcards.dataset}"
    params:
        bin = config["bin"]
    shell:
        """
        Rscript {params.bin}/create_edge_file.R \
            --panda_network_file {input.panda_input} \
            --output_edge_file {output.edge_file} \
            > {log} 2>&1
        """