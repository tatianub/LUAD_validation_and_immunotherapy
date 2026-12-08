###############################################################################
# PRECOMPUTED NETWORK FILES — DOWNLOAD FROM ZENODO
###############################################################################
# Used when the optional steps are switched off. The files those steps would
# create are downloaded from Zenodo to the paths the downstream rules expect.
#
# Config:
#   zenodo_base_url: "https://zenodo.org/records/<RECORD_ID>/files"
#
# The Zenodo files must be named exactly like the pipeline files, e.g.
# SU2C_MARK_indegrees.txt (the rules fetch <base_url>/<file name>?download=1).
#
# run_network_analysis: false         ->  download_precomputed_degrees
#   - {dataset}_indegrees.txt
#   - {dataset}_outdegrees.txt
#
# run_network_post_processing: false  ->  download_precomputed_networks
#   - {dataset}_merged_net_normalized.RData
#   - {dataset}_network_edges.txt
#
# Each rule exists only while its step is off, so the downloaded files can
# never clash with the output of the real rules.
###############################################################################

ZENODO_BASE_URL = config.get("zenodo_base_url", "")

if not RUN_NETWORK_ANALYSIS:

    if not ZENODO_BASE_URL:
        raise ValueError(
            "run_network_analysis is false: set 'zenodo_base_url' in the config "
            "or place the in-/out-degree files in results_dir yourself and "
            "remove this include."
        )

    rule download_precomputed_degrees:
        """
        Download precomputed in-degree and out-degree files from Zenodo.
        """
        output:
            indegrees = INDEGREES_DATASET,
            outdegrees = OUTDEGREES_DATASET
        log:
            "logs/download_precomputed_degrees_{dataset}.log"
        message:
            "Downloading precomputed in-/out-degrees for {wildcards.dataset}"
        params:
            base_url = ZENODO_BASE_URL
        shell:
            """
            (
                set -e
                for f in {output.indegrees:q} {output.outdegrees:q}; do
                    mkdir -p "$(dirname "$f")"
                    curl -fLSs --retry 3 --connect-timeout 30 \
                        "{params.base_url}/$(basename "$f")?download=1" \
                        -o "$f.part"
                    test -s "$f.part"
                    mv "$f.part" "$f"
                done
            ) > {log:q} 2>&1
            """


if not RUN_NETWORK_POST_PROCESSING:

    if not ZENODO_BASE_URL:
        raise ValueError(
            "run_network_post_processing is false: set 'zenodo_base_url' in the "
            "config or place the normalized network and edge file in "
            "merged_networks_dir / panda_dir yourself and remove this include."
        )

    rule download_precomputed_networks:
        """
        Download the precomputed normalized network and edge file from Zenodo.
        """
        output:
            network = MERGED_NETWORKS_FILE_DATASET_NORMALIZED,
            edges = NETWORK_EDGE_FILE_DATASET
        log:
            "logs/download_precomputed_networks_{dataset}.log"
        message:
            "Downloading precomputed normalized network and edge file for {wildcards.dataset}"
        params:
            base_url = ZENODO_BASE_URL
        shell:
            """
            (
                set -e
                for f in {output.network:q} {output.edges:q}; do
                    mkdir -p "$(dirname "$f")"
                    curl -fLSs --retry 3 --connect-timeout 30 \
                        "{params.base_url}/$(basename "$f")?download=1" \
                        -o "$f.part"
                    test -s "$f.part"
                    mv "$f.part" "$f"
                done
            ) > {log:q} 2>&1
            """
