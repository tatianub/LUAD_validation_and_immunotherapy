###############################################################################
# PRECOMPUTED SU2C-MARK FILES — DOWNLOAD FROM ZENODO
###############################################################################
# Input files that no rule in this pipeline creates. They are in ONE zip
# archive on Zenodo:
#   SU2C_MARK_data.zip
#
# Config:
#   zenodo_base_url: "https://zenodo.org/records/25008285/files"   (10.5281/zenodo.25008285)
#
# The rule downloads <zenodo_base_url>/SU2C_MARK_data.zip?download=1, unzips
# it and moves the files the current config needs to the paths the pipeline
# expects. The archive must contain these files, named exactly like this, at
# the top level or inside a folder:
#
#   always:
#     tf_prior_names_fixed.tsv                 -> {prior_dir}/
#   run_network_analysis: false
#     SU2C_MARK_indegrees.txt                  -> {results_dir}/
#     SU2C_MARK_outdegrees.txt                 -> {results_dir}/
#   run_network_post_processing: false
#     SU2C_MARK_merged_net_normalized.RData    -> {merged_networks_dir}/
#     SU2C_MARK_network_edges.txt              -> {panda_dir}/
#
# When the optional steps are on, their rules create these files instead, so
# the downloaded files can never clash with the output of the real rules.
#
# The rule only runs for files that are missing: files already in place are
# kept.
###############################################################################

import sys

ZENODO_BASE_URL = config.get("zenodo_base_url", "")
ZENODO_SU2C_MARK_ZIP = "SU2C_MARK_data.zip"

ZENODO_SU2C_MARK_FILES = [MOTIF_PRIOR_FILE]
if not RUN_NETWORK_ANALYSIS:
    ZENODO_SU2C_MARK_FILES += expand(
        [INDEGREES_DATASET, OUTDEGREES_DATASET],
        dataset=DATASETS
    )
if not RUN_NETWORK_POST_PROCESSING:
    ZENODO_SU2C_MARK_FILES += expand(
        [MERGED_NETWORKS_FILE_DATASET_NORMALIZED, NETWORK_EDGE_FILE_DATASET],
        dataset=DATASETS
    )

if ZENODO_BASE_URL:

    rule download_precomputed_su2c_mark:
        """
        Download SU2C_MARK_data.zip from Zenodo and extract the files the
        current config needs (one job for the whole archive).
        """
        output:
            ZENODO_SU2C_MARK_FILES
        log:
            "logs/download_precomputed_su2c_mark.log"
        message:
            "Downloading precomputed SU2C-MARK files (SU2C_MARK_data.zip) from Zenodo"
        params:
            url = f"{ZENODO_BASE_URL}/{ZENODO_SU2C_MARK_ZIP}?download=1",
            tmpdir = DATA_DIR
        shell:
            """
            (
                set -e
                mkdir -p {params.tmpdir:q}
                tmp=$(mktemp -d {params.tmpdir:q}/.su2c_mark_zip.XXXXXX)
                trap 'rm -rf "$tmp"' EXIT

                curl -fLSs --retry 3 --connect-timeout 30 {params.url:q} \
                    -o "$tmp/SU2C_MARK_data.zip"
                test -s "$tmp/SU2C_MARK_data.zip"

                for f in {output:q}; do
                    name=$(basename "$f")
                    if ! unzip -qj -o "$tmp/SU2C_MARK_data.zip" "*$name" \
                            -x '__MACOSX/*' -d "$tmp/files" \
                        || ! test -s "$tmp/files/$name"; then
                        echo "ERROR: $name not found in the zip archive" >&2
                        exit 1
                    fi
                done

                for f in {output:q}; do
                    mkdir -p "$(dirname "$f")"
                    mv "$tmp/files/$(basename "$f")" "$f"
                done
            ) > {log:q} 2>&1
            """

else:
    print(
        "NOTE: 'zenodo_base_url' is not set. Place these files yourself, or "
        "set zenodo_base_url in the config:\n  "
        + "\n  ".join(ZENODO_SU2C_MARK_FILES),
        file=sys.stderr
    )
