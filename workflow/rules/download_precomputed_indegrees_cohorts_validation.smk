###############################################################################
# PRECOMPUTED IN-DEGREES — DOWNLOAD FROM ZENODO
###############################################################################
# Network reconstruction is done outside of this pipeline. The in-degrees are
# the only network output used downstream (univariate Cox regression + pathway
# GSEA), so they are downloaded instead of computed.
#
# All in-degree files are in ONE zip archive on Zenodo:
#   validation_indegrees.zip   (Zenodo record 10.5281/zenodo.25008285)
#
# Config:
#   zenodo_base_url: "https://zenodo.org/records/25008285/files"
#
# The rule downloads <zenodo_base_url>/validation_indegrees.zip?download=1,
# unzips it and moves the in-degree files to the results directory. The
# archive must contain these files, named exactly like the pipeline files, at
# the top level or inside a folder:
#   GSE13213_indegrees_norm.txt     GSE41271_indegrees_norm.txt
#   GSE42127_indegrees_norm.txt     GSE50081_indegrees_norm.txt
#   GSE37745_indegrees_norm.txt     GSE30219_indegrees_norm.txt
#   GSE81089_indegrees_norm.txt     LUAD_Okayama_indegrees_norm.txt
#   LUAD_Chen_indegrees_norm.txt    LUAD_Dolgalev_indegrees_norm.txt
#   TCGA_LUAD_indegrees_norm.txt
#
# What is extracted (when zenodo_base_url is set):
#   - run_network_post_processing false: the ten cohorts and TCGA_LUAD
#   - run_network_post_processing true : TCGA_LUAD only (the pipeline computes the
#     other in-degrees; TCGA_LUAD is never computed by the pipeline)
#
# Outputs:
#   - {dataset}_indegrees_norm.txt
###############################################################################

import sys

ZENODO_INDEGREES_ZIP = "validation_indegrees.zip"

DOWNLOAD_INDEGREE_DATASETS = []
if ZENODO_BASE_URL:
    DOWNLOAD_INDEGREE_DATASETS = ["TCGA_LUAD"]
    if not RUN_NETWORK_ANALYSIS:
        DOWNLOAD_INDEGREE_DATASETS += list(NETWORK_POSTPROCESSING_DATASETS)
else:
    print(
        "NOTE: 'zenodo_base_url' is not set. Provide "
        "{results_dir}/{dataset}_indegrees_norm.txt yourself for TCGA_LUAD"
        + ("" if RUN_NETWORK_ANALYSIS else " and the validation cohorts")
        + ", or set zenodo_base_url in the config.",
        file=sys.stderr
    )

if DOWNLOAD_INDEGREE_DATASETS:

    rule download_precomputed_indegrees:
        """
        Download validation_indegrees.zip from Zenodo and extract the in-degree
        files of all datasets (one job for the whole archive).
        """
        output:
            indegrees = expand(
                INDEGREES_DATASET,
                dataset=DOWNLOAD_INDEGREE_DATASETS,
                norm="norm"
            )
        log:
            "logs/download_precomputed_indegrees.log"
        message:
            "Downloading precomputed in-degrees (validation_indegrees.zip) from Zenodo"
        params:
            url = f"{ZENODO_BASE_URL}/{ZENODO_INDEGREES_ZIP}?download=1",
            outdir = RESULTS_DIR
        shell:
            """
            (
                set -e
                mkdir -p {params.outdir:q}
                tmp=$(mktemp -d {params.outdir:q}/.indegrees_zip.XXXXXX)
                trap 'rm -rf "$tmp"' EXIT

                curl -fLSs --retry 3 --connect-timeout 30 {params.url:q} \
                    -o "$tmp/indegrees.zip"
                test -s "$tmp/indegrees.zip"

                unzip -qj -o "$tmp/indegrees.zip" -x '__MACOSX/*' -d "$tmp/files"

                for f in {output.indegrees:q}; do
                    name=$(basename "$f")
                    if ! test -s "$tmp/files/$name"; then
                        echo "ERROR: $name not found in the zip archive" >&2
                        exit 1
                    fi
                done

                for f in {output.indegrees:q}; do
                    mv "$tmp/files/$(basename "$f")" "$f"
                done
            ) > {log:q} 2>&1
            """
