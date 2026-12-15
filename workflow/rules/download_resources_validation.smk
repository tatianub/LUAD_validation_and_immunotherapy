###############################################################################
# RESOURCE FILES — DOWNLOAD FROM ZENODO
###############################################################################
# Input files that no rule creates and that cannot be downloaded from a public
# source by the pipeline. They are in ONE zip archive on Zenodo:
#   resources_validation.zip   (same record as validation_indegrees.zip)
#
# Config:
#   zenodo_base_url: "https://zenodo.org/records/25008285/files"   (10.5281/zenodo.25008285)
#
# The rule downloads <zenodo_base_url>/resources_validation.zip?download=1,
# unzips it and moves the files to resources/. The archive must contain these
# files, named exactly like this, at the top level or inside a folder:
#   clinical_TCGA_LUAD.txt            curated TCGA_LUAD clinical data
#   GSE30129_clinical_data_pdf.txt    GSE30219 clinical data from the publication
#
# The MSigDB C2 Reactome gene sets (v7.1) are NOT in the zip: they are
# downloaded directly from MSigDB (rule download_reactome_gmt), so the file is
# not redistributed. This rule does not depend on zenodo_base_url.
#
# The rule only runs for files that are missing: files already in resources/
# are kept.
#
# Outputs:
#   - resources/clinical_TCGA_LUAD.txt
#   - resources/GSE30129_clinical_data_pdf.txt
#   - resources/c2.cp.reactome.v7.1.symbols.gmt   (from MSigDB)
###############################################################################

ZENODO_RESOURCES_ZIP = "resources_validation.zip"

if ZENODO_BASE_URL:

    rule download_resources_validation:
        """
        Download resources_validation.zip from Zenodo and extract the resource
        files into resources/ (one job for the whole archive).
        """
        output:
            tcga_luad_clinical = TCGA_LUAD_CLINICAL_RESOURCE,
            gse30219_clinical = GSE30219_PUBLICATION_CLINICAL_RESOURCE
        log:
            "logs/download_resources_validation.log"
        message:
            "Downloading resource files (resources_validation.zip) from Zenodo"
        params:
            url = f"{ZENODO_BASE_URL}/{ZENODO_RESOURCES_ZIP}?download=1",
            outdir = "resources"
        shell:
            """
            (
                set -e
                mkdir -p {params.outdir:q}
                tmp=$(mktemp -d {params.outdir:q}/.resources_zip.XXXXXX)
                trap 'rm -rf "$tmp"' EXIT

                curl -fLSs --retry 3 --connect-timeout 30 {params.url:q} \
                    -o "$tmp/resources.zip"
                test -s "$tmp/resources.zip"

                unzip -qj -o "$tmp/resources.zip" -x '__MACOSX/*' -d "$tmp/files"

                for f in {output:q}; do
                    name=$(basename "$f")
                    if ! test -s "$tmp/files/$name"; then
                        echo "ERROR: $name not found in the zip archive" >&2
                        exit 1
                    fi
                done

                for f in {output:q}; do
                    mv "$tmp/files/$(basename "$f")" "$f"
                done
            ) > {log:q} 2>&1
            """


###############################################################################
# MSigDB C2 REACTOME GENE SETS (v7.1) — DOWNLOAD FROM MSigDB
###############################################################################
# Downloaded from the MSigDB release folder instead of Zenodo, so the file is
# not redistributed. md5 of the release file: 72d5e219bcade110fd6a0650f18a1093

rule download_reactome_gmt:
    output:
        pathway_gmt_file = PATHWAY_GMT_FILE
    log:
        "logs/download_reactome_gmt.log"
    message:
        "Downloading MSigDB C2 Reactome gene sets (v7.1)"
    params:
        url = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/7.1/c2.cp.reactome.v7.1.symbols.gmt",
        md5 = "72d5e219bcade110fd6a0650f18a1093"
    shell:
        """
        (
            set -e
            mkdir -p $(dirname {output.pathway_gmt_file:q})

            curl -fLSs --retry 3 --connect-timeout 30 {params.url:q} \
                -o {output.pathway_gmt_file:q}.part

            echo "{params.md5}  {output.pathway_gmt_file}.part" | md5sum -c -

            mv {output.pathway_gmt_file:q}.part {output.pathway_gmt_file:q}
        ) > {log:q} 2>&1
        """
