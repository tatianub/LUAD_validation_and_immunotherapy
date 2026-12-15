###############################################################################
# DATA DOWNLOAD — SU2C-MARK IMMUNOTHERAPY COHORT
###############################################################################
#
# This file contains rules for downloading expression, immune infiltration
# and supplementary clinical data for the SU2C-MARK immunotherapy cohort.
#
# DATA SOURCES
#
# 1. SU2C-MARK expression and immune infiltration data
#    Source:   Zenodo
#    URL:      https://zenodo.org/records/7625517
#    Archive:  Source Data.zip
#    Files:    SU2C-MARK_Harmonized_rnaseqc_tpm_v1.gct
#              SU2C-MARK_Harmonized_Curated_Sets_SF_v1.txt
#
# 2. SU2C-MARK supplementary clinical and genomic data
#    Source:   Nature Genetics supplementary material
#    DOI:      https://doi.org/10.1038/s41588-023-01355-5
#    File:     41588_2023_1355_MOESM3_ESM.xlsx
#
# 3. MSigDB C2 Reactome gene sets (v7.1)
#    Source:   MSigDB release folder (not redistributed on Zenodo)
#    File:     c2.cp.reactome.v7.1.symbols.gmt
#
# OTHER INPUTS
#    - clinical_filtered.txt     created by prepare_SU2C_MARK_clinical
#    - tf_prior_names_fixed.tsv  and the precomputed network files: Zenodo,
#                                SU2C_MARK_data.zip (download_precomputed_SU2C_MARK.smk)
#
###############################################################################

###############################################################################
# RULE ALL
###############################################################################

rule all_download_su2c_mark:
    input:
        IMMUNE_COHORT_TPM_FILE,
        IMMUNE_INFILTRATION_FILE,
        CLINICAL_FILE_EXTENDED_IMMUNO,
        PATHWAY_GMT_FILE


###############################################################################
# 1. SU2C-MARK — ZENODO EXPRESSION AND IMMUNE INFILTRATION DATA
###############################################################################

rule download_SU2C_MARK_data:
    output:
        expression_file = IMMUNE_COHORT_TPM_FILE,
        immune_file = IMMUNE_INFILTRATION_FILE
    log:
        "logs/download_SU2C_MARK_data.log"
    params:
        url = "https://zenodo.org/records/7625517/files/Source%20Data.zip?download=1",
        outdir = os.path.join(DATA_DIR, "immune_cohort")
    shell:
        """
        (
            set -e

            mkdir -p {params.outdir:q}

            archive={params.outdir:q}/Source_Data.zip

            echo "Start: $(date)"
            echo "Downloading SU2C-MARK expression and immune infiltration data"
            echo "Source: {params.url}"

            curl -fLSs --retry 3 --connect-timeout 30 \
                '{params.url}' \
                -o "$archive.part"

            echo "Checking downloaded archive"
            unzip -tq "$archive.part"

            mv "$archive.part" "$archive"

            echo "Locating expression matrix"

            expression_member=$(
                unzip -Z1 "$archive" |
                grep -E '(^|/)SU2C-MARK_Harmonized_rnaseqc_tpm_v1[.]gct$' ||
                true
            )

            echo "Locating immune infiltration data"

            immune_member=$(
                unzip -Z1 "$archive" |
                grep -E '(^|/)SU2C-MARK_Harmonized_Curated_Sets_SF_v1[.]txt$' ||
                true
            )

            if [ -z "$expression_member" ] || [ "$(printf '%s\\n' "$expression_member" | wc -l)" -ne 1 ]; then
                echo "ERROR: Expected exactly one matching expression file"
                exit 1
            fi

            if [ -z "$immune_member" ] || [ "$(printf '%s\\n' "$immune_member" | wc -l)" -ne 1 ]; then
                echo "ERROR: Expected exactly one matching immune infiltration file"
                exit 1
            fi

            echo "Found expression file: $expression_member"
            echo "Found immune infiltration file: $immune_member"

            echo "Extracting expression matrix"

            unzip -p "$archive" "$expression_member" \
                > {output.expression_file:q}.part

            echo "Extracting immune infiltration data"

            unzip -p "$archive" "$immune_member" \
                > {output.immune_file:q}.part

            echo "Validating extracted files"

            test -s {output.expression_file:q}.part
            test -s {output.immune_file:q}.part

            mv {output.expression_file:q}.part \
                {output.expression_file:q}

            mv {output.immune_file:q}.part \
                {output.immune_file:q}

            echo "Removing downloaded archive"
            rm "$archive"

            echo "Output files:"
            ls -lh \
                {output.expression_file:q} \
                {output.immune_file:q}

            echo "Completed: $(date)"

        ) > {log:q} 2>&1
        """

###############################################################################
# 2. SU2C-MARK — PUBLICATION SUPPLEMENTARY CLINICAL DATA
###############################################################################

rule download_SU2C_MARK_supplementary_clinical:
    output:
        clinical_file = CLINICAL_FILE_EXTENDED_IMMUNO
    log:
        "logs/download_SU2C_MARK_supplementary_clinical.log"
    params:
        url = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-023-01355-5/MediaObjects/41588_2023_1355_MOESM3_ESM.xlsx"
    shell:
        """
        (
            set -e

            mkdir -p $(dirname {output.clinical_file:q})

            echo "Start: $(date)"
            echo "Downloading SU2C-MARK supplementary clinical data"
            echo "Source: {params.url}"

            curl -fLSs --retry 3 --connect-timeout 30 \
                '{params.url}' \
                -o {output.clinical_file:q}.part

            echo "Validating downloaded file"

            test -s {output.clinical_file:q}.part
            unzip -tq {output.clinical_file:q}.part

            mv {output.clinical_file:q}.part \
                {output.clinical_file:q}

            echo "Output file:"
            ls -lh {output.clinical_file:q}

            echo "Completed: $(date)"

        ) > {log:q} 2>&1
        """

###############################################################################
# SU2C-MARK — PREPARE CLINICAL DATA
###############################################################################

rule prepare_SU2C_MARK_clinical:
    input:
        clinical_file = CLINICAL_FILE_EXTENDED_IMMUNO
    output:
        clinical_file = CLINICAL_FILE_IMMUNO
    params:
        bin = config["bin"]
    log:
        "logs/prepare_SU2C_MARK_clinical.log"
    shell:
        """
        Rscript {params.bin:q}/prepare_SU2C_MARK_clinical.R \
            --clinical_file {input.clinical_file:q} \
            --output_file {output.clinical_file:q} \
            > {log:q} 2>&1
        """


###############################################################################
# 3. MSigDB C2 REACTOME GENE SETS (v7.1)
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
