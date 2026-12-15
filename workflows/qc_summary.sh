#!/usr/bin/env bash
set -euo pipefail

# Summarize existing Illumina QC reports for the samples in the sample table.
if [[ $# -gt 0 ]]; then
    echo 'Usage: bash workflows/qc_summary.sh'
    echo 'Combine raw FastQC and fastp reports into results_dir/01_qc/multiqc/multiqc_report.html.'
    [[ $# -eq 1 && ( $1 == --help || $1 == -h ) ]] && exit 0
    exit 2
fi
cd "$(dirname "$0")/.."
source workflows/project_env.sh
source config/paths.sh
[[ -x "$CONDA_PREFIX/bin/multiqc" ]] || { echo 'Install MultiQC in bact-assembly (see README).' >&2; exit 1; }

# 1. Collect existing reports for registered short-read samples.
samples_tsv="$meta_dir/samples.tsv"
samples=$(awk -F '\t' 'NR > 1 && ($2 != "" || $3 != "") { print $1 }' "$samples_tsv")
reports=()
have_fastqc=false
have_fastp=false
shopt -s nullglob
while IFS= read -r sample; do
    [[ -n "$sample" ]] || continue
    [[ "$sample" =~ ^[a-zA-Z0-9_-][a-zA-Z0-9._-]*$ ]] || { echo "Invalid sample ID: $sample" >&2; exit 2; }
    short_qc_dir="$results_dir/$qc_stage/$sample/short_reads"
    raw_count=0
    for report in "$short_qc_dir"/*_fastqc.zip; do
        [[ -s "$report" ]] || continue
        reports+=("$report")
        have_fastqc=true
        raw_count=$((raw_count + 1))
    done
    if [[ $raw_count -ne 2 ]]; then
        echo "$sample: found $raw_count raw FastQC ZIPs, expected one per mate." >&2
    fi
    if [[ -s "$short_qc_dir/fastp.json" ]]; then
        reports+=("$short_qc_dir/fastp.json")
        have_fastp=true
    else
        echo "$sample: no fastp.json; cleaning results are missing from the report." >&2
    fi
done <<< "$samples"
[[ ${reports[0]+present} ]] || { echo 'No short-read QC reports found for registered samples.' >&2; exit 1; }

# 2. Include the sample directory in labels even when different samples use the same read filenames.
modules=()
if [[ "$have_fastqc" == true ]]; then modules+=(--module fastqc); fi
if [[ "$have_fastp" == true ]]; then modules+=(--module fastp); fi
multiqc "${modules[@]}" --require-logs --dirs --dirs-depth 2 \
    --cl-config 'use_filename_as_sample_name: [fastp]' \
    --outdir "$results_dir/$qc_stage/multiqc" --filename multiqc_report.html --force "${reports[@]}"
