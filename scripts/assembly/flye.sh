#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h || $# -gt 2 ]]; then
    echo 'Usage: bash scripts/assembly/flye.sh [sample_id] [ont|hifi]'
    echo 'Example: bash scripts/assembly/flye.sh test01'
    [[ $# -le 2 ]] && exit 0
    exit 2
fi

# 1. Load inputs and check the native output directory.
cd "$(dirname "$0")/../.."
selection=${1:-test01}
step=flye
source workflows/sample_context.sh
select_flye_library "${2:-}"
start_step_log
output_dir="$results_dir/$assembly_stage/$sample/$flye_result"
check_assembly_dir "$output_dir" || preflight_error "Cannot reuse $output_dir"
mkdir -p "$(dirname "$output_dir")"
require_tools flye
require_inputs "$flye_reads"
[[ -n "$flye_mode" && -n "$genome_size" ]] || preflight_error "Flye requires flye_read_type and genome_size_bp for $sample"
flye --version

# 2. Assemble the sample and check the final FASTA.
flye "$flye_mode" "$flye_reads" --genome-size "$genome_size" --threads "$threads" \
    ${flye_options[@]+"${flye_options[@]}"} --out-dir "$output_dir"
require_inputs "$output_dir/assembly.fasta"
echo "Completed $sample $step"
