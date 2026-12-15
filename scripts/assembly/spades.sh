#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h || $# -gt 1 ]]; then
    echo 'Usage: bash scripts/assembly/spades.sh [sample_id]'
    echo 'Example: bash scripts/assembly/spades.sh test01'
    [[ $# -le 1 ]] && exit 0
    exit 2
fi

# 1. Load inputs and check the native output directory.
cd "$(dirname "$0")/../.."
selection=${1:-test01}
step=spades
source workflows/sample_context.sh
start_step_log
output_dir="$results_dir/$assembly_stage/$sample/spades"
check_assembly_dir "$output_dir" || preflight_error "Cannot reuse $output_dir"
mkdir -p "$(dirname "$output_dir")"
select_short_reads
require_tools spades.py
require_inputs "$short1" "$short2"
spades.py --version

# 2. Assemble the sample and check the final FASTA.
spades.py -1 "$short1" -2 "$short2" -t "$threads" -m "$spades_memory_gb" \
    ${spades_options[@]+"${spades_options[@]}"} -o "$output_dir"
require_inputs "$output_dir/contigs.fasta"
echo "Completed $sample $step"
