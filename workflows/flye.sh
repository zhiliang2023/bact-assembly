#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h || $# -gt 2 ]]; then
    echo 'Usage: bash workflows/flye.sh [sample_id] [ont|hifi]'
    echo 'Example: bash workflows/flye.sh test01'
    [[ $# -le 2 ]] && exit 0
    exit 2
fi

# 1. Select the sample and reserve it for the complete workflow.
cd "$(dirname "$0")/.."
selection=${1:-test01}
step=flye-workflow
source workflows/sample_context.sh
select_flye_library "${2:-}"
check_assembly_dir "$results_dir/$assembly_stage/$sample/$flye_result"

# 2. Inspect the selected long-read library.
if [[ "$flye_result" == flye_hifi ]]; then
    bash workflows/assemble.sh hifi-qc "$selection"
else
    bash workflows/assemble.sh long-qc "$selection"
fi

# 3. Assemble and evaluate only this library.
bash scripts/assembly/flye.sh "$selection" "${2:-}"
bash scripts/evaluation/evaluate.sh "$selection" "$flye_result"
python scripts/assembly/export_genome.py "$results_dir/$assembly_stage/$sample/$flye_result" "$results_dir/$delivery_stage"
