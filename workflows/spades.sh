#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h || $# -gt 1 ]]; then
    echo 'Usage: bash workflows/spades.sh [sample_id]'
    echo 'Example: bash workflows/spades.sh test01'
    [[ $# -le 1 ]] && exit 0
    exit 2
fi

# 1. Select the sample and reserve it for the complete workflow.
cd "$(dirname "$0")/.."
selection=${1:-test01}
step=spades-workflow
source workflows/sample_context.sh
check_assembly_dir "$results_dir/$assembly_stage/$sample/spades"

# 2. Inspect raw reads and prepare the paired reads used for assembly.
bash workflows/assemble.sh short-qc "$selection"
if [[ "$trim_reads" == true ]]; then
    bash workflows/assemble.sh fastp "$selection"
fi

# 3. Assemble and evaluate this route.
bash scripts/assembly/spades.sh "$selection"
bash scripts/evaluation/evaluate.sh "$selection" spades
python scripts/assembly/export_genome.py "$results_dir/$assembly_stage/$sample/spades" "$results_dir/$delivery_stage"
