#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h || $# -gt 1 ]]; then
    echo 'Usage: bash workflows/unicycler.sh [sample_id]'
    echo 'Example: bash workflows/unicycler.sh test01'
    [[ $# -le 1 ]] && exit 0
    exit 2
fi

# 1. Select the sample and reserve it for the complete workflow.
cd "$(dirname "$0")/.."
selection=${1:-test01}
step=unicycler-workflow
source workflows/sample_context.sh
auto_dir="$results_dir/$assembly_stage/$sample/unicycler"
if [[ ! -f "$auto_dir/.assembly.done.json" ]]; then check_assembly_dir "$auto_dir"; fi

# 2. Inspect raw reads and prepare the paired reads used for assembly.
bash workflows/assemble.sh short-qc "$selection"
if [[ "$trim_reads" == true ]]; then
    bash workflows/assemble.sh fastp "$selection"
fi
bash workflows/assemble.sh long-qc "$selection"

# 3. Assemble and evaluate this route.
bash scripts/assembly/unicycler.sh "$selection"
bash scripts/evaluation/evaluate.sh "$selection" unicycler
python scripts/assembly/export_genome.py "$results_dir/$assembly_stage/$sample/unicycler" "$results_dir/$delivery_stage"
