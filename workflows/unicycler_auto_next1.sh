#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h || $# -gt 1 ]]; then
    echo 'Usage: bash workflows/unicycler_auto_next1.sh [sample_id]'
    echo 'Example: bash workflows/unicycler_auto_next1.sh test01'
    [[ $# -le 1 ]] && exit 0
    exit 2
fi

# 1. Validate or complete the standard workflow under the same sample lock.
cd "$(dirname "$0")/.."
selection=${1:-test01}
step=unicycler-auto-next1
source workflows/sample_context.sh
bash workflows/unicycler.sh "$selection"
auto_dir="$results_dir/$assembly_stage/$sample/unicycler"
k=$(python scripts/assembly/unicycler_k.py next "$auto_dir")
if [[ "$k" == none ]]; then
    echo "Automatic k is the largest candidate for $sample. See $auto_dir/k_selection.json"
    exit 0
fi

# 2. Assemble the adjacent candidate and compare the two results.
bash scripts/assembly/unicycler.sh "$selection" next1
bash scripts/evaluation/evaluate.sh "$selection" "unicycler_k$k"
start_step_log
select_short_reads
comparison="$results_dir/$evaluation_stage/$sample/unicycler_auto_next1"
mkdir -p "$comparison"
python scripts/evaluation/compare_unicycler.py "$auto_dir/assembly.fasta" "${auto_dir}_k$k/assembly.fasta" \
    "$short1" "$short2" "$ont" "$comparison" --threads "$threads" \
    --min-mapq "$junction_min_mapq" --flank "$junction_flank_bp"
echo "Comparison: $comparison/contigs.tsv and $comparison/differences.tsv" >&3
python scripts/assembly/export_genome.py "$results_dir/$assembly_stage/$sample/unicycler_k$k" "$results_dir/$delivery_stage"
