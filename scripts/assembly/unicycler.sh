#!/usr/bin/env bash
set -euo pipefail
if [[ ${1:-} == --help || ${1:-} == -h || $# -gt 2 ]]; then
    echo 'Usage: bash scripts/assembly/unicycler.sh [sample_id] [next1]'
    echo 'Example: bash scripts/assembly/unicycler.sh test01'
    [[ $# -le 2 ]] && exit 0
    exit 2
fi

# 1. Select the input libraries and the native output directory.
cd "$(dirname "$0")/../.."
selection=${1:-test01}
step=unicycler
route=${2:-auto}
case "$route" in auto|next1) ;; *) echo 'Expected auto or next1' >&2; exit 2 ;; esac
source workflows/sample_context.sh
start_step_log
auto_dir="$results_dir/$assembly_stage/$sample/unicycler"
output_dir=$auto_dir
select_short_reads
require_tools unicycler spades.py racon makeblastdb tblastn python
require_inputs "$short1" "$short2" "$ont"
inputs=("$short1" "$short2" "$ont")
options=(--mode "$hybrid_mode" --keep "$unicycler_keep" "--spades_options=-m $spades_memory_gb" -t "$threads"
         ${unicycler_options[@]+"${unicycler_options[@]}"})
# Include file-backed overrides in the identity of the assembly.
previous=
for option in "${options[@]}"; do
    case "$previous" in
        --start_genes|--existing_long_read_assembly|--spades_path|--racon_path|--makeblastdb_path|--tblastn_path)
            inputs+=("$(command -v "$option" || echo "$option")") ;;
    esac
    case "$option" in
        --start_genes=*|--existing_long_read_assembly=*|--spades_path=*|--racon_path=*|--makeblastdb_path=*|--tblastn_path=*)
            value=${option#*=}
            inputs+=("$(command -v "$value" || echo "$value")") ;;
    esac
    previous=$option
done
versions=("$(unicycler --version)" "$(spades.py --version)" "$(racon --version)"
          "$(makeblastdb -version)" "$(tblastn -version)")
auto_signature=$(python scripts/qc/cache.py signature --input "${inputs[@]}" -- "${versions[@]}" "${options[@]}")
auto_outputs=("$auto_dir/assembly.fasta" "$auto_dir/assembly.gfa" "$auto_dir/unicycler.log" "$auto_dir/k_selection.json")
signature=$auto_signature
if [[ "$route" == next1 ]]; then
    python scripts/qc/cache.py check "$auto_dir/.assembly.done.json" "$auto_signature" "${auto_outputs[@]}" ||
        preflight_error "Missing or incompatible automatic assembly: $auto_dir"
    k=$(python scripts/assembly/unicycler_k.py next "$auto_dir")
    [[ "$k" != none ]] || { echo "Automatic k is the maximum for $sample" >&3; exit 0; }
    output_dir="${auto_dir}_k$k"
    signature=$(python scripts/qc/cache.py signature --input "$auto_dir/k_selection.json" scripts/assembly/unicycler_k.py -- "$auto_signature" "$k")
fi
outputs=("$output_dir/assembly.fasta" "$output_dir/assembly.gfa" "$output_dir/unicycler.log")
if [[ "$route" == auto ]]; then outputs+=("$output_dir/k_selection.json"); fi
marker="$output_dir/.assembly.done.json"
if python scripts/qc/cache.py check "$marker" "$signature" "${outputs[@]}"; then
    echo "Reused $output_dir" >&3
    exit 0
fi
check_assembly_dir "$output_dir" || preflight_error "Unverified or incompatible assembly: $output_dir"

# 2. Start a clean auto run or resume the native checkpoint of the next candidate.
mkdir -p "$output_dir"
if [[ "$route" == next1 ]]; then
    python scripts/assembly/unicycler_k.py checkpoint "$auto_dir" --output "$output_dir/002_depth_filter.gfa" \
        ${unicycler_options[@]+"${unicycler_options[@]}"}
fi
unicycler -1 "$short1" -2 "$short2" -l "$ont" "${options[@]}" -o "$output_dir"
if [[ "$route" == auto ]]; then
    python scripts/assembly/unicycler_k.py record "$auto_dir"
else
    grep -Fq 'SPAdes graph already exists' "$output_dir/unicycler.log" ||
        preflight_error "Unicycler did not resume the requested k=$k checkpoint"
fi
require_inputs "${outputs[@]}"
python scripts/qc/cache.py record "$marker" "$signature" "${outputs[@]}"
echo "Completed $sample $route: $output_dir"
