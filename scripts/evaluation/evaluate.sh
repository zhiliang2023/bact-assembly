#!/usr/bin/env bash
set -euo pipefail
usage() {
    echo 'Usage: bash scripts/evaluation/evaluate.sh SAMPLE {spades|flye|flye_hifi|unicycler|unicycler_kN} [...]'
    echo 'Example: bash scripts/evaluation/evaluate.sh test01 unicycler'
}
case "${1:-}" in -h|--help) usage; exit 0 ;; esac
[[ $# -ge 2 ]] || { usage >&2; exit 2; }
selection=$1
shift
use_spades=false
use_flye=false
use_unicycler=false
flye_result=flye
hybrid_result=unicycler
for method in "$@"; do
    case "$method" in
        spades) use_spades=true ;;
        flye|flye_hifi)
            [[ "$use_flye" == false ]] || { usage >&2; exit 2; }
            use_flye=true
            flye_result=$method
            ;;
        unicycler|unicycler_k*)
            [[ "$method" =~ ^unicycler(_k[1-9][0-9]*)?$ && "$use_unicycler" == false ]] || { usage >&2; exit 2; }
            use_unicycler=true
            hybrid_result=$method
            ;;
        *) usage >&2; exit 2 ;;
    esac
done

# 1. Collect the native outputs and requirements for the requested methods.
cd "$(dirname "$0")/../.."
step=evaluate
source workflows/sample_context.sh
start_step_log
assembly_dir="$results_dir/$assembly_stage/$sample"
evaluation_dir="$results_dir/$evaluation_stage/$sample"
methods=()
labels=()
assemblies=()
summary_options=()
require_tools quast.py python
[[ "$min_contig_bp" =~ ^[0-9]+$ ]] || preflight_error "Expected nonnegative min_contig_bp"
if [[ "$use_spades" == true ]]; then
    methods+=(spades)
    labels+=(illumina)
    assemblies+=("$assembly_dir/spades/contigs.fasta")
fi
if [[ "$use_flye" == true ]]; then
    methods+=("$flye_result")
    if [[ "$flye_result" == flye_hifi ]]; then labels+=(hifi); else labels+=(nanopore); fi
    assemblies+=("$assembly_dir/$flye_result/assembly.fasta")
    require_inputs "$assembly_dir/$flye_result/assembly_info.txt"
    summary_options+=(--flye-info "$assembly_dir/$flye_result/assembly_info.txt")
fi
if [[ "$use_unicycler" == true ]]; then
    methods+=("$hybrid_result")
    labels+=(hybrid)
    hybrid_fasta="$assembly_dir/$hybrid_result/assembly.fasta"
    assemblies+=("$hybrid_fasta")
    require_inputs "$assembly_dir/$hybrid_result/assembly.gfa" "$ont"
    summary_options+=(--hybrid-graph "$assembly_dir/$hybrid_result/assembly.gfa")
    require_tools minimap2
    python -c 'from Bio import SeqIO' || preflight_error "Cannot import Bio.SeqIO"
    [[ "$junction_flank_bp" =~ ^[1-9][0-9]*$ && "$junction_min_mapq" =~ ^[0-9]+$ ]] ||
        preflight_error "Expected positive junction_flank_bp and nonnegative junction_min_mapq"
fi
require_inputs "${assemblies[@]}"
if [[ -n "${control_ref:-}" ]]; then
    require_tools blastn
    require_inputs "$control_ref"
fi

# 2. Keep the historical three-way comparison and each subset in separate directories.
if [[ ${#methods[@]} -lt 3 || "$flye_result" != flye || "$hybrid_result" != unicycler ]]; then
    subset=$(IFS=+; echo "${methods[*]}")
    evaluation_dir="$evaluation_dir/$subset"
fi
mkdir -p "$evaluation_dir"
# Reuse complete single-hybrid evaluations when assemblies, reads and settings match.
cache_evaluation=false
if [[ "${#methods[@]}" -eq 1 && "$use_unicycler" == true ]]; then
    cache_evaluation=true
    marker="$evaluation_dir/.evaluate.done.json"
    eval_inputs=("$hybrid_fasta" "$assembly_dir/$hybrid_result/assembly.gfa" "$ont"
                 scripts/evaluation/check_junctions.py scripts/evaluation/summarize.py scripts/evaluation/evaluate.sh)
    eval_settings=("$(quast.py --version)" "$(minimap2 --version)" "$threads" "$min_contig_bp"
                   "$junction_preset" "$junction_flank_bp" "$junction_min_mapq")
    eval_outputs=("$evaluation_dir/summary.tsv" "$evaluation_dir/quast/report.tsv" "$evaluation_dir/quast/report.html"
                  "$evaluation_dir/junction_reads.tsv")
    if [[ -n "${control_ref:-}" ]]; then
        eval_inputs+=("$control_ref")
        eval_settings+=("$(blastn -version)" ${blastn_options[@]+"${blastn_options[@]}"})
        eval_outputs+=("$evaluation_dir/control_hits.tsv")
    fi
    signature=$(python scripts/qc/cache.py signature --input "${eval_inputs[@]}" -- "${eval_settings[@]}")
    if python scripts/qc/cache.py check "$marker" "$signature" "${eval_outputs[@]}"; then
        echo "Reused $evaluation_dir" >&3
        exit 0
    fi
    rm -f "$marker"
fi
label_list=$(IFS=,; echo "${labels[*]}")
quast.py --version
quast.py "${assemblies[@]}" --labels "$label_list" --min-contig "$min_contig_bp" --threads "$threads" \
    -o "$evaluation_dir/quast"
for index in "${!assemblies[@]}"; do
    summary_options+=(--assembly "${labels[$index]}" "${assemblies[$index]}")
done
python scripts/evaluation/summarize.py "$evaluation_dir" "$min_contig_bp" "${summary_options[@]}"

# 3. Examine Unicycler junctions and screen the selected assemblies for the known control.
if [[ "$use_unicycler" == true ]]; then
    minimap2 --version
    python scripts/evaluation/check_junctions.py "$hybrid_fasta" "$ont" "$evaluation_dir/junction_reads.tsv" \
        "$threads" "$junction_flank_bp" "$junction_min_mapq" --preset "$junction_preset"
fi
if [[ -n "${control_ref:-}" ]]; then
    blastn -version
    {
        for assembly in "${assemblies[@]}"; do
            echo "# assembly=$assembly"
            blastn -query "$control_ref" -subject "$assembly" ${blastn_options[@]+"${blastn_options[@]}"} \
                -outfmt '7 qseqid sseqid pident length qstart qend sstart send qlen slen'
        done
    } > "$evaluation_dir/control_hits.tsv"
else
    rm -f "$evaluation_dir/control_hits.tsv"
fi
if [[ "$cache_evaluation" == true ]]; then
    python scripts/qc/cache.py record "$marker" "$signature" "${eval_outputs[@]}"
fi
echo "Completed $sample $step: ${methods[*]}"
