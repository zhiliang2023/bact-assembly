# Load one sample from the repository root. The caller sets selection and step.
source workflows/project_env.sh
source config/paths.sh
source config/analysis.sh
legacy_config=
if [[ "$selection" == *.sh && -f "$selection" ]]; then
    legacy_config=$selection
    source "$legacy_config"
else
    sample=$selection
    # Accept the former example command after moving test01 to the sample table.
    [[ "${selection#./}" != config/test01.sh && "$selection" != "$PWD/config/test01.sh" ]] || sample=test01
fi
[[ "$sample" =~ ^[a-zA-Z0-9_-][a-zA-Z0-9._-]*$ ]] || { echo "Invalid sample ID: $sample" >&2; exit 2; }
if [[ -z "$legacy_config" ]]; then
    samples_tsv="$meta_dir/samples.tsv"
    sample_row=$(awk -F '\t' -v id="$sample" '
        { sub(/\r$/, "") }
        NR == 1 {
            header = "sample_id\tr1\tr2\tont\tgenome_size_bp\tflye_read_type\tcontrol_ref"
            fields = NF
            if ($0 != header && $0 != header "\thifi") {
                print "Invalid sample table header: " FILENAME > "/dev/stderr"; bad=1; exit
            }
            next
        }
        $1 == id {
            if (NF != fields && !(fields == 8 && NF == 7)) { print "Invalid field count for " id > "/dev/stderr"; bad=1; exit }
            print; matches++
        }
        END {
            if (bad) exit 2
            if (matches != 1) { print "Expected one row for " id ", found " matches+0 > "/dev/stderr"; exit 2 }
        }
    ' "$samples_tsv")
    # A non-whitespace separator keeps empty TSV cells in their original positions.
    IFS=$'\034' read -r sample r1 r2 ont genome_size flye_read_type control_ref hifi <<< "${sample_row//$'\t'/$'\034'}"
    r1=${r1:+"$raw_dir/$r1"}
    r2=${r2:+"$raw_dir/$r2"}
    ont=${ont:+"$raw_dir/$ont"}
    hifi=${hifi:+"$raw_dir/$hifi"}
    control_ref=${control_ref:+"$refs_dir/$control_ref"}
    flye_mode=${flye_read_type:+--$flye_read_type}
fi
log_dir="$logs_dir/$sample"
mkdir -p "$log_dir"
# Hold one sample lock across the workflow and its child steps.
project_python="$CONDA_PREFIX/bin/python"
[[ -x "$project_python" ]] || { echo "Missing project Python: $project_python" >&2; exit 1; }
lock_file="$(cd "$log_dir" && pwd)/.workflow.lock"
if [[ ${BACT_SAMPLE_LOCK:-} != "$lock_file" ]]; then
    exec 9>> "$lock_file"
    export BACT_SAMPLE_LOCK="$lock_file"
fi
"$project_python" - "$sample" "$lock_file" <<'PYLOCK'
import fcntl
import os
import sys

try:
    if not os.path.samefile(9, sys.argv[2]):
        sys.exit("Invalid inherited sample lock")
    fcntl.flock(9, fcntl.LOCK_EX | fcntl.LOCK_NB)
except BlockingIOError:
    sys.exit(f"Another step is using sample {sys.argv[1]}. Retry after it finishes.")
PYLOCK

start_step_log() {
    log="$(cd "$log_dir" && pwd)/$step-$(date +%Y%m%d-%H%M%S)-$$.log"
    printf 'Log: %s\nFollow: tail -f %q\n' "$log" "$log" >&2
    exec 3>&2 > "$log" 2>&1
    trap 'echo "Failed: $sample $step at line $LINENO" >&2' ERR
    set -x
    date
    cat config/paths.sh config/analysis.sh
    if [[ -n "$legacy_config" ]]; then
        cat "$legacy_config"
    else
        head -n 1 "$samples_tsv"
        printf '%s\n' "$sample_row"
    fi
    export MPLCONFIGDIR="${TMPDIR:-/tmp}/bact-mpl-$UID"
    export OPENBLAS_NUM_THREADS=1
    export OMP_NUM_THREADS="$threads"
}

# 2. Check the requirements declared by the selected step.
preflight_error() {
    printf 'Preflight failed [%s/%s]: %s\n' "$sample" "$step" "$1" >&2
    printf 'Preflight failed [%s/%s]: %s\n' "$sample" "$step" "$1" >&3
    exit 1
}
require_tools() {
    local tool
    for tool in "$@"; do
        [[ -x "$CONDA_PREFIX/bin/$tool" ]] || preflight_error "Missing command in bact-assembly: $tool"
    done
}
require_inputs() {
    local path
    for path in "$@"; do
        [[ -f "$path" && -r "$path" && -s "$path" ]] || preflight_error "Expected a readable, nonempty file: $path"
    done
}

select_short_reads() {
    if [[ "$trim_reads" == true ]]; then
        short1="$processed_dir/$sample/R1.fq.gz"
        short2="$processed_dir/$sample/R2.fq.gz"
    else
        short1=$r1
        short2=$r2
    fi
}

check_assembly_dir() {
    if [[ -d "$1" && -n "$(ls -A "$1")" ]]; then
        echo "Assembly directory already contains results: $1. Move it aside or select a new results_dir before reassembly." >&2
        return 1
    fi
}

# Select one long-read library without requiring short reads.
select_flye_library() {
    local platform=${1:-}
    if [[ -z "$platform" ]]; then
        if [[ -n "${ont:-}" && -n "${hifi:-}" ]]; then
            echo "Both ONT and HiFi are available for $sample. Select ont or hifi." >&2
            return 2
        fi
        platform=ont
        [[ -z "${hifi:-}" ]] || platform=hifi
    fi
    case "$platform" in
        ont)
            flye_reads=${ont:-}
            flye_result=flye
            [[ "${flye_mode:-}" =~ ^--nano-(raw|hq|corr)$ ]] || {
                echo "Expected nano-raw, nano-hq or nano-corr for $sample." >&2
                return 2
            }
            ;;
        hifi)
            flye_reads=${hifi:-}
            flye_result=flye_hifi
            flye_mode=--pacbio-hifi
            ;;
        *) echo "Expected ont or hifi, got $platform" >&2; return 2 ;;
    esac
    [[ -s "$flye_reads" && -n "${genome_size:-}" ]] || {
        echo "Missing $platform reads or genome_size_bp for $sample" >&2
        return 2
    }
}
