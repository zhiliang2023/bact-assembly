# The caller declares the inputs, settings and required products for one QC step.
qc_begin() {
    qc_marker="$1/.$step.done.json"
    qc_signature=$(python scripts/qc/cache.py signature --input "${qc_inputs[@]}" -- "${qc_settings[@]}")
    if python scripts/qc/cache.py check "$qc_marker" "$qc_signature" "${qc_outputs[@]}"; then
        echo "Reused $sample $step" >&3
        echo "Reused $sample $step"
        exit 0
    fi
    # Invalidate the previous success record before any output is opened.
    rm -f "$qc_marker"
}

qc_finish() {
    python scripts/qc/cache.py record "$qc_marker" "$qc_signature" "${qc_outputs[@]}"
}

fastqc_outputs() {
    local directory=$1 read name previous=
    shift
    for read in "$@"; do
        name=${read##*/}
        name=${name%.gz}
        name=${name%.bz2}
        name=${name%.txt}
        name=${name%.fastq}
        name=${name%.fq}
        if [[ -n "$previous" && "$previous" == "$name" ]]; then
            preflight_error "FastQC requires distinct report names for R1 and R2"
        fi
        previous=$name
        qc_outputs+=("$directory/${name}_fastqc.html" "$directory/${name}_fastqc.zip")
    done
}
