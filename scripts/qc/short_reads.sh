# Illumina paired reads, one sample per invocation of workflows/assemble.sh.
# short-qc inspects raw R1/R2. fastp writes clean FASTQs and filtering reports.
# clean-qc optionally inspects the saved clean FASTQs with FastQC.
short_qc_dir="$results_dir/$qc_stage/$sample/short_reads"
clean="$processed_dir/$sample"
short1="$clean/R1.fq.gz"
short2="$clean/R2.fq.gz"
mkdir -p "$short_qc_dir"

case "$step" in
short-qc)
    # 1. Inspect the raw reads and verify mate order.
    require_tools seqkit python fastqc
    require_inputs "$r1" "$r2"
    seqkit_version=$(seqkit version)
    fastqc_version=$(fastqc --version)
    qc_inputs=("$r1" "$r2" scripts/qc/short_reads.sh scripts/qc/check_pairs.py)
    qc_settings=("$seqkit_version" "$fastqc_version" "$threads" "$fastqc_threads" "$seqkit_fq_encoding")
    qc_outputs=("$short_qc_dir/short-stats.tsv" "$short_qc_dir/pairs.txt")
    fastqc_outputs "$short_qc_dir" "$r1" "$r2"
    qc_begin "$short_qc_dir"
    seqkit stats -j "$threads" -a -T --fq-encoding "$seqkit_fq_encoding" "$r1" "$r2" > "$short_qc_dir/short-stats.tsv"
    python scripts/qc/check_pairs.py "$r1" "$r2" > "$short_qc_dir/pairs.txt"
    fastqc --threads "$fastqc_threads" --outdir "$short_qc_dir" "$r1" "$r2"
    ;;
fastp)
    # 2. Clean both mates together, save the reports and verify the output pairs.
    require_tools fastp python
    require_inputs "$r1" "$r2"
    mkdir -p "$clean"
    fastp_version=$(fastp --version 2>&1)
    qc_inputs=("$r1" "$r2" scripts/qc/short_reads.sh scripts/qc/check_pairs.py)
    # File-backed adapter and index lists can change without a change in the argument string.
    option_name=
    for argument in ${fastp_options[@]+"${fastp_options[@]}"}; do
        case "$option_name" in
            --adapter_fasta|--filter_by_index1|--filter_by_index2) qc_inputs+=("$argument") ;;
        esac
        case "$argument" in
            --adapter_fasta=*|--filter_by_index1=*|--filter_by_index2=*) qc_inputs+=("${argument#*=}") ;;
        esac
        option_name=$argument
    done
    qc_settings=("$fastp_version" "$threads" ${fastp_options[@]+"${fastp_options[@]}"})
    qc_outputs=("$short1" "$short2" "$short_qc_dir/fastp.html" "$short_qc_dir/fastp.json")
    qc_begin "$short_qc_dir"
    fastp --in1 "$r1" --in2 "$r2" \
        --out1 "$short1" --out2 "$short2" --thread "$threads" \
        ${fastp_options[@]+"${fastp_options[@]}"} \
        --html "$short_qc_dir/fastp.html" --json "$short_qc_dir/fastp.json"
    python scripts/qc/check_pairs.py "$short1" "$short2"
    ;;
clean-qc)
    # 3. Inspect the filtered reads separately from the raw FastQC reports.
    require_tools fastqc python
    require_inputs "$short1" "$short2"
    mkdir -p "$short_qc_dir/clean_fastqc"
    fastqc_version=$(fastqc --version)
    qc_inputs=("$short1" "$short2" scripts/qc/short_reads.sh)
    qc_settings=("$fastqc_version" "$fastqc_threads")
    qc_outputs=()
    fastqc_outputs "$short_qc_dir/clean_fastqc" "$short1" "$short2"
    qc_begin "$short_qc_dir"
    fastqc --threads "$fastqc_threads" --outdir "$short_qc_dir/clean_fastqc" "$short1" "$short2"
    ;;
esac
qc_finish
