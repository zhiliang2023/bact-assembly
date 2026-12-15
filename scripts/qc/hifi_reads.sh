# Summarize HiFi FASTQ reads before Flye assembly.
long_qc_dir="$results_dir/$qc_stage/$sample/hifi_reads"
mkdir -p "$long_qc_dir"
require_tools seqkit python
require_inputs "${hifi:-}"
qc_inputs=("$hifi" scripts/qc/hifi_reads.sh)
qc_settings=("$(seqkit version)" "$threads" "$seqkit_fq_encoding")
qc_outputs=("$long_qc_dir/long-stats.tsv")
qc_begin "$long_qc_dir"
seqkit stats -j "$threads" -a -T --fq-encoding "$seqkit_fq_encoding" "$hifi" > "${qc_outputs[0]}"
qc_finish
