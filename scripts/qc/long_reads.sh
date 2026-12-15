# ONT raw reads, selected by workflows/assemble.sh long-qc.
long_qc_dir="$results_dir/$qc_stage/$sample/long_reads"
mkdir -p "$long_qc_dir"
require_tools seqkit NanoPlot python
require_inputs "$ont"

# 1. Summarize all raw reads.
seqkit_version=$(seqkit version)
nanoplot_version=$(NanoPlot --version)
qc_inputs=("$ont" scripts/qc/long_reads.sh)
qc_settings=("$seqkit_version" "$nanoplot_version" "$threads" "$seqkit_fq_encoding"
             ${nanoplot_options[@]+"${nanoplot_options[@]}"})
qc_outputs=("$long_qc_dir/long-stats.tsv" "$long_qc_dir/nanoplot/NanoStats.txt"
            "$long_qc_dir/nanoplot/NanoPlot-report.html" "$long_qc_dir/nanoplot")
qc_begin "$long_qc_dir"
seqkit stats -j "$threads" -a -T --fq-encoding "$seqkit_fq_encoding" "$ont" > "$long_qc_dir/long-stats.tsv"

# 2. Report the read length and quality distributions.
# The expansion also accepts an empty options array on macOS Bash 3.2.
NanoPlot --fastq "$ont" --threads "$threads" --outdir "$long_qc_dir/nanoplot" \
    ${nanoplot_options[@]+"${nanoplot_options[@]}"}
qc_finish
