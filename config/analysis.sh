# Values marked #default match the installed tool. Uncomment an option to enable it.
# Directories are in config/paths.sh. Read types and genome sizes are in data/meta/samples.tsv.

# Shared resources
threads=4                         # Used by fastp and the assemblers

# SeqKit: raw short- and long-read statistics
seqkit_fq_encoding=sanger         #default (Phred+33)

# FastQC: paired-end read reports
fastqc_threads=2                  # Process both mates concurrently

# fastp: paired-end adapter trimming and filtering
trim_reads=true                   # Use the same clean pairs for Illumina and hybrid assembly
fastp_options=(
    --detect_adapter_for_pe       # Detect adapter sequences in addition to overlap trimming
    --adapter_sequence auto       #default (R1)
    --adapter_sequence_r2 auto    #default (R2)
    --qualified_quality_phred 15  #default
    --unqualified_percent_limit 20 # Maximum percentage of bases below the quality cutoff (default 40)
    --average_qual 0              #default (no minimum mean read quality)
    --n_base_limit 5              #default
    --length_required 145         # Minimum length per mate after trimming
    # Minimum overlap (bp), maximum mismatches, and maximum mismatch percentage
    --overlap_len_require 18      # Minimum overlap length in bp (default 30)
    --overlap_diff_limit 3        # Maximum mismatches in the overlap (default 5)
    --overlap_diff_percent_limit 20 #default
    # --correction                #default off (correct mismatches in overlapping mates)
    # --trim_poly_g               # Force poly-G trimming. Instrument detection is the default.
    --poly_g_min_len 10           #default (when poly-G trimming is active)
    # --cut_tail                  #default off (trim low-quality bases from the 3' end)
    # Window settings apply only when sliding-window trimming is enabled.
    # --cut_window_size 16        # Window length in bp (default 4)
    # --cut_mean_quality 20       #default
)

# NanoPlot: ONT length and quality distributions
nanoplot_options=(
    # These filters affect only the report. SeqKit summarizes all raw reads.
    # --minlength 1000            # Minimum length in bp; no cutoff by default
    # --minqual 10                # Minimum mean read quality; no cutoff by default
)

# SPAdes: Illumina assembly (memory limit also applies to SPAdes within Unicycler)
spades_memory_gb=12               # RAM budget per SPAdes run, in GB (SPAdes 4.3.0 default: 250)
spades_options=(
    --isolate                     # High-coverage isolate mode, incompatible with --careful
    --cov-cutoff off              #default (alternatives: auto or a positive number)
    # -k 21,33,55,77              # Example; SPAdes selects k from read length by default
)

# Flye: long-read assembly; the sample table supplies read type and genome size
flye_options=(
    --iterations 1                #default (polishing rounds)
    # --min-overlap 3000          # Example in bp; estimated from the reads by default
    # --asm-coverage 40           # Initial assembly coverage cap; all reads by default
    # --read-error 0.03           # Example error rate; the default depends on read type
    # --scaffold                  #default off (graph-based scaffolding)
)

# Unicycler: hybrid assembly
hybrid_mode=normal                #default (conservative, normal, bold)
unicycler_keep=3                  # Retain intermediate graphs (default 1)
unicycler_options=(
    # --min_bridge_qual 10        # Mode-dependent defaults: 25, 10, 1
    # --kmers 21,51,71            # Example; selected from read length by default
    # --min_anchor_seg_len 1000   # Minimum anchor length in bp; automatic by default
    --depth_filter 0.25           #default (fraction of chromosomal depth)
    --min_component_size 1000     #default (bp)
    --min_dead_end_size 1000      #default (bp)
    --min_fasta_length 100        #default (bp)
    --linear_seqs 0               #default (expected number of linear sequences)
)

# QUAST: minimum contig length for both QUAST and summary.tsv
min_contig_bp=500                 #default

# minimap2: read support for circular junctions
junction_preset=map-ont
junction_flank_bp=500             # Minimum aligned bases on each side of the junction
junction_min_mapq=30              # Minimum MAPQ for a primary alignment

# BLASTn: align the known sequencing control
blastn_options=(
    -task megablast               #default
    -evalue 10                    #default (megablast)
    -dust no                      # Include low-complexity regions in the control search
)
