#!/usr/bin/env bash
set -euo pipefail
usage() {
    echo 'Usage: bash workflows/assemble.sh {short-qc|fastp|clean-qc|long-qc|hifi-qc|illumina|nanopore|hybrid|compare} [sample_id]'
    echo 'Example: bash workflows/assemble.sh short-qc test01 (default sample: test01)'
    echo 'An existing trusted legacy .sh configuration can also be supplied as the second argument.'
}
case "${1:-}" in
    -h|--help) usage; exit 0 ;;
    short-qc|fastp|clean-qc|long-qc|hifi-qc|illumina|nanopore|hybrid|compare) step=$1 ;;
    *) usage >&2; exit 2 ;;
esac
[[ $# -le 2 ]] || { usage >&2; exit 2; }

cd "$(dirname "$0")/.."
selection=${2:-test01}
case "$step" in
    illumina)  exec bash scripts/assembly/spades.sh "$selection" ;;
    nanopore)  exec bash scripts/assembly/flye.sh "$selection" ;;
    hybrid)    exec bash scripts/assembly/unicycler.sh "$selection" ;;
    compare)   exec bash scripts/evaluation/evaluate.sh "$selection" spades flye unicycler ;;
esac

source workflows/sample_context.sh
start_step_log
if [[ "$step" == fastp && "$trim_reads" != true ]]; then
    echo "Skipped $sample fastp (trim_reads=$trim_reads)" >&3
    exit 0
fi
source scripts/qc/cache.sh
case "$step" in
    short-qc|fastp|clean-qc) source scripts/qc/short_reads.sh ;;
    long-qc) source scripts/qc/long_reads.sh ;;
    hifi-qc) source scripts/qc/hifi_reads.sh ;;
esac
echo "Completed $sample $step"
