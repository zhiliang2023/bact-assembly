# Use the active project environment for tools and their subprocesses.
if [[ -z "${CONDA_PREFIX:-}" || "${CONDA_PREFIX##*/}" != bact-assembly ]]; then
    echo 'Activate the project environment: conda activate bact-assembly' >&2
    exit 1
fi
export PATH="$CONDA_PREFIX/bin:$CONDA_PREFIX/lib/jvm/bin:$(getconf PATH)"
export PYTHONNOUSERSITE=1
