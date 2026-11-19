#!/usr/bin/env bash
#
# Start dragenfivebase on cayuga in the background, with the cayuga profile.
#
# Run it from a login shell, so that `module load java/jdk22` has already happened.
# Nextflow's own output goes to LAUNCH_DIR/nextflow.out. Extra arguments go to
# `nextflow run` unchanged, for example --dragen_metering_preview.
#
# Usage: scripts/cayuga_launch.sh LAUNCH_DIR SAMPLESHEET OUTDIR [nextflow args...]

set -euo pipefail

readonly NEXTFLOW_VERSION='26.04.1'

if [ "$#" -lt 3 ]; then
    echo "Usage: $(basename "$0") LAUNCH_DIR SAMPLESHEET OUTDIR [nextflow args...]" >&2
    exit 1
fi

if ! command -v java >/dev/null 2>&1; then
    echo "ERROR: java is not on PATH. Run this from a login shell, after 'module load java/jdk22'." >&2
    exit 1
fi

# Relative paths are taken from where the script was started, not from LAUNCH_DIR
absolute() {
    case "$1" in
        /*) printf '%s\n' "$1" ;;
        *) printf '%s\n' "$PWD/$1" ;;
    esac
}

launch_dir=$(absolute "$1")
samplesheet=$(absolute "$2")
outdir=$(absolute "$3")
shift 3

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)

# The user's shell pins an older Nextflow, below this pipeline's floor
export NXF_VER="$NEXTFLOW_VERSION"
export PATH="$HOME/.local/bin:$PATH"

mkdir -p "$launch_dir"
cd "$launch_dir"

nextflow -bg run "$repo_root" \
    -profile cayuga \
    --input "$samplesheet" \
    --outdir "$outdir" \
    -resume \
    "$@" > nextflow.out 2>&1

echo "Started dragenfivebase in $launch_dir; follow it with: tail -f $launch_dir/nextflow.out"
