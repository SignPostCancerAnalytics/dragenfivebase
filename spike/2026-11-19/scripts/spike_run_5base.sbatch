#!/usr/bin/env bash
#SBATCH --job-name=dragen-5base-spike
#SBATCH --partition=scu-cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#SBATCH --output=/athena/elementolab/scratch/asd2007/sp/dragen-spike/logs/%x-%j.out
#
# SPIKE (throwaway): one test-pool library through the DRAGEN 4.6.2 5-base
# recipe in software mode, map/align plus methylation only.
#
#   spike_run_5base.sbatch preview LABEL [extra dragen args]   estimate only, not billed
#   spike_run_5base.sbatch run     LABEL [extra dragen args]   real analysis, BILLED
#
# LABEL names the output directory, so each variant keeps its own evidence.
# Extra arguments are appended to the DRAGEN command; that is how one variable
# at a time is changed between runs.
#
# The test-pool FASTQs were demultiplexed without UMI extraction or adapter
# trimming, so the base command trims the 8 inline UMI/linker bases from each
# 5' end and trims the adapter.
#
# REF_DIR in the environment picks the hash table; the default is the linear
# table built in this spike. Runs 1 to 3 used that table and so also passed
# `--validate-pangenome-reference false`, which is now an extra argument.
set -euo pipefail

MODE=${1:?usage: spike_run_5base.sbatch preview|run LABEL [extra dragen args]}
LABEL=${2:?usage: spike_run_5base.sbatch preview|run LABEL [extra dragen args]}
shift 2
extra_args=("$@")

DRAGEN_HOME=/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64
SPIKE=/athena/elementolab/scratch/asd2007/sp/dragen-spike
DATA=/athena/elementolab/scratch/asd2007/sp/datasets/testpools/ecms7991
SAMPLE=PM2083_cfP1-cfP2_cfDNA_5-base
REF=${REF_DIR:-$SPIKE/ref/GRCh38_igenomes_5base}
OUT=$SPIKE/runs/$LABEL
ADAPTERS=$SPIKE/scripts/adapter_5base.fa
INLINE_UMI_BASES=8
REQUIRED_OPEN_FILES=72000

read1=$(ls "$DATA/Sample_$SAMPLE"/*_R1_001.fastq.gz)
read2=$(ls "$DATA/Sample_$SAMPLE"/*_R2_001.fastq.gz)

# The key reaches DRAGEN through the environment, so it never appears in the
# command line, this log, or Slurm's job record.
export DRAGEN_API_KEY_FILE=$DRAGEN_HOME/illumina-api-key-dragen.txt

ulimit -n "$REQUIRED_OPEN_FILES"
scratch=/tmp/dragen-spike-${SLURM_JOB_ID:?must run under Slurm}
mkdir -p "$scratch" "$OUT"
trap 'rm -rf "$scratch"' EXIT

args=(
    --ref-dir "$REF"
    --output-directory "$OUT"
    --output-file-prefix "$SAMPLE"
    --intermediate-results-dir "$scratch"
    --num-threads "$SLURM_CPUS_PER_TASK"
    -1 "$read1"
    -2 "$read2"
    --RGID "$SAMPLE"
    --RGSM "$SAMPLE"
    --enable-map-align true
    --enable-map-align-output true
    --enable-sort true
    --enable-duplicate-marking true
    --methylation-conversion illumina
    --methylation-generate-cytosine-report true
    --mbias-report-include-overlaps true
    --read-trimmers fixed-len,adapter
    --trim-r1-5prime "$INLINE_UMI_BASES"
    --trim-r2-5prime "$INLINE_UMI_BASES"
    --trim-adapter-read1 "$ADAPTERS"
    --trim-adapter-read2 "$ADAPTERS"
    "${extra_args[@]}"
)

case "$MODE" in
    preview) args+=(--metering-preview) ;;
    run) ;;
    *) echo "unknown mode: $MODE" >&2; exit 2 ;;
esac

echo "mode=$MODE label=$LABEL extra=${extra_args[*]:-none} host=$(hostname) cpus=$SLURM_CPUS_PER_TASK start=$(date -Is)"
"$DRAGEN_HOME/bin/dragen" "${args[@]}"
echo "end=$(date -Is)"
