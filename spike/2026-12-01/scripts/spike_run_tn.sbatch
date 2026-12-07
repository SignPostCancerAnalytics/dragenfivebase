#!/usr/bin/env bash
#SBATCH --partition=scu-cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=02:00:00
#
# SPIKE (throwaway): one tumor-normal pair through the DRAGEN 4.6.2 5-base
# recipe in software mode: the phase 1 recipe plus the variant callers.
#
# Submitted with `signpost-ec2 run --provider cayuga --script`, which passes the
# settings in the environment:
#
#   MODE     preview (estimate only, not billed) or run (real analysis, BILLED)
#   LABEL    names the output directory, so each variant keeps its own evidence
#   CALLERS  snv, snv-sv or snv-sv-cnv: each run adds one caller to the last
#   UMI_ENABLE  optional; when set, its value is passed as --umi-enable (design 4.4)
#
# Tumor is the PM2083 tissue library and normal is its buffy coat. Both carry
# inline UMIs, so the 8 UMI/linker bases and the adapter are trimmed as in
# phase 1. UMIs are never collapsed.
set -euo pipefail

MODE=${MODE:?set MODE to preview or run}
LABEL=${LABEL:?set LABEL to the name of the output directory}
CALLERS=${CALLERS:?set CALLERS to snv, snv-sv or snv-sv-cnv}

DRAGEN_HOME=/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64
SPIKE=/athena/elementolab/scratch/asd2007/sp/dragen-spike
DATA=/athena/elementolab/scratch/asd2007/sp/datasets/testpools/ecms7991
REF=/athena/elementolab/scratch/asd2007/sp/reference/dragen/hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1
TUMOR=PM2083_Z1_Case_5-base
NORMAL=PM2083_BUF1_Ctrl_5-base
PREFIX=PM2083_TN
OUT=$SPIKE/runs/$LABEL
ADAPTERS=$SPIKE/scripts/adapter_5base.fa
INLINE_UMI_BASES=8
BASEQ_THRESHOLD=30
REQUIRED_OPEN_FILES=72000

case "$CALLERS" in
    snv)        caller_args=(--enable-variant-caller true) ;;
    snv-sv)     caller_args=(--enable-variant-caller true --enable-sv true) ;;
    snv-sv-cnv) caller_args=(--enable-variant-caller true --enable-sv true --enable-cnv true --cnv-use-somatic-vc-baf true) ;;
    *) echo "unknown CALLERS: $CALLERS" >&2; exit 2 ;;
esac

case "$MODE" in
    preview | run) ;;
    *) echo "unknown MODE: $MODE" >&2; exit 2 ;;
esac

# A billed run never reuses a directory: a second run there would meter again
# and overwrite the first run's evidence.
if [ "$MODE" = run ] && [ -e "$OUT" ]; then
    echo "ERROR: $OUT exists; pick a new LABEL" >&2
    exit 1
fi

# One-lane fastq list in the form the pipeline writes
write_fastq_list() {
    local sample=$1 list=$2 read1 read2
    read1=$(ls "$DATA/Sample_$sample"/*_R1_001.fastq.gz)
    read2=$(ls "$DATA/Sample_$sample"/*_R2_001.fastq.gz)
    printf '%s\n' 'RGID,RGSM,RGLB,Lane,Read1File,Read2File' \
        "$sample.1,$sample,$sample,1,$read1,$read2" > "$list"
}

# The key reaches DRAGEN through the environment, so it never appears in the
# command line, this log, or Slurm's job record.
export DRAGEN_API_KEY_FILE=$DRAGEN_HOME/illumina-api-key-dragen.txt

ulimit -n "$REQUIRED_OPEN_FILES"
scratch=/tmp/dragen-spike-${SLURM_JOB_ID:?must run under Slurm}
mkdir -p "$scratch" "$OUT"
trap 'rm -rf "$scratch"' EXIT

write_fastq_list "$TUMOR" "$OUT/tumor_fastq_list.csv"
write_fastq_list "$NORMAL" "$OUT/normal_fastq_list.csv"

args=(
    --ref-dir "$REF"
    --output-directory "$OUT"
    --output-file-prefix "$PREFIX"
    --intermediate-results-dir "$scratch"
    --num-threads "$SLURM_CPUS_PER_TASK"
    --tumor-fastq-list "$OUT/tumor_fastq_list.csv"
    --tumor-fastq-list-sample-id "$TUMOR"
    --fastq-list "$OUT/normal_fastq_list.csv"
    --fastq-list-sample-id "$NORMAL"
    --read-trimmers fixed-len,adapter
    --trim-r1-5prime "$INLINE_UMI_BASES"
    --trim-r2-5prime "$INLINE_UMI_BASES"
    --trim-adapter-read1 "$ADAPTERS"
    --trim-adapter-read2 "$ADAPTERS"
    --enable-map-align true
    --enable-map-align-output true
    --enable-sort true
    --enable-duplicate-marking true
    --methylation-conversion illumina
    --methylation-generate-cytosine-report true
    --mbias-report-include-overlaps true
    --methylation-baseq-threshold "$BASEQ_THRESHOLD"
    "${caller_args[@]}"
)
if [ -n "${UMI_ENABLE:-}" ]; then
    args+=(--umi-enable "$UMI_ENABLE")
fi
if [ "$MODE" = preview ]; then
    args=(--metering-preview "${args[@]}")
fi

echo "mode=$MODE label=$LABEL callers=$CALLERS host=$(hostname) cpus=$SLURM_CPUS_PER_TASK start=$(date -Is)"
"$DRAGEN_HOME/bin/dragen" "${args[@]}"
echo "end=$(date -Is)"

echo "--- files written to $OUT"
ls -la "$OUT"
echo "--- usage (absent after a preview)"
cat "$OUT"/Software_run_*_usage.txt 2>/dev/null || echo "no usage file"
