#!/usr/bin/env bash
#SBATCH --job-name=dragen-ht-5base
#SBATCH --partition=scu-cpu
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=12:00:00
#SBATCH --output=/athena/elementolab/scratch/asd2007/sp/dragen-spike/logs/%x-%j.out
#
# SPIKE (throwaway): build a DRAGEN 4.6.2 hash table with the 5-base
# (methyl_cg) sub-table from the same GRCh38 FASTA nf-core/methylseq used.
#
# No API key is supplied on purpose. If the build needed a licence it would
# stop at startup; because it has no key it cannot draw credits either way.
set -euo pipefail

DRAGEN=/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64/bin/dragen
FASTA=/athena/elementolab/scratch/asd2007/reference/igenomes/Homo_sapiens/NCBI/GRCh38/Sequence/WholeGenomeFasta/genome.fa
OUT=/athena/elementolab/scratch/asd2007/sp/dragen-spike/ref/GRCh38_igenomes_5base
REQUIRED_OPEN_FILES=72000

unset DRAGEN_API_KEY_FILE DRAGEN_API_KEY_VALUE DRAGEN_LICENSE_CREDENTIALS_FILE
ulimit -n "$REQUIRED_OPEN_FILES"
echo "host=$(hostname) cpus=${SLURM_CPUS_PER_TASK} nofile=$(ulimit -n) nproc=$(ulimit -u)"
echo "start=$(date -Is)"

mkdir -p "$OUT"
"$DRAGEN" \
    --build-hash-table true \
    --ht-reference "$FASTA" \
    --output-directory "$OUT" \
    --ht-methylated-cg true \
    --ht-num-threads "$SLURM_CPUS_PER_TASK"

echo "end=$(date -Is)"
du -sh "$OUT" "$OUT"/methyl_cg 2>/dev/null || true
