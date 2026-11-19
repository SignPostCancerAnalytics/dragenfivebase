#!/usr/bin/env bash
#SBATCH --job-name=dragen-ref-fetch
#SBATCH --partition=scu-cpu
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/athena/elementolab/scratch/asd2007/sp/dragen-spike/logs/%x-%j.out
#
# Fetch Illumina's prebuilt hg38 v6 pangenome hash table (hash table version 12,
# for DRAGEN 4.5 and 4.6) and unpack it. No licence is involved.
#
# The name carries `methyl_cg`, the sub-table the 5-base recipe needs.
set -euo pipefail

NAME=hg38-alt_masked.cnv.graph.hla.methyl_cg.rna-12-r6.0-1
URL=https://webdata.illumina.com/downloads/software/dragen/resource-files/4.5/hash-tables/$NAME.tar.gz
DEST=/athena/elementolab/scratch/asd2007/sp/reference/dragen

tarball=$DEST/$NAME.tar.gz
target=$DEST/$NAME

mkdir -p "$target"
echo "start=$(date -Is) host=$(hostname)"
curl --fail --location --retry 5 --continue-at - --silent --show-error \
    --output "$tarball" "$URL"
echo "downloaded=$(date -Is) bytes=$(stat -c %s "$tarball")"
sha256sum "$tarball" | tee "$tarball.sha256"

tar -xzf "$tarball" -C "$target"
rm "$tarball"

echo "unpacked=$(date -Is)"
du -sh "$target"
find "$target" -maxdepth 2 | sort | head -80
