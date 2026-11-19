#!/usr/bin/env bash
# Read-only check: do the test-pool reads start with an inline UMI?
# Compares the 7-mer at read positions 1-7 (candidate UMI) with a 7-mer from
# positions 31-37 (genomic control). A nonrandom UMI set shows up as a few
# hundred 7-mers covering nearly all reads; genomic sequence does not.
set -euo pipefail

DATA=/athena/elementolab/scratch/asd2007/sp/datasets/testpools/ecms7991

summarise() {
    local fastq=$1
    zcat "$fastq" | gawk '
        NR % 4 == 2 {
            umi[substr($0, 1, 7)]++
            skip[substr($0, 8, 1)]++
            ctrl[substr($0, 31, 7)]++
            n++
        }
        function top_fraction(counts, k,    sorted, m, i, s) {
            m = asort(counts, sorted, "@val_num_desc")
            for (i = 1; i <= k && i <= m; i++) s += sorted[i]
            return sprintf("distinct=%d top%d_cover=%.1f%%", m, k, 100 * s / n)
        }
        END {
            printf "  reads=%d\n", n
            printf "  pos1-7   : %s\n", top_fraction(umi, 120)
            printf "  pos31-37 : %s\n", top_fraction(ctrl, 120)
            printf "  pos8 base:"
            for (b in skip) printf " %s=%.1f%%", b, 100 * skip[b] / n
            printf "\n"
            m = asorti(umi, names, "@val_num_desc")
            printf "  top pos1-7:"
            for (i = 1; i <= 6; i++) printf " %s(%d)", names[i], umi[names[i]]
            printf "\n"
        }'
}

for sample in Sample_2103_P1-P6_cfDNA_5-base Sample_PM2083_BUF1_Ctrl_5-base Sample_B1; do
    for read in R1 R2; do
        fastq=$(ls "$DATA/$sample"/*_"${read}"_001.fastq.gz)
        echo "$sample $read"
        summarise "$fastq"
    done
done

echo "--- reference used by methylseq"
PROCESSED=$DATA/processed
grep -h -o -E '"(fasta|genome|igenomes_base)": *"[^"]*"' "$PROCESSED"/results-testpool1/pipeline_info/params_*.json 2>/dev/null | sort -u
find "$PROCESSED"/work/stage-* -maxdepth 3 -name 'genome.fa' 2>/dev/null | head -3
ls -d /athena/elementolab/scratch/asd2007/reference/igenomes/Homo_sapiens/*/* 2>/dev/null | head
