#!/usr/bin/env bash
# Read-only check of the 3' end of the reads: how many R1 reads run through the
# insert into the adapter, and whether the 8 bases just before the adapter are
# the reverse complement of the mate's first 8 bases (its UMI + skip base).
set -euo pipefail

DATA=/athena/elementolab/scratch/asd2007/sp/datasets/testpools/ecms7991
DRAGEN_HOME=/home/fs01/asd2007/software/dragen-softwaremode-4.6.2.el8.x86_64
ADAPTER=CTGTCTCTTATACACATCT

for sample in Sample_PM2083_cfP1-cfP2_cfDNA_5-base Sample_PM2083_BUF1_Ctrl_5-base; do
    r1=$(ls "$DATA/$sample"/*_R1_001.fastq.gz)
    r2=$(ls "$DATA/$sample"/*_R2_001.fastq.gz)
    echo "$sample"
    paste <(zcat "$r1" | awk 'NR % 4 == 2') <(zcat "$r2" | awk 'NR % 4 == 2') |
        gawk -v adapter="$ADAPTER" '
            BEGIN { comp["A"] = "T"; comp["C"] = "G"; comp["G"] = "C"; comp["T"] = "A"; comp["N"] = "N" }
            function revcomp(s,    i, out) {
                for (i = length(s); i >= 1; i--) out = out comp[substr(s, i, 1)]
                return out
            }
            {
                n++
                at = index($1, adapter)
                if (at == 0) next
                with_adapter++
                if (at <= 8) next
                checkable++
                if (revcomp(substr($1, at - 8, 8)) == substr($2, 1, 8)) mate_umi++
            }
            END {
                printf "  pairs=%d  R1 with adapter=%d (%.1f%%)\n", n, with_adapter, 100 * with_adapter / n
                printf "  of those, 8 bases before adapter == revcomp(mate bases 1-8): %d of %d (%.1f%%)\n",
                    mate_umi, checkable, 100 * mate_umi / checkable
            }'
done

echo "--- adapter and overhang options in this DRAGEN build"
"$DRAGEN_HOME/bin/dragen" --help 2>&1 | gawk '
    /^ +--/ { keep = ($1 ~ /^--(trim-adapter-read[12]|trim-adapter-stringency|trim-adapter-r[12]-5prime|Aligner\.clip-pe-overhang|umi-nonrandom-whitelist|umi-metrics-interval-file)$/) }
    keep { sub(/^ +/, " "); print }'
cat "$DRAGEN_HOME/config/adapter_sequences.fasta"
