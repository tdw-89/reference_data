#!/bin/zsh
# RepeatMasker .out -> 11-column BED6+5 on stdout:
#   chrom, start (0-based), end, <subfamily>#<class>/<family>, score, strand,
#   div (%), cons_start, cons_end, cons_left, rm_id
#
# Usage: ./repeatmasker_out_to_bed.sh <in.out|-> [seqname_map.tsv] > out.bed
#   seqname_map.tsv: optional, two tab-separated columns (name in .out, new name);
#   records on sequences missing from the map are dropped and counted on stderr.
set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "usage: $0 <in.out|-> [seqname_map.tsv]" >&2
    exit 1
fi
if [[ $# -eq 2 && ! -r $2 ]]; then
    echo "error: cannot read seqname map: $2" >&2
    exit 1
fi

awk -v map="${2:-}" '
BEGIN {
    OFS = "\t"
    if (map != "") {
        while ((getline line < map) > 0) {
            if (line == "" || line ~ /^#/) continue
            split(line, f, "\t")
            rename[f[1]] = f[2]
        }
        close(map)
    }
}
$1 ~ /^[0-9]+$/ && NF >= 14 {   # records only; skips header and blank lines
    chrom = $5
    if (map != "") {
        if (!(chrom in rename)) { dropped[chrom]++; next }
        chrom = rename[chrom]
    }
    strand = ($9 == "C" ? "-" : "+")
    cons_start = ($9 == "C" ? $14 : $12)
    cons_end = $13
    cons_left = ($9 == "C" ? $12 : $14)
    gsub(/[()]/, "", cons_start)
    gsub(/[()]/, "", cons_end)
    gsub(/[()]/, "", cons_left)
    rm_id = (NF >= 15 && $15 ~ /^[0-9]+$/) ? $15 : 0
    print chrom, $6 - 1, $7, $10 "#" $11, int($1), strand, $2, cons_start, cons_end, cons_left, rm_id
}
END {
    for (s in dropped) printf "dropped %d record(s) on unmapped sequence %s\n", dropped[s], s > "/dev/stderr"
}' "$1"
