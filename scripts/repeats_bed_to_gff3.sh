#!/bin/zsh
# Convert a RepeatMasker BED (6-column or 11-column BED6+5 as written by
# repeatmasker_out_to_bed.sh, lifted with `liftOver -bedPlus=6` if needed) into a
# GFF3 that BioinfoTools2's `add_features!` can load.
#
# Usage: ./repeats_bed_to_gff3.sh <in.bed|-> <out.gff3>   ("-" reads the BED from stdin)
#   e.g. ./repeatmasker_out_to_bed.sh in.out | ./repeats_bed_to_gff3.sh - out.gff3
#
# Input columns (first 6 required; columns 7-11 optional):
#   1: chrom, 2: start (0-based), 3: end (exclusive), 4: <subfamily>#<class>/<family>,
#   5: score, 6: strand, 7: div (%), 8: cons_start, 9: cons_end, 10: cons_left, 11: rm_id.
#
# Each row becomes one `repeat_region`. When columns 7-11 are present, they are carried
# both in GFF3 attributes and after the coordinate block in `ID`:
#   ID=<subfamily>#<class>/<family>:<chrom>:<start>-<end>:<rm_id>:<div>:<cons_start>:<cons_end>:<cons_left>
# `repeat_label` splits on the first `:`, so existing code reading `<subfamily>#<class>/<family>`
# works unchanged while BioinfoTools2's interned ID also exposes per-copy metadata.
# Lifting can leave two rows with the same name and coordinates, so a repeated base ID
# gets a `.<n>` suffix before the metadata fields.
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "usage: $0 <in.bed> <out.gff3>" >&2
    exit 1
fi

awk 'BEGIN { FS = OFS = "\t"; print "##gff-version 3" }
{
    start = $2 + 1
    base_id = $4 ":" $1 ":" start "-" $3
    if (base_id in seen) { base_id = base_id "." (++seen[base_id]) } else { seen[base_id] = 0 }
    if (NF >= 11) {
        id = base_id ":" $11 ":" $7 ":" $8 ":" $9 ":" $10
        attrs = "ID=" id ";rm_id=" $11 ";div=" $7 ";cons_start=" $8 ";cons_end=" $9 ";cons_left=" $10
    } else {
        attrs = "ID=" base_id
    }
    print $1, "RepeatMasker", "repeat_region", start, $3, $5, $6, ".", attrs
}' "$1" > "$2"
