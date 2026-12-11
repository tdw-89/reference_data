# Converting RepeatMasker output to GFF3 tracks

The repeat tracks (for example `chimp/mPanTro3_repeats.v2.1.gff3` and `human/T2T/CHM13_repeats.v2.0.gff3`) are made in two steps: `repeatmasker_out_to_bed.sh` turns a RepeatMasker `.out` file into an 11-column BED6+5 file (carrying per-copy `% div`, consensus start/end/remaining bases, and RepeatMasker element ID in columns 7–11), and `repeats_bed_to_gff3.sh` turns that BED file into GFF3. When no liftover is needed, the two can be piped together, so no intermediate BED file is written:

```sh
scripts/repeatmasker_out_to_bed.sh in.out [seqname_map.tsv] | scripts/repeats_bed_to_gff3.sh - out.gff3
```

For the non-human primates the repeat files were made on assembly version 2.0, so the BED6+5 file is lifted to 2.1 with `liftOver -bedPlus=6 -minMatch=0.95` and then converted.

## Decisions

**Which lines count as repeats.** An earlier one-off command skipped the first three lines of the `.out` file, assuming they were RepeatMasker's usual column headers. The files from GenomeArk and UCSC have no header, so skipping three lines dropped the first three repeats on chromosome 1. `repeatmasker_out_to_bed.sh` keeps any line whose first field is a number (the alignment score) and skips everything else, and all four primate GFF3 tracks have been rebuilt with it.

**Per-copy metadata.** Columns 7–11 of the BED (`div`, `cons_start`, `cons_end`, `cons_left`, `rm_id`) are normalized to the repeat's own orientation (`cons_start` from `$14` and `cons_left` from `$12` on RepeatMasker `C`-strand rows) and written both as GFF3 attributes and after `<chrom>:<start>-<end>` in `ID`, so BioinfoTools2's interned `ID` exposes per-copy divergence, consensus completeness and fragment grouping while `repeat_label` (which splits on the first `:`) stays unchanged.

**Renaming chromosomes.** RepeatMasker files usually name chromosomes their own way (`chr1`), while our genomes and annotations use NCBI RefSeq accessions (`NC_060925.1`). For the non-human primates, the `.out` file was renamed beforehand with `convert_repeatmasker_seqnames.py` (and for gorilla, whose v2.0→v2.1 chain targets v2.1 GenomeArk names, the lifted BED target names are mapped to RefSeq via `sequence_report.tsv`). `repeatmasker_out_to_bed.sh` can also rename as it goes if given a two-column map file (old name, new name); any repeat on a sequence absent from the map is dropped and counted on stderr.

**Human T2T.** The human map, `human/T2T/chm13v2.0_ucsc_to_refseq.tsv`, was taken from the chromosome lines of the NCBI T2T annotation (`GCF_009914755.1`). Each chromosome's length implied by the RepeatMasker file matches the RefSeq sequence length exactly, so the two describe the same sequences. The NCBI version of T2T-CHM13v2.0 has no mitochondrial sequence, so the 5 repeats on `chrM` were dropped.
