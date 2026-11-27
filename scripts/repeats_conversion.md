# Converting RepeatMasker output to GFF3 tracks

The repeat tracks (for example `chimp/mPanTro3_repeats.v2.1.gff3` and `human/T2T/CHM13_repeats.v2.0.gff3`) are made in two steps: `repeatmasker_out_to_bed.sh` turns a RepeatMasker `.out` file into a simple BED file, and `repeats_bed_to_gff3.sh` turns that BED file into GFF3. When no liftover is needed, the two can be piped together, so no intermediate BED file is written:

```sh
scripts/repeatmasker_out_to_bed.sh in.out [seqname_map.tsv] | scripts/repeats_bed_to_gff3.sh - out.gff3
```

For the non-human primates the repeat files were made on assembly version 2.0, so the BED file is written out, lifted to 2.1, and then converted.

## Decisions

**Which lines count as repeats.** The original one-off command skipped the first three lines of the `.out` file, assuming they were RepeatMasker's usual column headers. The files we actually have (from GenomeArk and from UCSC) have no header, so this threw away the first three real repeats. Because of this, the chimp, gorilla and orangutan BED files, and so their GFF3 tracks, are each missing the first three repeats on chromosome 1. The new script keeps any line whose first field is a number (the alignment score) and skips everything else, so it works whether or not a header is present.

**Renaming chromosomes.** RepeatMasker files usually name chromosomes their own way (`chr1`), while our genomes and annotations use NCBI RefSeq accessions (`NC_060925.1`). For the other primates, the `.out` file was renamed beforehand with `convert_repeatmasker_seqnames.py`. The new script can also rename as it goes if it is given a two-column map file (old name, new name). Any repeat on a sequence that is not in the map is dropped, and the dropped counts are printed, rather than left with a name that matches nothing in the genome.

**Human T2T.** The human map, `human/T2T/chm13v2.0_ucsc_to_refseq.tsv`, was taken from the chromosome lines of the NCBI T2T annotation (`GCF_009914755.1`). Each chromosome's length implied by the RepeatMasker file matches the RefSeq sequence length exactly, so the two describe the same sequences. The NCBI version of T2T-CHM13v2.0 has no mitochondrial sequence, so the 5 repeats on `chrM` were dropped.
