# Structural variants from long reads, after Severus

`helixloom severus` takes long reads (nanopore or PacBio) aligned to a reference and calls deletions, insertions, duplications, inversions
and breakends of 50 bases or more. With a matched normal sample, or a panel of normals, it also says which calls are somatic. It is plan 2.18
of `docs/ROADMAP.md`.

```
helixloom map -c -a -o tumour.sam reference.fa tumour.fastq
helixloom map -c -a -o normal.sam reference.fa normal.fastq
helixloom severus tumour.sam --control normal.sam -o all.vcf --somatic somatic.vcf --table events.tsv
```

## Where it comes from, and the licence

[Severus](https://github.com/KolmogorovLab/Severus) is under the **BSD-3-Clause** licence (Copyright (c) 2023, National Institutes of
Health). Its source was read for the rules; **none of it is copied**. The paper is Keskus *et al.*, "Severus detects somatic structural
variation and complex rearrangements in cancer genomes using long-read sequencing", *Nature Biotechnology* 2026, 44(2):247-257,
[doi:10.1038/s41587-025-02618-8](https://doi.org/10.1038/s41587-025-02618-8). **Severus itself was never run**: nothing says the two call the
same variants, and none of the paper's accuracy is claimed here.

## What it reads

* **SAM or BAM, one file for each sample**, in any order and without an index. The header needs `@SQ` lines, the same in all files and all
  before the first alignment, and each primary or supplementary record needs the `NM` tag, as `helixloom map -c -a` and minimap2 write them.
* The pieces of a split read are **gathered by the read's name**; the `SA` tag is not used. Secondary records only count against a place.
  A record that is in a file twice counts once, and the program says how many there were.
* The inserted bases come from `SEQ`: an insertion in a record with `SEQ` of `*` is left out, and the program says how many.
* An `HP:i:1` or `HP:i:2` tag (a phased input) is used for the share of reads on each haplotype.
* Several tumour samples may be named; each has its column. `--control` names the one normal.

## What it does

1. **Pieces.** Each record is cut at its large deletions, and its large insertions are noted (large: `--min-sv-size` less 10 bases, or
   more).
2. **Which reads are believed.** A piece needs `--min-mapq`; a read with at least 7,000 aligned bases (or the N90 of the reads when that is
   less) of which at least half is aligned; and a mismatch rate that is not unusual where clean and unusual reads are mixed.
3. **Junctions.** Two pieces that follow each other on a read, with under `--max-unmapped-seq` unaligned bases between them, join two
   breakends. The breakends of all reads are clustered (`--bp-cluster-size`), and those of two clusters are one event.
4. **Insertions** of the CIGARs are clustered by place and length and checked against each other's bases; long clips at the place support
   them. A junction that an insertion or a duplication explains gives its reads to it.
5. **Filters**, support (`--min-support`, `--vaf-thr`) and, with a control, whether its reads are there to say that the variant is missing.
6. **Type.** A deletion or duplication from the sides of its ends (and, for a long one with other breakends inside, from the depth); an
   inversion from its two junctions; otherwise a breakend.

## What it writes

The **VCF** of all calls goes to the standard output, or to `-o`. Only calls that pass are in it. `--somatic` writes those that the control
lacks (or has in at most `--tin-ratio` of its reads) and that the panel does not know. `--table` writes every **event**, also those that
failed a filter, with the name of the filter. A sample is named after its file.

**Not everything that a read shows becomes an event**, and what does not is in no file: an insertion that fewer than two believed reads of a
sample have, or fewer than `--min-support` reads with the long clips; and a junction with a breakpoint that only one read shows, that no
believed piece shows, that lies within `--min-reference-flank` (10,000) of the end of its contig or whose reads mostly lead nowhere or to too
many places, and one that is shorter than `--min-sv-size` or that no read has with both pieces believed.

Each record has `PRECISE` or `IMPRECISE`, `SVTYPE`, `SVLEN`, `END` and `STRANDS` as they apply, `MAPQ`, and for each sample
`GT:VAF:hVAF:DR:DV`: the share of reads with the variant, for all reads and for each haplotype, and the reads of the reference and of the
variant. `REF` is `N`; the inserted bases follow an `N` in `ALT` (`--no-ins-seq` writes `<INS>`). `GT` is `0/1` for any support: **no genotype
is worked out**. A breakend has two records, tied by `MATE_ID`. `helixloom severus --help` lists the options and the filters.

Two things are written as Severus writes them, although VCF 4.2 has them otherwise: **`SVLEN` of a deletion is positive**, and the mate of a
breakend is named by `MATE_ID` (the specification has a negative `SVLEN` and `MATEID`). A program that reads the VCF by the specification
needs to know. (`helixloom jasmine` takes lengths either way.)

## In a pipeline

The step `severus` takes the SAM that the step `map` gives and ends the pipeline with the VCF (`docs/PIPELINES.md`):

```text
helixloom-pipeline 1
name: Somatic structural variants
input: reads
step map ref=reference.fa
step severus control=normal.bam calls=somatic
```

## Where it differs from Severus on purpose

* SAM and BAM in any order, no index, no `SA` tag. A record that is in a file twice is counted once.
* `--min-support` leaves `--vaf-thr` as it is. In Severus, giving `--min-support` switches `--vaf-thr` off; `--vaf-thr 0` does that here.
* The ends of junctions are clustered in one pool for each contig and direction, and a pair of ends is ordered by contig and place.
* A breakend that keeps what lies to its right is written one base further than Severus writes it, as the VCF specification has it.
* An inserted sequence follows an `N` in `ALT`; contigs are ordered as in the header, never by name.
* The comparisons of a read's mismatch rate and length with their thresholds for the depth include equality, so that reads without errors
  or of one length still count; the windows of a split read are counted as those of any other.
* The reads of a junction that an insertion explains are new to it when it did not see them itself, so that both junctions of a templated
  insertion are dropped.
* A panel of normals can make a call germline, never somatic against the control. The control's depth asked of an insertion is
  `--control-cov-thr`, as for a junction; "more than two contigs" counts the contigs at the other ends of the reads.

## Not built

VNTR resolution; the breakpoint graph with its cluster ids, files and plots; complex detailed types, templated and reciprocal
translocations, foldback inversions; `--single-bp`, `--whitelist`, `--low-quality`; loss of heterozygosity and collapsed duplications;
germline genotypes; the phasing VCF; and the bases inserted between the two sides of a junction (only their number, `INSLEN`).

## What was tested, and what was not

* Alignments written by hand, one rule at a time; and reads simulated from a random genome of 60 kb with four changes planted (deletions of
  1,500 and 300 bases, an inversion of 4,000, an insertion of 250), mapped with this program's mapper: the four are found within 30 bases,
  the normal sample has none of them, and the unchanged genome gives nothing.
* **The shares of reads came out low in that simulation**: 0.35 to 0.39 where one copy of two was changed, so about 0.5 was to be expected.
  Part of it was the mapper, which left out parts of reads at the inversion and has since been changed (`docs/MAP.md`, jumps). The rest was
  not settled: Severus's own rule does not believe a short piece past a breakpoint, a read of the reference needs no length past the place,
  and with some 15 to 30 reads chance is large. How this is with minimap2's alignments is **not known**. Treat a VAF as a rough number.
* **Never run on real reads, on minimap2's output, or beside Severus.** BAM was read only from files that this program's own tests made.
  Speed and memory were not measured on anything large; the whole of the pieces is held in memory.
