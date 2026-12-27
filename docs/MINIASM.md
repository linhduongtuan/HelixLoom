# Assembling long reads from their overlaps, a port of miniasm

`helixloom miniasm` takes the overlaps of all long reads (nanopore or PacBio) against each other, in PAF, and makes an assembly graph in
GFA: it trims each read to what other reads cover, drops reads that lie inside others, builds a string graph, removes transitive arcs, dead
ends, bubbles and short overlaps, and writes the unbranched paths as **unitigs**. There is **no consensus step**: a unitig is pieces of
reads put end to end, and its bases are about as wrong as the reads'. Polish it with another tool before using the sequence.

```
helixloom map -x ava-ont -o reads.paf reads.fastq.gz
helixloom miniasm -f reads.fastq.gz -o assembly.gfa reads.paf
helixloom map -x ava-ont reads.fastq | helixloom miniasm -f reads.fastq - > assembly.gfa
```

The PAF may be gzipped, or `-` for the standard input; that of minimap2 should do as well, but none was tried. Without `-f` the segments
have `*` for their bases.

## Where it comes from, and the licence

[miniasm](https://github.com/lh3/miniasm) is by Heng Li, under the **MIT** licence (Copyright (c) 2015 Broad Institute; the notice is in
`CREDITS.md`). Its source (version 0.3-r179) was read for the options, the defaults and the rules; the program here is written new in Rust.
The paper is Li H., "Minimap and miniasm: fast mapping and de novo assembly for noisy long sequences", *Bioinformatics* 2016,
32(14):2103-2110, [doi:10.1093/bioinformatics/btw152](https://doi.org/10.1093/bioinformatics/btw152) (the README of the repository gives no
citation; this one was looked up in PubMed). **miniasm itself was never run** (it cannot be built here without a download): nothing says the
two give the same graph, and none of the paper's results is claimed here.

## What it does, in the order of `main.c`

1. Overlaps with a span under `-s` (2,000) on either read, or under `-m` (100) matching bases, are passed over. Each of the others is held
   from both sides. With `-R` the file is first read once to leave out reads well inside others of more than twice their length.
2. **First pass:** each read is trimmed to the longest stretch that `-c` (3) overlaps cover; overlaps are cut to match, and those that are
   neither an overlap of ends nor a containment are dropped.
3. **Second pass:** the same, not counting the `-s`/2 bases at each end of an overlap. Then reads inside another read, and reads left with
   no overlap, go.
4. **String graph:** a vertex for each strand of a read, an arc for each overlap of one end with another (unmatched ends of at most `-h`,
   at least `-I` of the whole matched). Then transitive reduction (`-g`), dead ends of up to `-e` reads and bubbles up to `-d` bases, `-n`
   rounds of removing overlaps under a share of the best at their end (`-r`, from 0.5 to 0.7), single reads between a fork and a join, small
   loops, and a last cut at `-F` (0.8). `-S N` stops after step N.
5. **Unitigs**, in GFA (`-p ug`, the default): `S` and `L` lines, and miniasm's own `a` lines (which read gives which bases) and `x` lines
   (a summary). `-p sg` writes the arcs between reads, `-p bed` the kept part of each read, `-p paf` the overlaps between the kept parts.

`helixloom miniasm --help` lists all options.

## As miniasm does it, although it may surprise

* A read with no arc, and a lone run of up to **four** reads, is in no unitig (the manual page says fewer than four).
* The default of `-s` is 2,000, as in its code (the manual page says 1,000).
* In `-p sg` the overlap of an `L` line is written `7000:`, not `7000M`, and there are no `S` lines.
* A trimmed read is called `name:first-last` in the output.
* `helixloom gfa inspect` and `helixloom gfastats` refuse the `a` and `x` lines. Take them out first:
  `grep -v '^[ax]' assembly.gfa > segments.gfa`. `gfastats` then counts the unitigs as segments; its contig and scaffold figures stay 0,
  since the file has no paths.

## Where it differs from miniasm (as its source reads)

* `-o` names the **output file**. miniasm's `-o`, the shortest overlap, is `--min-ovlp`; a bare number after `-o` is refused, so that a
  command line of miniasm's does not quietly write a file called `1000`.
* The PAF is checked: a line with fewer than 12 columns, a number that is none or is past 2^31 - 1, a strand that is not `+` or `-`, a place
  outside its read, a read with two lengths, and an empty file are errors that name the line (miniasm passes over lines with fewer than ten
  columns and does not check the rest).
* With `-f`, a read of the layout that is missing or holds something that is no letter is an error (miniasm leaves a missing read as `N`s),
  and so is any read of the PAF, in the layout or not, that is there twice or has another length than in the PAF. FASTQ must have four lines
  to a record, bases are written in capitals with `U` as `T`, `-f -` is not taken, and all reads are held in memory (miniasm reads them one
  by one).
* Trimming is worked out in signed numbers. miniasm's unsigned ones wrap for an overlap between opposite strands that lies wholly before
  the kept parts of both reads, and, by its source, keep it as an overlap of the whole of both; here it is dropped.
* Hits and arcs that tie keep the order of the file. miniasm's sort does not promise an order for ties, so the order of lines, and in rare
  cases which of two equal paths is kept, may differ.
* With `-n 1` miniasm's formula divides nought by nought; here the one round uses the lower ratio of `-r`.
* In a graph that is not symmetric (possible only with `-S` under 7) a walk along a unitig stops at a read it has already used; as the
  source reads, miniasm's could go round without end.
* Refused here: `-p bed` or `-p paf` with no pass of read selection (miniasm follows a null pointer), another `-p`, an unknown option,
  `-c 0`, `-n` above 1,000, ratios outside 0 to 1, and `-R` on anything but a plain file.
* The messages on the standard error are this program's own.

## What was tested, and what was not

* Hand-made cases, rule by rule: PAF parsing and its errors, the classes of an overlap, trimming, containment, transitive reduction, short
  overlaps, dead ends, internal reads, loops, a bubble, unitigs and their links, the four outputs, the command line.
* Error-free reads with exact overlaps give an exact stretch of the genome (60 kb, 220 reads, both strands, more than 56 kb of it).
* Simulated noisy reads end to end: a random 50 kb genome, 190 reads of up to 10 kb with 3 % substitutions, 3 % insertions and 3 %
  deletions, overlapped by `helixloom map -x ava-ont`: **one unitig of 49,930 bases** that covers 99.86 % of the genome at 91.77 % identity.
  This is one random genome without repeats, which is the easy case.
* The built command in a pipe, once, outside the test suite: a random 80 kb genome, 273 reads of up to 10 kb with the same errors,
  `map -x ava-ont | miniasm -f`: one unitig of 80,043 bases, which `helixloom map -c` puts on 99.85 % of the genome at 91.57 % identity.
  Gzipped input and a second run gave the same bytes.
* 1,500 sets of partly nonsensical overlaps under random options: no panic, no overflow, the same answer twice.
* **Never run beside miniasm, never on real reads, never on the PAF of minimap2, and no large data set:** speed and memory were not
  measured. No genome with repeats was tried. It is not a pipeline step and has no page in the app.
