# Clustering long transcriptome reads by gene, after isONclust

`helixloom isonclust` takes long cDNA or RNA reads (nanopore, PacBio Iso-Seq) in FASTQ and puts together those that come from one gene,
without a reference genome. The isoforms of a gene belong in one cluster; genes that are nearly the same may end up in one too.

```
helixloom isonclust --ont    --fastq reads.fastq    --outfolder out
helixloom isonclust --isoseq --fastq reads.fastq.gz --outfolder out
helixloom isonclust write_fastq --clusters out/final_clusters.tsv --fastq reads.fastq --outfolder fastq_per_cluster --N 2
```

**Before running it:** take barcodes and primers off the reads and turn them all the same way (for nanopore cDNA Pychopper does that,
for Iso-Seq lima and what follows it). Reads are compared as they are written, never as reverse complements, so a gene sequenced from
both strands gives two clusters.

**The answer** is `out/final_clusters.tsv`: a line for each read, the number of its cluster, a tab, and the read's name (its header up to
the first blank). There is no header line. Cluster 0 is the largest; clusters of one size stand in the order they were founded; in a
cluster the first read is its representative. `write_fastq` writes `<number>.fastq` for each cluster of at least `--N` reads (default 1),
each record as it was read (bases in capitals, a bare `+` line). It does not remove files that an earlier run left in the folder.

| Option | Meaning | Default |
|---|---|---|
| `--ont` | k 13, w 20 | |
| `--isoseq` | k 15, w 50 | also when no preset is given |
| `--k`, `--w` | length of a minimizer (1 to 32), k-mers in its window (at least k); replace the preset's, wherever they stand | |
| `--mapped_threshold` | join when more than this share of the read is covered by shared minimizers | 0.7 |
| `--aligned_threshold` | or, failing that, when more than this share of the alignment's windows are good | 0.4 |
| `--min_fraction` | try clusters while they share this part of what the first one shares | 0.8 |
| `--min_shared` | and at least this many minimizers | 5 |
| `--min_prob_no_hits` | count a stretch without shared minimizers when errors give it with more than this probability | 0.1 |
| `--t` | taken so that old command lines run; **not used**: all the cores prepare the reads and align, and the answer is the same for any number of them | |

## Where it comes from, the licence, and the citation

[isONclust](https://github.com/ksahlin/isONclust) is by Kristoffer Sahlin and Paul Medvedev and is under the **GPL-3.0**; HelixLoom is
under MIT. **None of isONclust's source was read**, neither the Python nor the Rust port that its repository holds, and no code of theirs
is here. The program was written from notes made on the paper, its wiki appendix and the README. The paper was read through a tool that
summarises pages, so a rule may be wrong in a detail that nobody here has seen. **isONclust was not run**, and none of the paper's
results is claimed for this program.

Sahlin K, Medvedev P. "De Novo Clustering of Long-Read Transcriptome Data Using a Greedy, Quality Value-Based Algorithm."
*Journal of Computational Biology* 2020, 27(4):472-484. [doi:10.1089/cmb.2019.0299](https://doi.org/10.1089/cmb.2019.0299)

## What it does

1. Each run of one base is made one base (the homopolymer compression), with the best quality of the run.
2. Reads are taken in the order of the number of their k-mers expected to be free of errors (from the qualities of the compressed read),
   the highest first. One pass; nothing is moved afterwards.
3. The minimizers of the read (the smallest k-mer in each window of w k-mers) are looked up among those of the **representatives**, the
   reads that founded the clusters. Clusters are tried from the one that shares the most, while they share at least `--min_shared` and at
   least `--min_fraction` of the most.
4. For each, the share of the read that is covered is worked out: stretches between two shared minimizers count; a stretch that holds `i`
   minimizers that are not shared counts when `p^i > --min_prob_no_hits`, where `p` is how often a minimizer is lost between two reads of
   one transcript with these two error rates. Above `--mapped_threshold` the read joins.
5. Otherwise the read is aligned, ends free, to the representatives that share the most. The scores are match 2, mismatch -2, gap
   extension 1 and gap opening 2, 3, 4 or 5 as the sum of the two error rates is over 0.1, over 0.04, over 0.01 or less. A window of k
   columns from each base of the read is good when no more than (sum of the error rates) x k of its columns are other than a match. Above
   `--aligned_threshold` good windows the read joins.
6. Otherwise it founds a cluster and is its representative. No consensus is made.

The error rate of a read is the mean of 10^(-Q/10) over its qualities.

## This program's own choices

The description says nothing, or two things, about these:

* `--min_fraction` is **0.8**, the default that the tool is said to have; the paper says 70 %.
* Quality values are Phred+33. The error rate is that of the read as it came, not of the compressed read; the order of reads is by the
  compressed one. Equal scores keep the order of the file.
* Of equal k-mers in a window the leftmost is the minimizer. A read with fewer than w k-mers has one window; one shorter than k once
  compressed is a cluster of its own.
* A shared minimizer is counted once for each place in the read, however often the representative has it. Equal counts: the older cluster
  first. A threshold is passed by what is above it, not equal to it.
* The covered share is measured on the compressed read, the ends included.
* `p` is simulated when first needed (1,000 pairs of reads of a random transcript of 1,000 bases, with the run's k and w; substitutions,
  insertions and deletions equally often; error rates in whole percent, 1 % at the least), from a fixed seed.
* The alignment is of the reads as they came (not compressed), by this program's own aligner with the scores times five (its match is
  fixed at 10). An end of one read that overhangs the other counts as wrong columns. The read is aligned whenever it shares at least one
  minimizer, even when too few to have been tried in step 4; of several equal ones the oldest that passes takes it.
* **A pair too large for the aligner's table** ((read + 1) x (representative + 1) over 40 million, about 6,300 x 6,300 bases) is not
  aligned and not joined that way; the run says how many such pairs there were. Long reads can therefore split a gene.
* Bases other than A, C, G, T are read as A (U as T); the run says how many.
* Names must be there and be different: two reads of one name are refused, since the clusters file could not tell them apart. FASTA is
  refused.
* `write_fastq`: the file names, the default `--N 1`, and the refusal of a read that is not in the FASTQ or is listed twice.

## Known differences from isONclust

* One pass on one thread of decisions (the alignments of equal candidates use the other cores). isONclust takes `--t`; how it divides the
  work is not known from what was read.
* No filter by mean quality (a `--q` option is believed to exist), no `--flnc` or `--ccs` input, and no files besides
  `final_clusters.tsv`.
* The reads of a cluster are not compared with isONclust's: **expect other numbers**.

## What was tested, and what was not

Tests in the suite (`cargo test -- isonclust`) check the rules one by one on hand-made cases, the command line and its refusals, and one
simulation: 8 genes of five exons and two paralogues, isoforms that skip an exon, 250 reads with 5 to 12 % errors and qualities to match;
`--ont` gives homogeneity 1.000 and completeness 0.919.

Larger runs, made once with a separate simulator outside the repository (genes of 4 to 9 random exons of 60 to 300 bases; up to 4
isoforms by skipping an inner exon; paralogues with 2, 5, 10, 15, 20 and 30 % of their bases changed; uneven numbers of reads;
substitutions, insertions and deletions equally often at the rate the quality of each base states). Homogeneity says that a cluster holds
one gene, completeness that a gene is in one cluster, V is their harmonic mean (Rosenberg and Hirschberg 2007):

| Reads | Genes with reads | Errors | Preset | Clusters (of one read) | Homogeneity | Completeness | V | CPU time |
|---|---|---|---|---|---|---|---|---|
| 3,000 | 36 | 5-12 % | `--ont` | 80 (14) | 0.994 | 0.915 | 0.953 | 11 s |
| 3,000, up to 30 % cut off the 5' end | 36 | 5-12 % | `--ont` | 133 (38) | 0.976 | 0.827 | 0.895 | 9 s |
| 3,000 | 36 | 5-7 % | `--ont` | 45 (4) | 0.988 | 0.983 | 0.986 | 8 s |
| 3,000 | 36 | 0.2-1 % | `--isoseq` | 35 (0) | 0.987 | 0.993 | 0.990 | 1 s |
| 6,000 | 499 | 5-12 % | `--ont` | 727 (143) | 0.999 | 0.965 | 0.982 | 28 s |

* The time is processor time on an Apple M1 Max that was busy with other work; elapsed times were up to about 4 s longer. The largest run
  took 125 MB of memory.
* The paralogues that ended up together were those with 2 % and, in some runs, 5 % of bases changed; those with 10 % or more stayed apart.
* **With 10 % errors a gene often splits**: a read then shares few minimizers with the representative, and its share of good windows is
  near the threshold of 0.4. Cut-off reads and isoforms make it worse.

**A reviewer's run, with a simulator of its own** (30 genes of 1 to 3 kb with 5 to 8 exons, 40 % of them with an exon-skipping isoform, and six
paralogues at 90 % identity; reads of one strand only; the answers are not those of the table above, which is another simulator):

| Reads | Errors | Preset | Clusters (of one read) | Homogeneity | Completeness | V | Time (wall) | Memory |
|---|---|---|---|---|---|---|---|---|
| 2,000 | 5-8 %, homopolymer indels, cut 5' and 3' ends | `--ont` | 33 (3) | 1.000 | 0.998 | 0.999 | 6.9 s | 71 MB |
| 2,000 | 0.5 % | `--isoseq` | 30 | 1.000 | 1.000 | 1.000 | 0.34 s | 59 MB |
| 6,000 (500 genes) | 5-8 % | `--ont` | 540 | | 0.995 | | 39 s (70 s of CPU) | 243 MB |
| 12,000 (1,243 genes) | 5-8 % | `--ont` | | | | 0.997 | 83 s (150 s of CPU) | 298 MB |
| 2,000 | 1 to 25 % | `--ont` | 88 for 30 genes | | | 0.918 | 22.6 s | |

* The 90 % paralogues stayed apart (99.9 % of the reads in the largest cluster of their gene).
* The answer was the same for 1, 2 and 8 workers and across four separate processes; the reads of the files of `write_fastq` together are
  the input records exactly.
* **Memory is about 11 times the size of the FASTQ** at 6,000 reads, since every read is held twice; time grew about in line from 6,000
  to 12,000 reads, and was not tried above that.
* With reads of 1 to 25 % errors the table of lost minimizers is simulated for every pair of whole-percent error rates that occurs, on
  one thread, which made that run slow; **a gene splits at high error rates**, as above.

**Not tested:** no real reads of any kind; never beside isONclust; no errors that favour homopolymers (as nanopore's do); no reads longer
than about 2 kb in the simulations, so the limit of the aligner was met only in a unit test; no more than 6,000 reads (speed and memory
on millions of reads are unknown, and all reads are held in memory); not built for the browser. It is not a pipeline step and has no
page in the app.

A read whose qualities say that it is nearly all errors (for example all `!`) passes the window rule with anything it shares a minimizer
with. Filter such reads out first (`helixloom filtlong`).
