# Judging an assembly by the k-mers of reads, a port of merqury

`helixloom merqury` asks the reads about an assembly, with no reference genome. A k-mer of the assembly that no read has is most likely a
wrong base, so their share gives a **QV** (a Phred-scaled error rate). The share of the reads' trustworthy k-mers that the assembly holds is
its **completeness**. How often the reads show a k-mer, split by how often the assembly has it (the **spectra**), shows collapsed and
doubled parts. With reads of the two parents of an individual it also tells which parent each part comes from: **phase blocks** and
**switch errors**.

```
helixloom merqury reads_1.fq.gz,reads_2.fq.gz assembly.fa out
helixloom merqury reads.fq.gz haplotype1.fa haplotype2.fa out
helixloom merqury child.fq.gz mother.fq.gz father.fq.gz hap1.fa hap2.fa out     # a trio
helixloom merqury best-k 5000000                                              # which -k suits a genome of 5 Mb
```

Reads are FASTA or FASTQ, gzip or not; the files of one set are joined with commas. `out` is the start of the names of the files written
(`out/run` puts them in the folder `out`, which must be there). `-k` is 21 unless given; merqury takes it from the database it is handed, so
ask `best-k` and give it. `helixloom merqury --help` lists all options.

**K-mers are counted in memory.** That suits viruses, bacteria and small genomes. It takes up to about **30 bytes for each base of the
reads** (made-up reads with 0.3 % errors: a 1 Mb genome at 40x, 1.1 GB; a 5 Mb genome at 30x, 4.4 GB in 16 s; at 100x, 7.4 GB in 43 s, as
a reviewer measured). A set of reads of **over 1,000,000,000 bases, or files of over 2 GB on the disk, is refused** before it is counted
(use a part of the reads: 30x of the genome is plenty); from 100 million bases on, the run says how much memory it expects. A vertebrate
genome is far out of reach. For those, use merqury with meryl.

## Where it comes from, and the licence

[merqury](https://github.com/marbl/merqury) is a work of the United States Government and in the **public domain** (its `LICENSE`, "PUBLIC
DOMAIN NOTICE"). It asks, not as a legal condition, that its authors be credited: Rhie A., Walenz B.P., Koren S. and Phillippy A.M.,
"Merqury: reference-free quality, completeness, and phasing assessment for genome assemblies", *Genome Biology* 2020, 21:245,
[doi:10.1186/s13059-020-02134-9](https://doi.org/10.1186/s13059-020-02134-9). Its scripts and `MerToPhaseBlock.java` were read through a
tool that sums up a web page rather than giving its raw text, and the program here is written new in Rust. meryl, which merqury counts with,
was not read. **merqury was never run here** (it needs meryl, R and Java): nothing says the two give the same numbers, and none of the
paper's results is claimed.

## What it writes

Names and columns are those merqury's scripts give, as far as they were read. The tables are tab-separated (`*.switches.txt` is one
sentence), and all files are put in place only when all of them are made. Files of an earlier run with the same `out` are written over,
and so are **those whose names have no `out`** (`NAME_only.bed`, `cutoffs.txt`, `inherited_hapmers.*`) when an earlier run left them in
the same folder, even one with another `out`. A file that the run reads is never written over.

| File | What is in it |
|---|---|
| `out.qv` | assembly, k-mers no read has, k-mers, QV, error rate; with two assemblies a row `Both` |
| `out.NAME.qv` | the same for each sequence |
| `out.completeness.stats` | assembly (or `both`), set (`all` or a hap-mer set), found, of, percent |
| `NAME_only.bed` | where the k-mers are that no read has, one line each |
| `out.NAME.spectra-cn.hist`, `out.spectra-cn.hist` | distinct k-mers of the reads by multiplicity and copies in the assembly |
| `out.NAME.only.hist`, `out.only.hist` | k-mers no read has: distinct (`1`), and further places (`2`) |
| `out.spectra-asm.hist`, `out.dist_only.hist` | the same by which assembly has them |
| `*.fl.svg`, `*.ln.svg`, `*.st.svg` | each spectrum filled, as lines, stacked |

`NAME` is the assembly's file name without `.fa`, `.fasta` and `.gz`. `NAME_only.bed` has no `out` before it and goes in the folder of
`out`, as do `cutoffs.txt` and `inherited_hapmers.*`.

A trio also gives: `cutoffs.txt`, `inherited_hapmers.hist` and its pictures; `out.NAME.mat.hapmer.spectra-hap-cn.hist` and
`out.NAME.pat.hapmer.spectra-hap-cn.hist` with pictures; `out.hapmers.count` (hap-mers on each sequence); `out.NAME.sort.bed` (each
hap-mer found); `out.NAME.100_20000.phased_block.bed` (sequence, start, end, parent, share of switches, switches, hap-mers), with `.counts`,
`.stats`, `.sizes`, `.switches.txt` and `.switch.bed`; `out.NAME.contig.sizes`, `out.NAME.scaff.sizes` (when there are gaps) and
`out.N50.stats` (N50 and, with `-g`, NG50 of blocks, contigs and scaffolds).

## The numbers

* **QV**: with `A` k-mers of the assembly (counted each time they occur) in no read and `T` k-mers in all, the error rate is
  `E = 1 - (1 - A/T)^(1/k)` and `QV = -10 log10 E`. No cut-off enters. An assembly with `A = 0` has QV `inf`.
* **Solid k-mers**, those that completeness counts, are the reads' k-mers seen **more** than a cut-off. merqury has the cut-off from a
  program that comes without source (`kmerHistToPloidyDepth.jar`). **The rule here is this program's own reading** of the paper: take the
  first multiplicity, from 2 on, that more k-mers have than the nearest smaller multiplicity that any k-mer has (so a multiplicity with no
  k-mers is passed over, which matters when every count is even, as when the same reads are listed twice), and cut one below it. It may
  well differ from merqury's, by one or more; QV does not depend on it, completeness and hap-mers do. The run says which cut-off it
  took, and `--cutoff N` sets it. When the histogram never rises (too few reads, or too small a k), the run stops and says so.
  **The rule assumes that errors fall away from multiplicity 1.** A reviewer found where it does not hold: a 10 kb genome read at
  3,000x with 0.5 % errors (an error then recurs about five times) got a cut-off of 2 and a completeness of 2 % for an error-free
  assembly (`--cutoff 25` gave 100 %); and with half of a genome at 3x and half at 40x the cut-off was 11 and the 3x half was dropped.
  The run now says so when the solid k-mers of the reads outnumber the assembly's distinct k-mers three times over (which an assembly
  that is a small part of the genome also does), and when the k is small for the assembly (`best-k` at a collision rate of 0.05); it is
  a note, not a refusal.
* **Hap-mers** (as `trio/hapmers.sh`): what one parent has and the other has not, cut off; of that, what the child's reads have, cut off
  again by the child's counts. `--parent-cutoffs M,P` and `--hapmer-cutoffs M,P` set these; `--parent-cutoffs 0,0` keeps all at the first
  step.
* **Phase blocks** (as `MerToPhaseBlock.java`): a block follows the hap-mers of one parent. A stretch of the other parent's of fewer than
  `--num-switch` (100) hap-mers spanning at most `--short-range` (20,000) bases is counted as switch errors inside the block; a longer one
  starts a new block. Switch errors are counted in **hap-mers, not events**: one wrong base can give up to `k` of them. Gaps do not end
  blocks unless `--break-at-gaps` is given.

## As merqury's code does it, although it may surprise

* At the end of a sequence, hap-mers of the other parent still pending are written as a small block of their own, which takes the parent of
  the **next** line and the switch count of the block before.
* At the end of the whole file, pending hap-mers stay in the last block and are not counted as switches.
* A block of a single hap-mer is not written.

These were taken from a summary of the Java, not from the Java itself, so they are the least sure part of the port.

## Where it differs from merqury (as its scripts were read)

* Input is reads, not meryl databases; counting is this program's own, k at most 32. No homopolymer compression (`merqury.sh -c`); only
  `best-k -c` is there.
* The solid k-mer cut-off, above.
* The parents are always called `mat` and `pat` (the second and third word), the hap-mer sets `mat.hapmer` and `pat.hapmer`.
* Pictures are SVG with this program's axes and colours, not R's PNG. **Not made:** the blob plots, the N-curve plots, `.wig` files, the
  meryl databases, the read set's `.hist` and `.filt` files, gap files and logs.
* The table `out.N50.stats` is this program's, in place of what the R scripts draw.
* In `phased_block.stats` the middle columns come from `bedCalcN50.jar`, which has no source: here they are blocks, total, smallest, mean,
  N50 and largest. The file is written new, not added to.
* Gaps are runs of `N` (`fastaGetGaps.jar` has no source).
* `NAME_only.bed` is not merged and has three columns.
* The name of a sequence ends at its first blank; two sequences of one name, and two assemblies of one file name, are refused.
* With `--break-at-gaps`, hap-mers pending at a gap are not carried past it, and a gap before the first hap-mer of a sequence is passed
  over. As the Java read, it does otherwise in both, apparently by mistake.
* `-g` and the other trio options are refused in a run without parents.
* There is no separate `qv.sh`, and none of the scripts for hamming error, false duplications or multiplicity.

## What was tested, and what was not

* Hand-made cases, rule by rule: awk's way of printing numbers, QV and `best-k` against values worked out apart, the cut-off rule (also
  with reads listed twice, which the first version got wrong: completeness 50.6 % instead of 100 %), all QV, completeness and spectrum
  files of two small assemblies against a count by hand, phase blocks on laid-out hap-mers, the command line and its errors, no input
  written over, the limit on the size of the reads, the two notes, a file that begins with a byte order mark.
* In the tests, reads simulated from random 60 kb genomes: 20 planted wrong bases, a deletion and a duplication; and a trio with a 10 kb
  switch and five single-base switches, gaps and two scaffolds.
* Once, outside the test suite, with the built command (development build). **No script, seed or data of these runs is kept, so they
  cannot be repeated exactly; a reviewer repeated the 1 Mb run on made-up data of its own and got 3.2 s, 1.09 GB and a QV of 35.33,
  the same order, and could not repeat the others.**
  * a 100 kb diploid trio with two assemblies: 24 tables came out **row for row the same** as from a short Python restatement of the rules.
    I wrote that restatement from the same reading of merqury, so it checks the arithmetic, not whether merqury was read rightly.
  * a random 1 Mb genome, 40 times covered by 150 base reads with 0.3 % errors, and a draft with 300 planted small errors, 20 kb left out
    and 10 kb twice: QV 35.34 (35.22 against the true genome's k-mers), completeness 97.38 % (the same as the truth), 9,980 solid k-mers
    seen twice in the draft (as planted). 8.6 s, about 1.1 GB of memory.
  * a 1 Mb trio with 0.2 % differences from an ancestor on each haplotype, 100 and 40 single-base switches and long switches planted: the
    long switches of 20 kb and more were found, their ends within 800 bases; one of 5 kb, with 84 hap-mers, was under the limit of 100 and
    so counted as switch errors in its block, as the rule says. Switch error rates 2.92 % and 1.00 % (2.89 % and 0.98 % with hap-mers taken
    from the error-free genomes). 33 s, about 1.2 GB.
  * three of the pictures were looked at.
* **Never run beside merqury or meryl, and never on real reads.** Only random genomes of up to 1 Mb with no natural repeats; no long reads
  (HiFi or other); speed and memory of larger genomes, a release build, Windows and the web build were not tried. It is not a pipeline step
  and has no page in the app.
