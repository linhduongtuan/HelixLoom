# Judging an assembly by read coverage, after HMM-Flagger

`helixloom flagger` takes the read coverage along a genome assembly and says, for each stretch of it, whether the coverage looks like the
assembly is right. The assembly is cut into **windows**, the mean coverage of each window is one observation, and a hidden Markov model
with four states gives every window its most probable state:

| State | Meaning | Coverage it expects |
|---|---|---|
| `Err` | erroneous: a misjoin, or a part that needs polishing | very low |
| `Dup` | falsely duplicated: probably one of two copies of a stretch that should be there once | about half the haploid coverage |
| `Hap` | haploid: as it should be | the haploid coverage |
| `Col` | collapsed: two or more highly similar stretches are one in the assembly | two, three, ... times the haploid coverage |

The answer is a BED file with a run for each stretch of one state, a table of how much of the assembly is in each state, and the
parameters that were fitted.

```
helixloom flagger --cov reads.cov.gz --output-dir out
helixloom flagger --bam reads.sorted.bam --output-dir out --preset ont-r10 --write-cov reads.cov
helixloom flagger --assembly asm.fa --reads reads.fq.gz --output-dir out --window-len 1000
```

## Where it comes from, and the licence

[HMM-Flagger](https://github.com/mobinasri/flagger) (Asri, Eizenga, Hebbar, Real, Lucas, Loucks, Calicchio, Diekhans, Eichler, Salama,
Miga and Paten, "Evaluating genome assemblies with HMM-Flagger", bioRxiv 2026) is licensed MIT, as the notes of this project say; its
`LICENSE` file was not read. This program is written new in Rust from **five of its documents, read as text**: `README.md`,
`docs/flagger/README.md`, `docs/hmm_test/README.md`, `docs/nbmm/README.md` and `docs/small_test/README.md`. **None of its source (C or
Python) was read, nor its paper, nor its WDL files, and it was not run beside this program.** What the five documents say is taken as
said; where they say nothing the rule is this program's own choice and is listed below. **No number of HMM-Flagger's is claimed and
nothing says that this program gives the same calls as it.**

## Options

Give one input and `--output-dir`.

| Option | |
|---|---|
| `--cov FILE.cov[.gz]` | the coverage as `.cov` text (below), gzip or not |
| `--bam FILE`, `--sam FILE` | alignments, **sorted so that those of one target are together** (`samtools sort`); the coverage is counted here |
| `--assembly FASTA --reads READS` | map `READS` (FASTA or FASTQ, gzip or not, joined with commas) to the assembly with this program's own mapper (the `minimap` command's `map-ont` options, base-level alignment on), then as `--sam` |
| `--write-cov FILE` | with an alignment or read input: also write the coverage as `.cov` (its text is held in memory until it is written) |
| `--count-secondary` | count secondary alignments too (default: not counted) |
| `--output-dir DIR` | where the seven files go; made if it is not there |
| `--preset hifi\|ont-r9\|ont-r10` | window length 16000, 16000 and 8000 (the documents' table); **a preset sets nothing else here**, the documents' presets also choose dependency factors, which are not built |
| `--window-len N` | bases in a window; replaces the preset's. The default is the `hifi` preset |
| `--expected-coverage X` | the haploid coverage to start the fitting from (default: estimated from the windows) |
| `--label-names A,B,C,D` | names of `Err,Dup,Hap,Col` in the BED and the summary. No blanks, quotes or control characters, four different names |
| `--collapsed-comps N` | the parts of `Col`, at 2, 3, ... N+1 times the haploid coverage; 1 to 64; default 4 |
| `--iterations N` | most iterations of Baum-Welch; default 100 (the documents' default) |
| `--tolerance X` | stop when no parameter has moved by X or more in one iteration; default 0.001 (the documents' default) |
| `--min-block-len E,D,C` | a block of `Err`, `Dup` or `Col` shorter than this many bases becomes `Hap`; default 0,0,0 |
| `--track-name S` | the name on the BED's track line; default `hmm_flagger` |
| `--threads N` | **taken and not used**: every core works on the contigs, one contig to a core, and the answer is the same for any number of cores |

Exit status: 0 done, 1 the work failed, 2 the options are wrong. All files of the answer are first written beside their places and then
renamed into them, so that a failure while writing leaves none of them; a failure in the renaming itself (a file that is locked in its
place) is found out at its turn and can leave the ones before it in place (the `put` that `gfastats` uses says so). **A file that the run
reads is never written over**: an input that is the same file as any output (including `--write-cov`), or an output name given twice, is
refused before any work is done. The folders that the files go in are looked at then too: a file is made in each and taken away, so a
folder that is read-only or not there (`--output-dir` is made, and `--write-cov` may be in it or in a folder that exists) is found out
before the hours that the work may take and not after them.

## The `.cov` file

As the documents show it: a line `>name size` for each contig, then a line `start end coverage` for each run of bases of one coverage,
counted **from 1 and closed** at both ends.

```
>contig_1 6
1 1 0
2 4 1
5 6 2
```

Blanks or tabs separate the fields (the writer uses tabs); a byte order mark, Windows line endings, empty lines and lines that begin with
`#` are passed over; the coverage may be a decimal. Bases that no run covers have coverage 0 (see below). Runs must come in order, inside the contig,
and not overlap; a contig may come once. A malformed file is refused with the line number (so is a header or a run with more fields than above).

**Bases in no run.** The documents' own command that leaves regions out of a coverage file (in the step about window-specific models of
`docs/flagger/README.md`: `bedtools intersect` with the contig minus the regions that may have coverage biases) makes a `.cov` whose header
keeps the full size of the contig and whose runs leave those bases out, and for HMM-Flagger a base in no run is a base **left out of
the analysis** as I read the document (not checked against it). Here it is a base with coverage 0, and its windows are likely to be called `Err`. The run
says on stderr how many bases were in no run, so that such a file is not fitted unseen; give a file that has every base (the form of
`samtools depth -aa` has them) or leave the regions out of the assembly. A `.cov` that `bam2cov` makes, which the documents say may carry
information on coverage bias, was never seen here. The file is **read as it streams** and only the sum
of each window is kept, so a file of a whole genome is not held in memory. A contig is allowed at most 2^26 windows (`--window-len` larger
if it has more). A haploid coverage to start from (given, or estimated from a file in which nearly every window is so large) that no density can be
computed for (the test gives 1e200 and 1e-320; a file of nothing but 1e200 does the same) is refused with a message, not fitted. A window of
such a size beside windows of ordinary coverage is limited like any window far above `Col` (step 2) and the rest is fitted.

## Alignments

SAM text and BAM are read with the readers of the `variants` command. For each target of the header, the coverage of every base is the
number of alignments that lay a base on it: the bases of `M`, `=` and `X` operations count; deletions, skips (`N`), insertions and clips do
not. Counted per target in a difference array of 4 bytes a base, held **for one target at a time**, so a 250 Mb chromosome takes about 1 GB
(not measured). Targets come in the order of the header; one that no alignment touches has coverage 0 from end to end.

* Unmapped reads are skipped. There is no mapping quality filter (the documents give `samtools depth -aa -Q 0` and say that reads in
  homozygous regions are expected to have low mapping quality and are not filtered).
* **Secondary alignments are not counted** unless `--count-secondary` is given. This is this program's choice. A read of two near-identical
  copies is put on one of them as primary and on the other as secondary; counting both makes each copy look haploid, which hides exactly
  the false duplication that `Dup` is for (measured below). `samtools depth`, which the documents use, leaves secondary
  alignments out by default as I know it (not checked here). Supplementary alignments count. Duplicate and QC-fail flags are not looked at:
  as I know it (not checked here either) `samtools depth` skips those reads by default too, so a file in which duplicates are marked gives
  more coverage here than the documents' command does.
* **An unsorted file is refused**: when a target comes again after another, the run stops and says which read, rather than hold the coverage
  of every target at once. Sort the file.
* An alignment that runs past the end of its target, a read that names a target the header does not have, a header without `@SQ` lines,
  and a target of more than 2^31 - 1 bases (what SAM and BAM allow; a wrong header could ask for terabytes) are errors.
* With `--assembly` and `--reads` every alignment is held in memory before it is counted: this is for small genomes. For a large one, map
  with the tool of your choice and give `--bam`.

## What it writes

| File | What is in it |
|---|---|
| `final_flagger_prediction.bed` | a track line `track name="NAME" visibility=2 itemRgb="On"`, then a row for each block: contig, start (from 0), end, label, `0`, `.`, start, end, colour |
| `prediction_summary_final.tsv` | counts and percentages of the bases and of the windows in each state |
| `emission_initial.tsv`, `emission_final.tsv` | mean, variance and weight of each state's Gaussian parts, before and after the fitting |
| `transition_initial.tsv`, `transition_final.tsv` | the transition matrix, with the `End` column and the `Start` row |
| `loglikelihood.tsv` | the log-likelihood of the windows after 0, 1, 2, ... updates |

The names and the shapes of the tables are those of the documents' examples. The colours are red (`Err`), orange (`Dup`), green (`Hap`) and
purple (`Col`), which the documents say; the numbers `255,0,0`, `255,165,0`, `0,170,0` and `128,0,128` are this program's. The summary has
the columns `Err Dup Hap Col Unk`, as the documents' commands read them; `Unk` is always 0, since every window gets a state. The documents'
summary also has rows by annotation and by size of event; here there is only `whole_genome` and `ALL_SIZES`. In the parameter tables only
`Values_Region_0` is written (no regions of their own). Numbers are written as `2.0000e+00`; the log-likelihood with four decimals; the
log-likelihood file has only those two columns. A line on stderr says how many contigs and windows, the haploid coverage the fit started
from and whether it was estimated, the iterations and whether it converged, and the share of each state.

## The method, step by step

1. **Windows.** A contig of `size` bases has `max(1, size / W)` windows of `W` bases (`W` is `--window-len`); the **last takes what is left
   over**, so it holds from `W` to `2W - 1` bases, or the whole contig if the contig is shorter than `W`. The observation of a window is the
   mean coverage of its bases.
2. **The haploid coverage to start from**, unless `--expected-coverage` gives it: the windows with coverage above 0 are put in a histogram of
   100 bins from 0 to the 99th percentile of their means (each window counts as many as its bases), smoothed over three bins; the centre of
   the highest bin is moved twice to the mean of the windows within a quarter above or below it. When that 99th percentile is more than four
   times the answer (more than 1 % of the windows far above the mode), the histogram is made again up to four times the answer, and
   again, until the percentile is within four times it (16 times at most): with 2 % of the windows at 100 times the coverage the bins were
   30 wide and the answer was 15 for 30; with 14 % at 1e9 times, an answer of 100,000 after one more histogram and 30.7 after the rest (the 14 % are then called `Col`, 14.30 % of the bases). With no window above 0 the run stops
   and asks for `--expected-coverage`. A genome that is mostly collapsed would fool it. **Windows far above Col are limited.** Once the
   haploid coverage is known (estimated or given), a window mean above `N + 2` times it, one multiple above the highest part of Col
   (`N + 1`), counts as that much in the fitting and in the calls (the windows are the same ones, so the BED and the counts of the summary are of
   them all; the log-likelihood is of the limited means). Without it a collapsed stretch of 20 copies has no part of Col to be put in,
   and 1 % of the windows at 20 times the coverage dragged the shared mean and spread so far that the haploid windows were called `Dup`
   (below).
3. **First parameters.** Hap mean: the haploid coverage. The variance of Hap is `v` times its mean, `v` being the variance of the windows
   within 30 % of the haploid coverage divided by that coverage (1.2 when fewer than 10 windows are so near). Err: mean a tenth of the
   haploid coverage, variance `v` times that. The parts of Col have weights in proportion to 1, 1/2, 1/3, ... Each state stays where it
   is with probability 0.99 (Hap) or 0.9, and goes to each other state alike (the rows are then scaled by 1 minus the end probability). A contig starts in each state with probability 0.25 and ends
   after a window with probability 0.0001: both fixed.
4. **The model.** Every window's emission is Gaussian. Dup has mean `mu / 2`, Hap `mu`, and the parts of Col `2 mu`, `3 mu`, ... `(N+1) mu`
   with their weights. The variance of each of those is `v` times its mean, one `v` for all, so Dup's variance is half Hap's and Col's are
   whole multiples, as the document of the negative binomial mixture says of its components. Err has a mean and a variance of its own.
5. **Baum-Welch.** Each iteration passes forward and backward over the windows of every contig (in log space, contigs side by side on all
   cores, their sums added in the order of the contigs, so that the answer does not depend on the number of cores), and then updates:
   `mu` is the positive root of `a mu^2 + n v mu - b = 0`, where `n` is the expected number of windows in the tied states, `a` the sum over
   them of (multiple of the haploid mean) x (expected windows) and `b` the sum of (expected squares of the observations) / multiple; then `v`
   is the variance of the observations about the new means, in units of the mean. Err's mean and variance are its weighted moments, with the
   mean held to a quarter of `mu` at most. The weights of Col and the rows of the transitions are the expected shares, none below
   0.000001, the rows summing to 1 minus the end probability. A state with fewer than 0.001 windows in the sums keeps what it had. It stops when no parameter (the
   means, `v`, the weights and every transition) has changed by `--tolerance` or more, or after `--iterations`; the line on stderr says which.
6. **The calls.** Viterbi on the same model, in log space; of equal paths the one with the lower state number (Err, Dup, Hap, Col) wins.
7. **Minimum block lengths.** The windows of one state in a row are a block, in bases from the start of its first window to the end of its
   last. A block of `Err`, `Dup` or `Col` shorter than its `--min-block-len` becomes `Hap`; blocks are judged as the path left them, so
   one that has turned `Hap` does not make a neighbour longer. Neighbouring `Hap` blocks are then one run in the BED. The stderr line
   says how many bases were changed.

## What is this program's own choice

The five documents say what the four states are, that Dup is half of Hap and Col a mixture at whole multiples, that the parameters are
fitted by EM with the window mean as the observation, the options and their defaults of the documents (the presets, 100 iterations, 0.001),
and the shapes of the files. Everything else is chosen here, and so may differ from HMM-Flagger:

* that the **variances are tied** like the means (`v` times the mean). The document of the negative binomial mixture says so of its
  components and its example emission table for the HMM has variances 1.2 times the means; the five documents do not say what the HMM does.
  The documents' dependency factors between neighbouring windows are not built.
* the **Gaussian** emission only. The documents give the default model as `trunc_exp_gaussian` (a truncated exponential for the low
  states): not built; neither is the negative binomial.
* Err's mean cap (a quarter of `mu`) and the floors: a spread of 1 % of `mu` at least, 0.000001 for a probability or weight.
* the **fitting itself**: the update in step 5 (the likelihood is not shown to rise under the cap and the floors; it did in the run of
  27,500 bases that tests it, never falling by more than rounding), the stopping rule on the raw parameters, no random start (the
  documents show a random deviation of the first parameters).
* the **limit on the window means** at `N + 2` times the haploid coverage (step 2): a stretch collapsed 20 times is called `Col`, and
  how many copies it has is not said;
* the **estimate of the haploid coverage** and the first parameters (steps 2 and 3); the fixed start and end probabilities (the documents'
  example tables use 0.25 and 0.0001).
* **each contig is one chain**: the documents run chunks of a contig in separate threads and merge them; here a contig runs on one core,
  a genome of one long contig on one core.
* secondary alignments left out, and an unsorted alignment file refused (above); **bases in no run of a `.cov` taken as coverage 0**
  (said on stderr), where the documents' own commands that leave regions out give such files for bases that are not to be fitted.
* the window rule, with the last window taking what is left over; the exact RGB numbers; the format of numbers.

## How it was measured

All numbers are from tests that are kept (`src/seq/flagger/tests/`), on coverage made by the tests' own generator, on a development build.

**Coverage made by the model itself** (`recovery.rs`): three contigs, one window to a base, haploid mean 30, Err mean 3, Dup 15, `Col` at
2 and 3 times 30; blocks of 300 to 3000 bases (21,000 and 6,000 bases) and a third contig of 500 bases with no coverage, 27,500 bases in all.
Each base's coverage is a Gaussian draw rounded to a whole number. The state called for each base against the state that made it:

| Noise | Bases called as made | Err | Dup | Hap | Col | Fitted Hap mean (30) | Fitted `v` | Haploid coverage estimated before the fit (30) |
|---|---|---|---|---|---|---|---|---|
| variance 1.2 x mean (the model's own) | 99.99 % | 100 % | 100 % | 99.99 % | 100 % | 30.048 | 1.202 (1.2) | 30.32 |
| variance m + m^2/12 (3.5 x mean at Hap: more spread than the model has) | 99.97 % | 100 % | 99.94 % | 99.98 % | 99.89 % | 29.902 | 3.467 | 28.62 |

The columns Err to Col are the share of the bases of that state that were called so. The variance of the second noise is 3.5 times the
mean at Hap, 2.25 at Dup and 6 at the part of Col at 60, so one `v` cannot be right for all. Starting the fit from 24 or from 36 instead of the
estimated 30 gave 99.99 % in both and a Hap mean of 30.048 and 30.049. **These tracks are the easy case**: made by the same model, with
long blocks and well separated states. The `.cov` is read back with one window to a base.

**Short blocks at a low coverage** (`recovery.rs`): haploid mean 10 (Dup 5 and Hap 10 are 1.5 spreads apart, Err 1), blocks of 6 to
40 windows (`Err` 6, `Dup` 12 and 20, `Col` 8 at twice the mean), two contigs of 7,240 and 4,525 bases, variance 1.2 times the mean. Called as
made: **97.32 %** of the 11,765 bases; of the bases of each state, Err 98.72 %, Dup 94.33 %, Hap 98.11 %, Col 95.00 %; fitted Hap mean
10.018 (10), `v` 1.161 (1.2).

**A limit of the one Gaussian for Err** (`recovery.rs`): the same two contigs and one more of 500 bases that no read touches. Its windows are
all 0, so Err's fitted mean goes to 0.0000 and its variance to the floor (0.0099), a spike at 0; the Err blocks of mean 1 are then not
Err: of the 11,765 bases of the first two contigs **94.14 %** are called as made, and of the Err bases **32.31 %** (against 98.72 %
without the empty contig). The documents' default model uses a truncated exponential for the low states, which is not built here. On
real data, windows of coverage 0 together with windows of coverage 1 to 5 are likely to behave so; the number says nothing of real data.

**From a made-up assembly to the calls** (`whole.rs`): a truth of 50,000 bases of random sequence in which a stretch `c` of 6,000 is
present twice (the second copy differs from it at one base in 100). The assembly has `c` once (collapsed), a stretch `d` of 6,000 that is
in the truth once but twice in the assembly (false duplication; each copy differs from the truth at one base in 80, the copies at
places of their own, interleaved), and a stretch of 6,000 that is not in the truth (wrong); 56,000 bases in two contigs. 2,000 reads of 1,000
bases (40 times the truth), from both strands, with substitutions, insertions and deletions at 0.3 % each, mapped by this program's mapper;
windows of 250 bases. 2,064 alignments were counted and 254 secondary ones left out. Of the windows well inside each region (at
least one read length from its ends) the share called as planted: the four unique stretches 100 % `Hap`, the collapsed stretch 100 %
`Col`, the wrong region 100 % `Err`, and the two copies of the false duplication **81.2 % and 87.5 %** `Dup` (the rest `Hap`: the reads that the
mapper splits between two copies do not split evenly, window by window). The fit started from a haploid coverage of 39.84 (estimated),
converged in 15 iterations to a Hap mean of 38.88 (the reads were 40 times the truth; a read starts at least a read length from the end of
the truth, so the coverage is a little lower toward the ends) and `v` of 1.121, and said `Err 10.71 %, Dup 19.20 %, Hap 59.38 %, Col 10.71 %`.
The bounds the test asserts are 90 % for the first kinds and 75 % for the copies.

**Secondary alignments** (`whole.rs`): the same run with `--count-secondary` calls both copies of the false duplication **`Hap` in
100 % of their inner windows and `Dup` in 0 %**: each read is on both copies, so each looks haploid (the fit: Hap mean 40.59, and `Dup`
4.91 % of all the bases).

**Placing reads on near-identical copies** (two scratch runs that are not kept): the mapper breaks a tie between equal chains by the
order of the targets. With the two copies of `d` **exactly alike**, every read went to the first: 100 % of its inner windows `Hap`, and the
second copy has no coverage, 100 % `Err`; no false duplication is to be seen. With the copies differing at **random** places the reads
follow whichever copy a stretch agrees with: whole stretches of 1 to 3 kb went to one copy (12, 3 and 7 a base over three kilobases of
one copy where the other had 44, 42 and 33). The test therefore has the copies differ at **interleaved** places (every 80th base from 10
for one, from 50 for the other), so that each read is as near to either. That is a choice made to get a test that shows what the
command is for; real near-identical copies are split by a mapper in its own way, and the shares above say nothing about them. A
false duplication of identical copies is not to be seen in the alignments of this mapper.

**Windows far above Col** (`recovery.rs`): 100 times over, 2,000 haploid windows (mean 30, variance 1.2 times it) then 20 windows at 20
times the haploid coverage (600; Col's highest part is 150): 1 % of the windows, 202,000 in all (the same as the test, from a scratch
generator). Before the limit on the means (step 2) the fit went to a Hap mean of 65.4 and `v` of 3.6, and 99.0 % of the bases (the haploid
ones) were called `Dup`, 0.0 % `Hap`, 0.99 % `Col`. With it: Hap mean 30.28 and `v` 1.23, every window called as made (the test
asserts a Hap mean within 5 % of 30, `v` under 2, at least 99 % of the haploid windows `Hap` and 90 % of the collapsed ones `Col`).
By hand (not kept as a test), on a track of 20,000 windows at 30 in which 1.1 % and 2 % of the windows are at about 3,000 (100 times): the
haploid coverage to start from was 29.06 (18.14 before the second histogram of step 2) and `Col` was called for 1.08 % and 2.02 % of the
bases, `Hap` for 98.9 % and 98.0 %.

**Where the fit can go wrong without an error** (tried by hand with the command, not kept as tests): the states are found by their means
alone, so a start that is far from the haploid coverage can end in a fit that has the same likelihood or a higher one with the labels
shifted (`--expected-coverage 15` on a track of 30 gave a fit with Hap at 15 and what is truly haploid called `Col`), and a handful of
windows, or one, cannot fix the parts of a model: a lone window of 7 with `--expected-coverage 30` is called `Dup`, with exit 0 and no
warning. Check the `Hap` mean in the line on stderr against what the reads should give.

## What is not done

* The **dependency factors** (alpha) between a window and the one before it; the presets' alpha tables.
* The **truncated exponential** and **negative binomial** emission models: only Gaussian is built, so a fit is not what the documents'
  default model gives.
* The **high-MAPQ ratio constraints** (`maxHighMapqRatio`, `minHighMapqRatio`): no mapping quality enters at all.
* **Coverage-bias annotations** and the projection of the calls onto them (`bam2cov --runBiasDetection`, annotations JSON, satellite
  repeat arrays), and the by-annotation and by-event-size rows of the summary.
* The **conservative BED** (`final_flagger_prediction.conservative.bed`: some `Col` and `Dup` calls made `Hap` by a filter that uses the
  alignment of the assembly to itself), and **Secphase**, which the documents recommend running before the coverage is made, to phase
  the reads whose alignments have a low mapping quality. Here the alignments are counted as they are.
* **Regions with parameters of their own** (the `Values_Region_N` columns beyond 0 and the region index of the transitions).
* **Chunks** of a contig run on separate threads; `--threads` does nothing.
* The **random start** (`--initialRandomDev`).
* No `benchmarking` summaries, no `prediction_summary_initial` files, no WDL workflows, and no `depth2cov` or `samtools depth` input: the
  `.cov` file is read, not the depth table. An unsorted alignment file is refused. Not a pipeline step, no page in the app.

## What was not compared, and not tested

* **Never run beside HMM-Flagger, and never on real reads or a real assembly.** Nothing here says its calls agree with HMM-Flagger's or
  that any number in its paper can be had. The agreement above is of the calls with the coverage the tests made, not with a truth that
  anyone else knows.
* The tests: the `.cov` parser and writer (the documents' example by hand, window sums, gaps, tabs, byte order mark, 14 kinds of malformed line, gzip, a
  cut gzip), the alignment counts against a hand-made SAM and the same as BAM, the forward pass against values worked out outside the program, the
  updates against moments worked out by hand, the BED and the tables letter by letter, the command line (30 wrong argument lists, exit codes,
  the guard that no input is written over (the assembly and each reads file included, the folder of the answer and of `--write-cov` found
  out before the work, a read-only folder), an output that is a folder, determinism for 40 contigs), the counting rules of the alignments
  (`M`, `=`, `X` count, `D` and `N` move on without covering, duplicates and failed reads count, a target of more than 2^31 - 1 bases is
  refused), the tie of Viterbi, and the recovery runs on simulated tracks and the made-up assembly above.
* Speed and memory of a large genome, a release build, Windows and the web build, and the GPU are **not tried**; the code uses neither.
  From the code: the fitting holds about 100 bytes for each window of each contig that is being worked on, and contigs are worked on side by
  side, so a `--window-len` far below the presets on a large genome can take all the memory. No limit is set, and none was measured.
