# Filtering long reads by length and quality, after Filtlong

`helixloom filtlong` keeps the best of a set of long reads (Nanopore, PacBio): it drops reads that are too short, too long or of too low a
quality, and, if asked, keeps only the best up to an amount of bases. It is the first stage of plan 2.12 in `docs/ROADMAP.md`. The program has
another selection of long reads (the `filter` step of the pipelines, from the multiplex-MinION paper: drop what is under a length, then the worst
window); this one is Filtlong's, with a score, a reference and cutting of reads.

```
helixloom filtlong --min_length 1kb --keep_percent 90 --target_bases 500m reads.fastq > filtered.fastq
helixloom filtlong -a assembly.fasta --trim --split 500 reads.fastq > cut.fastq
zcat reads.fastq.gz | helixloom filtlong -1 short_1.fastq -2 short_2.fastq -p 90 - | gzip > filtered.fastq.gz
```

`READS` is a FASTQ file (or `-` for the standard input); what is kept goes to the standard output, **in the order of the input** (not by score),
and a line about what was done to the standard error. A file is read twice and not held, so a set of gigabases needs only a few numbers for
each read. The standard input is **copied to a temporary file** first (and removed at the end), since it too is read twice; a pipe or a
process substitution given as READS is refused for that reason. Compressed input is refused with the way round it: reads through the standard
input (`zcat … | helixloom filtlong … -`), and a reference, which is read once, as `-a <(zcat assembly.fa.gz)`. An option may be written
`--option=value`, and `--` ends the options.

| Option | Meaning | Default |
|---|---|---|
| `-t`, `--target_bases N` | keep the best reads up to this many bases (a size: `500000000`, `500m`, `0.5g`) | |
| `-p`, `--keep_percent P` | throw out the worst reads, so long as no more than the rest of P percent of the bases that pass the thresholds go (above 0, at most 100) | |
| `-l`, `--min_length N` / `-L`, `--max_length N` | drop reads shorter / longer than this | |
| `-q`, `--min_mean_q Q` | drop reads of a lower mean quality (0 to 100, not Phred) | |
| `--min_window_q Q` | drop reads of a lower window quality (0 to 100) | |
| `-a`, `--assembly FILE` | judge reads by a reference assembly (FASTA) instead of by their Phred scores | |
| `-1`, `--short_1 FILE`, `-2`, `--short_2 FILE` | judge reads by short reads (FASTQ or FASTA; a 16-mer must be seen 3 times) | |
| `--trim` | cut off the bases at each end that the reference does not support | |
| `--split N` | cut out stretches of N or more bases that the reference does not support (a size) | |
| `--length_weight W`, `--mean_q_weight W`, `--window_q_weight W` | how much each counts in the score | 1, 1, 1 |
| `--window_size N` | the window of the window quality | 250 |
| `--verbose` | a line a piece to the standard error: id, range, length, mean quality, window quality, score, what became of it | |

Nothing is dropped unless asked: the README gives no defaults for the thresholds.

## Where it comes from, and the licence

Filtlong is under the **GPL, version 3**, and HelixLoom is MIT, so **none of its source was read or copied**. This follows its README (its
manual), which was read in full. The README gives the **steps and some numbers, but not the formulas** of the scores (the equation is a
picture, and the length score a graph), nor several details (the defaults of the thresholds, how often a short-read 16-mer must be seen, whether
the other strand counts, ties). Those are **this program's own choices**, named below. **Filtlong was not run**, so nothing says it would keep the
same reads, and its speed and results are not claimed.

## What it does

1. **Quality of a read**, 0 to 100, the percentage of its bases that are right. By Phred scores a base of quality Q is right with the probability
   1 − 10^(−Q/10), so a read all of Q10 has the quality 90 (the README's example). With a reference, a base is 100 when it lies in a 16-mer of the
   reference and 0 when not. The **mean** quality is the mean over the read; the **window** quality is the lowest mean of any window of
   `--window_size` bases (a read no longer than the window has the window quality of its mean).
2. **Cutting** (`--trim`, `--split`; they need a reference). A stretch of bases that no 16-mer of the reference covers is **bad** when `--trim` is on
   and it touches an end of the read, or when it is `--split` bases or more. What lies between the bad stretches are **pieces**, which replace the
   read; a piece is named `ID_START-END` (from 1, both ends in) with the rest of the header after it, and a piece that is the whole read keeps
   its name. A read that nothing supports is trimmed away.
3. **Thresholds**: a piece that is too short, too long, or of too low a mean or window quality is dropped. They are judged on the **pieces**, not on
   the read they came from: the README's own example has a parent read with a window quality of 0 that gives good pieces.
4. **Score** of each piece that passed, 0 to 100 (below), and **selection**: with `--target_bases` and/or `--keep_percent`, the pieces are ranked
   best first (of equal scores the higher mean quality, then the longer, then the one earlier in the input: many can score 0), and whole
   pieces are kept or dropped:
   * `--target_bases`: the best are kept so long as the bases kept stay within the target; the first piece that would take them past it ends the
     keeping (a worse, smaller piece after it is not taken instead). A target smaller than the best piece therefore keeps nothing.
   * `--keep_percent P`: the worst are thrown out so long as what is thrown out is no more than the rest of P percent of the bases of the pieces
     that passed the thresholds. So `-p 90` never throws out more than 10 % (and may throw out less when the worst piece is large), and a single
     read is kept whatever the percentage. (The README says `--keep_percent 90` "throws out the worst 10 %" of the bases; it does not say what
     happens when no whole read makes up that share.)
   * with both, the smaller number of pieces.
5. What is kept is written in the order of the input; FASTQ reads come out as FASTQ, and (with a reference) FASTA reads as FASTA.

### The score: what the README says, and what is this program's

| Part | README | Here |
|---|---|---|
| length score | longer is better; 5 kbp scores 50; tends to 100 | `100 · L / (L + 5000)` |
| mean quality score | the mean quality as a z-score scaled to 0–100; worst read 0, best 100 | the mean quality scaled so that the worst piece scored gets 0 and the best 100 (a z-score is a straight-line change of the mean, so this is the same); all equal: 100 |
| window quality score | the mean quality score scaled by window quality over mean quality (90 → 60; half the window → 30) | the mean quality score times min(1, window / mean) |
| final score | a weighted geometric mean of the length score and the mean quality score, scaled down by the ratio of window to mean quality, adjusted by `window_q_weight` (the equation is a picture) | `Ls^(wl/(wl+wm)) · Ms^(wm/(wl+wm)) · min(1, window/mean)^ww` |

A consequence of the two together: **the piece of the lowest mean quality in the set gets a mean quality score of 0 and so a final score of 0**,
whatever its length (unless `--mean_q_weight` is 0). With a million reads this touches one; with two, one of them. A piece whose window
quality is 0 also scores 0 (with `--window_q_weight` above 0): that is what the README's factor says, and in reference mode, with no `--split`,
any read with a stretch of `--window_size` or more bases that the reference does not cover is one. Such pieces are ranked among themselves
by mean quality, then length.

The qualities are held as whole numbers of a billionth of a point and summed exactly, so a read of one Phred score has exactly that
quality as its mean and its window (Q30 is 99.9), and a read at a threshold is not lost to the rounding of a sum.

### The reference

`-a` takes every 16-mer of the assembly; `-1` (and `-2`) take the 16-mers of short reads that were seen at least **3** times (the README says "a few
times" and not how many). **Both strands count** (a 16-mer and its reverse complement are one; the README does not say). A letter that is not
A, C, G, T (or U) breaks a 16-mer. With a reference the Phred scores of the reads are not used. The 16-mers of short reads are counted in memory
for every one seen, the ones that sequencing errors make included, at **ten to twenty bytes each, and more while the table grows**: a short-read
set of tens of gigabases would need tens of gigabytes (an assembly needs about as much per base of it, for both strands as one). Only the
reference is held; the reads are not.

## What was measured

By the tests (93 in `src/seq/filtlong/` and 6 that run the program in `tests/filtlong.rs`): sizes and their refusals; FASTQ and FASTA reading, with its faults; the 16-mers on either
strand; the mean and window quality (the README's Q10 → 90); the score at the README's points (5 kbp → 50, 90 → 60, half the window → 30);
each threshold at its limit; the target and the percentage, with ties and the stricter of the two; the weights deciding between a long read and a
good one; trim and split on hand-made reads and on reads cut out of an assembly on either strand; the README's case of a parent read with a window
quality of 0; the command line with every option.

In a throwaway sweep (not kept in the tests): 3,000 reads cut from a random genome of 300 kb, 1 to 40 kb long, with 3, 6, 10 or 15 % errors
(the Phred score of each read set from its rate, give or take 2), 15 % of them with 1,500 bases of another sequence in the middle:

| Run | Pieces kept | Bases kept | N50 | Mean error of the bases kept |
|---|---|---|---|---|
| all reads | 3,000 | 34.0 Mb | 17,546 | 8.4 % |
| `-p 50` | 937 | 17.0 Mb | 21,225 | 5.5 % |
| `-p 50 --length_weight 10` | 714 | 17.0 Mb | 24,571 | 7.5 % |
| `-p 50 --mean_q_weight 10` | 1,411 | 17.0 Mb | 18,461 | 5.0 % |
| `-a genome -p 50` | 1,576 | 17.0 Mb | 16,534 | 5.1 % (no read with other bases kept) |
| `-a genome --trim --split 500` | 3,423 | 33.2 Mb | 15,718 | 8.3 % (the 401 reads with other bases each cut in two) |
| `-a genome --trim --split 500 -p 50` | 1,644 | 16.6 Mb | 15,488 | 4.5 % |

Half the bases, chosen by the score, have two thirds of the mean error of all of them and a longer N50; the weights move that one way or the
other; and with the genome as the reference, the other bases are cut out or the read is not kept. A window weight of 0 changed nothing, since
these reads have one quality along them (their window quality is their mean). These are simulated reads of one random genome, one run each.

## Not done, and not known

* **Never run on real reads**, never compared with Filtlong. The README's example runs (a 1.3 Gbp MinION set; length and identity N50) were not
  repeated, and the scores are this program's reading of it.
* A reference judges a base 100 or 0, so reads of 85 to 90 % identity have a low mean quality by it, and a stretch of 500 or more bases with no
  intact 16-mer is rare in them but real for a chimeric read (the sweep above cut every read with 1,500 other bases, each in two).
* FASTQ records must be four lines; Phred+33 only; a header is kept as it is (with `_START-END` after its first word for a piece). What is
  written has the same header, bases and qualities as the input, but the `+` line is bare, line ends are `\n` and a FASTA sequence is one
  line. A read with no bases is not written. A UTF-8 byte order mark at the head of a file is passed over. No paired reads, no compressed
  input (see above), no BAM.
* The input must not change while it runs (it is read twice; a change in the length of a read is found and stops the run, a change that
  keeps the lengths is not).
* `--verbose` prints no per-base information and `--version` prints HelixLoom's version, not Filtlong's.
* It is not yet a pipeline step.

## Deliberate breakages

The code was broken on purpose in 142 places (every constant, comparison, sort key and branch of the options, the first pass, the choice, the
scores, the qualities, the cutting, the 16-mers, the sizes, the reading of FASTA and FASTQ, the command line and the program's own entry) and
**135 were caught**; 7 of them only after tests were added (the exact ends of the ranges of 0 to 100, a window quality at its threshold, the
window size one past a bad stretch, the small amount that a percentage with a decimal needs so as not to lose a base, a half byte order mark,
a half gzip mark, and a line of spaces between FASTQ records). **Three cannot be seen**: a fallback for machines whose `usize` is 32 bits, a
window as long as the read (the same number either way), and the choice of the smaller or the larger of a 16-mer and its reverse
complement (either serves, if it is always the same). **Four were lines that did nothing** and were removed (a second point in a size, which the
float parser refuses; a bare point; a skipping of blank lines that cannot be reached; a flush that dropping the writer does).

Three independent readings of the first version (method and design, robustness, command line and tests) found no fault in the scoring and
some thirty smaller ones (several reported by more than one reader), all dealt with: a percentage that kept nothing of a small set (the rule for `--keep_percent` was changed to the one
above), a standard input held whole in memory (now copied to a file), a pipe given as READS (refused, since it is read twice), a reference read
before the reads were looked at, advice for compressed files that did not fit a reference, the sums of quality kept as floats (now whole numbers,
so a read at a threshold is not lost), ties between the many pieces that score 0, two huge weights adding up to infinity, a file changed
between the two passes, a closed standard error or a reader that stops early, a byte order mark, the name of a piece for a header that begins
with a space, and tests that could not fail or were not pinned. Two checks were made by an independent plain model: the keeping against loops
with whole-number sums, and the cutting against a base-by-base reading.
