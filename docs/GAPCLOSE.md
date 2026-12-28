# Closing the gaps of scaffolds with long reads, after TGS-GapCloser

`helixloom gapclose` takes scaffolds that have runs of `N` and long reads (nanopore or PacBio) of the same sample, and replaces a run by the
bases of a read that goes across it. It is plan 2.13 of `docs/ROADMAP.md`.

```
helixloom gapclose --scaff scaffolds.fa --reads ont.fastq --output closed
helixloom gapclose --scaff scaffolds.fa --reads hifi_1.fastq --reads hifi_2.fastq --tgstype pb --correct --output closed
helixloom gapclose --scaff scaffolds.fa --reads ont.fastq --ngs_1 short_1.fastq.gz --ngs_2 short_2.fastq.gz --output closed
```

It writes `closed.scaff_seq` (FASTA, the scaffolds after the gaps are filled, in the order and with the names of the input) and
`closed.gap_fill_details`, and a line of counts to the standard error (with `--ngs`, also a line about the polishing, and a warning if the
short reads look wrong). The details file has, under a `>name` line for each scaffold, one line
for each of its segments, positions from 1 on the **output** sequence:

```
1	5000	S	1	5000        from the input: the positions it had there
5001	5600	F               filled from a read
5601	12000	S	5601	12000
```

and `N` for a gap that was left. The scaffolds are FASTA, the reads FASTA or FASTQ, each packed with gzip or not, and **both are held in memory**. In a
pipeline file it is the step `gapclose` (`docs/PIPELINES.md`), which **has no short-read option**: `--ngs` is on the command line only.

## Where it comes from, and the licence

TGS-GapCloser is under the **GPL, version 3**, and HelixLoom is MIT, so **none of its source was read or copied**. What was used is its paper
(Xu et al., *GigaScience* 2020, 9(9):giaa094, "TGS-GapCloser: A fast and accurate gap closer for large genomes with low coverage of error-prone
long reads") and its README (its manual). The two give the steps, one formula, the option names and the form of the output; they do **not** say
which alignments make a candidate, how a candidate that shortens a gap is judged, or what `--max_nread` and `--g_check` do. Those are **this
program's own choices**, named below. **TGS-GapCloser was not run**: nothing says the two close the same gaps with the same bases, and none of
its accuracy or speed is claimed.

## What it does

1. **Gaps.** A scaffold is split at its runs of `N` or `n` (at least `--min_gap` of them, default 1) into scaftigs. Only a run with a scaftig on
   both sides is a gap that can be closed: a run at an end of a scaffold stays. The **flanks** of a gap are the last 2,000 bases of the scaftig
   on its left and the first 2,000 of the one on its right (`--flank`; the whole scaftig when shorter).
2. **Candidates.** Every read is aligned to every flank with this program's mapper (`seq::minimap`, base-level alignments, k 15 for `ont` and 19
   for `pb`). A read is a candidate for a gap when it is aligned to **both** flanks on **one strand**, each alignment with at least `--min_idy`
   identity (0.3 ont, 0.2 pb) and `--min_match` matching bases (300, 200), each leaving at most 500 bases of the scaftig's end unaligned (the
   rest is taken to lie along the diagonal of the alignment), and the read reaching the end of one scaftig and the start of the other. A read
   gives at most one candidate for a gap: the better strand.
   * **A repeat that both ends hold must not pass for a bridge.** A read is refused when it and the flank both go on for more than 500 bases
     past the **far** end of an alignment (the end away from the gap), or when one of the two alignments does not cover `--min_match` bases of
     the read of its own beyond what the other covers. A read that ends not far past a copy of a repeat can still be taken in.
3. **Score.** The paper's `QS = a·ln(A_left) + b·ln(I_left) + a·ln(A_right) + b·ln(I_right)`, with `A` the columns of the alignment to a flank
   and `I` its identity, `a = 1` and `b = 6` (`--qs_a`, `--qs_b`). The best `--max_candidate` (10) of each gap are kept; of equal scores the read
   earlier in the input.
4. **Correction** (`--correct`, off). The candidates of a gap, when there are at least five (the corrector changes a base only where four
   other reads lie over it), are corrected with each other by one round of this program's corrector (`helixloom correct`, `docs/CORRECT.md`),
   aligned to the flanks again and scored again. With fewer, they are used as they are.
5. **Fill.** The best candidate that may be accepted fills the gap: the `N` run is replaced by the read's bases between the two scaftigs, in the
   scaffold's direction.
   * A gap that fewer than `--min_nread` reads bridge is left, and so is one that more than `--max_nread` bridge (**this program's reading** of
     the option: more reads than expected over a place point to a repeat).
   * A candidate that **shortens** the gap (puts fewer bases than the run has `N`) is accepted only when both flanks align with at least 0.6
     identity and twice `--min_match` matching bases; with `--g_check` it is never accepted. (The paper asks for "more stringent criteria" and
     does not give them; the README does not explain `--g_check`.)
   * A candidate that shows the two scaftigs **overlap** closes the gap with nothing in it and cuts the overlap off the end of the left scaftig.
     The length of the overlap is counted on the **scaftigs** (by a base of the read that both alignments cover), so that the read's own
     insertions and deletions do not change it.

| Option | Meaning | Default |
|---|---|---|
| `--scaff FILE`, `--reads FILE`, `--output PREFIX` | the scaffolds, the long reads (give it again for more files), the prefix of the two files written | required |
| `--tgstype ont\|pb` | the kind of read, which sets the two thresholds and the k-mer | `ont` |
| `--min_idy X`, `--min_match N` | the lowest identity (0 to 1) and fewest matching bases of an alignment to a flank | 0.3, 300 (`pb`: 0.2, 200) |
| `--max_candidate N` | the candidates of a gap that are kept | 10 |
| `--min_nread N`, `--max_nread N` | the fewest and most reads that bridge a gap that is closed (`--max_nread -1`: no limit) | 1, -1 |
| `--g_check` | refuse a candidate that shortens the gap | off |
| `--correct` | correct the candidates of a gap with each other first | off |
| `--flank N`, `--min_gap N`, `--qs_a X`, `--qs_b X` | the flank, the shortest run of `N` that is a gap, the weights of the score | 2000, 1, 1, 6 |
| `--ngs FILE` | short reads in no pair (FASTA or FASTQ, packed or not) that polish the filled bases afterwards; give it again for more files | none |
| `--ngs_1 FILE`, `--ngs_2 FILE` | short reads in pairs: the first and the second reads (both are needed); the insert size is then checked | none |
| `--p_round N` | the most rounds of polishing with the short reads; a round that changes nothing ends them | 3 |

## Polishing the filled bases with short reads (`--ngs`)

The long reads' errors stay in what they fill. With `--ngs` (or `--ngs_1` and `--ngs_2`) the gaps are closed as above and **then** the short reads
polish the filled bases, by this program's own `helixloom polypolish` (`docs/POLYPOLISH.md`): the reads are aligned to every place of the
closed scaffolds, the pairs are filtered by insert size, and a base is changed only where the reads leave no doubt (Polypolish's defaults:
`-d 5 -m 10 -i 0.2 -v 0.5`, not options here).

* **Only a change inside a filled stretch is made.** The scaftigs are the input's and stay what it had, even where the short reads vote for
  another base; a gap that was left stays `N`. The whole scaffolds are still the reference the reads are aligned to, so that a read that
  spans the join of a fill with its scaftig votes on both sides of it, and a read of a repeat elsewhere is not forced into a fill.
* **The details file stays true.** A change that is an insertion or a deletion moves every base after it, so each segment of
  `gap_fill_details` is moved by the changes before it; the `S` rows keep the positions they had in the input, only their positions in the
  output move. A filled stretch whose bases are all deleted is no longer listed, as a fill of no base is not.
* **Rounds.** A round is one pass of the polisher over the scaffolds as the last round left them, and a round that changes nothing ends the
  rounds. `--p_round` is the README's name for the number of Pilon iterations (its default there is 3, and so it is here). More than one
  round matters where the long reads are noisy or the short reads few (the table below); the likely reason, not tested apart, is that a read
  that differs in more than 10 bases (`-m`) from the unpolished fill votes only once the first round has put some of them right.
* The line told at the end counts the changes: `Polished with short reads in N rounds: M changes to the filled bases (…)`; a base that two
  rounds change counts twice. Two things are added when they hold: a warning when fewer than half the reads of the first file have a mate in
  the second, and the line that says that **no insert size could be measured** (then the filter takes no alignment away). With no gap filled
  it says that the short reads were not used.
* **Files.** `--ngs` may be given again for more files of reads in no pair; two files of mates given that way (`--ngs R1.fq --ngs R2.fq`) are
  fine although their reads are named alike, since the names of reads in no pair are not used. `--ngs_1` and `--ngs_2` are given once each: a
  repeat is refused. Short reads are read before the gaps are closed, so a file that cannot be read is told before any work.
* **If the short reads cannot be used** (for example, no read of the first file has a mate in the second, or a read has a character that is not
  a letter), that is found only after the gaps are closed. The closed scaffolds are then **written without polishing** and the command ends with
  an error that says so, so that the long work is not lost.
* **Memory** is about 30 bytes for each base of the scaffolds (the votes), besides the reads and their alignments, which are held whole.

## How it differs from the program it follows

* **Correction is off unless asked** (`--correct`). TGS-GapCloser corrects by default (with Racon or Pilon, which are installed programs) and has
  `--ne` to turn that off; `--ne`, `--racon`, `--pilon`, `--java`, `--samtools`, `--pilon_mem` and `--r_round` name programs that are not called
  here: they are **not options** and are refused, with a message that says what to use.
* **Short reads polish after the fill, not before it.** The README says that with short reads it "polishes raw TGS reads by calling Pilon"
  (and does not say whether the whole scaffolds or only the filled gaps are polished). Here `--ngs` polishes the **filled bases** after the
  gaps are closed, with this program's polypolish (above). So the candidates are scored on the long reads as they are, and it is the fill
  that is polished. The README's `--ngs` takes one file; here it is reads in no pair, and a pair is `--ngs_1` and `--ngs_2`.
* The aligner is this program's, not minimap2.
* `--thread` is not an option: all the cores are used. `--minmap_arg` and `--chunk` are not options.

## What was measured

On 5 December 2026, on made-up sequences of random bases, with a throwaway sweep that is not in the repository: 4 genomes, each 6 scaftigs of
8 kb with 5 gaps of 500 to 1,500 bases written as 100 `N`; reads of 6 to 12 kb with substitutions, insertions and deletions in equal parts, on
both strands. **All 20 gaps were closed** in every case below. The **identity of the filled bases** to what had been there, the mean of the 20:

| Errors in the reads | Coverage | without `--correct` | with `--correct` |
|---|---|---|---|
| about 3 % | 5× | 0.970 | 0.985 |
| | 10× | 0.972 | 0.999 |
| | 20× | 0.970 | 0.998 |
| about 9 % | 5× | 0.919 | 0.949 |
| | 10× | 0.914 | 0.984 |
| | 20× | 0.917 | 0.985 |
| about 15 % | 5× | 0.870 | 0.904 |
| | 10× | 0.868 | 0.946 |
| | 20× | 0.869 | 0.948 |

The lowest single gap was 0.90 without correction at about 9 % errors and 0.85 at about 15 %. **Without correction a filled gap is as wrong as
the read that filled it**: do not take the bases for finished sequence; polish after. At 5× many gaps have fewer than five candidates and are
not corrected.

**`--ngs`, measured on 28 December 2026** with a test that stays in the repository (`cargo test ngs_sweep -- --ignored --nocapture`, ignored
in the usual run). One made-up genome of 15,800 random bases cut into scaftigs of 4,000, 5,000 and 4,500 with two gaps of 800 and 1,500 bases
written as 100 `N`; 60 long reads of 9 to 12 kb on both strands (no `--correct`); short reads in pairs of 100 bases from fragments of 300,
**without errors**. The mean identity of the two filled stretches to the truth:

| Errors in the long reads | Short reads | Before | 1 round | 2 rounds | 3 rounds |
|---|---|---|---|---|---|
| about 3 % | 15× | 0.970 | 0.999 | 0.999 (the second changed nothing) | 0.999 |
| | 60× | 0.970 | 0.999 | 0.999 (the second changed nothing) | 0.999 |
| about 6 % | 15× | 0.941 | 0.984 | 0.995 | 0.999 |
| | 60× | 0.941 | 0.995 | 0.999 | 0.999 |
| about 9 % | 15× | 0.918 | 0.960 | 0.981 | 0.994 |
| | 60× | 0.918 | 0.980 | 0.998 | 0.998 |

The scaffold's length changed by −2 to +12 bases in these runs (the insertions and deletions of the fills put right), and the test of the
details file checks that every segment still lies where it says. One genome and one seed for each cell, not an average; the short reads
had no errors, which real ones have; and random sequence has no repeats, which gaps usually are.

## Not done, and not known

* **Never run on real scaffolds or reads, and never compared with TGS-GapCloser.** Random sequences have no repeats: nothing above says what
  happens at a gap that is a repeat, which is what gaps usually are. A read that bridges a repeat copy elsewhere can fill the wrong bases.
* The mapper does not extend an alignment past its last anchor, so the join of a read with a scaftig can be a few bases off where the read's
  errors are near the end of the flank.
* **`--ngs` was never run on real reads, and never compared with TGS-GapCloser's Pilon step.** It rests on the polypolish port, which has
  the same limits (`docs/POLYPOLISH.md`): the paper's second part was not read, and the aligner's accuracy and speed were not measured.
  A stretch where the long reads and the short reads differ in more than 10 bases of a read's 100 (`-m`) gets little or no polish in a round.
* No Racon polishing with the long reads inside this command (`--racon`, `--r_round`); `helixloom polish` does that on the closed scaffolds. No
  output of the reads that were used; large genomes were not tried (the paper's subject): all reads are held in memory, and with `--ngs` so is
  a vote for each base of the scaffolds.
