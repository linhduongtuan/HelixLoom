# Closing the gaps of scaffolds with long reads, after TGS-GapCloser

`helixloom gapclose` takes scaffolds that have runs of `N` and long reads (nanopore or PacBio) of the same sample, and replaces a run by the
bases of a read that goes across it. It is plan 2.13 of `docs/ROADMAP.md`.

```
helixloom gapclose --scaff scaffolds.fa --reads ont.fastq --output closed
helixloom gapclose --scaff scaffolds.fa --reads hifi_1.fastq --reads hifi_2.fastq --tgstype pb --correct --output closed
```

It writes `closed.scaff_seq` (FASTA, the scaffolds after the gaps are filled, in the order and with the names of the input) and
`closed.gap_fill_details`, and a line of counts to the standard error. The details file has, under a `>name` line for each scaffold, one line
for each of its segments, positions from 1 on the **output** sequence:

```
1	5000	S	1	5000        from the input: the positions it had there
5001	5600	F               filled from a read
5601	12000	S	5601	12000
```

and `N` for a gap that was left. The scaffolds are FASTA, the reads FASTA or FASTQ, each packed with gzip or not, and **both are held in memory**. In a
pipeline file it is the step `gapclose` (`docs/PIPELINES.md`).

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

### How it differs from the program it follows

* **Correction is off unless asked** (`--correct`). TGS-GapCloser corrects by default (with Racon or Pilon, which are installed programs) and has
  `--ne` to turn that off; `--ne`, `--racon` and `--pilon` are **not options here** and are refused.
* The aligner is this program's, not minimap2, and no short reads are used to correct.
* `--thread` is not an option: all the cores are used.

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

## Not done, and not known

* **Never run on real scaffolds or reads, and never compared with TGS-GapCloser.** Random sequences have no repeats: nothing above says what
  happens at a gap that is a repeat, which is what gaps usually are. A read that bridges a repeat copy elsewhere can fill the wrong bases.
* The mapper does not extend an alignment past its last anchor, so the join of a read with a scaftig can be a few bases off where the read's
  errors are near the end of the flank.
* No short-read polishing inside this command (TGS-GapCloser's `--ngs` with Pilon, `--racon`, `--ne`). The closed scaffolds can be polished
  after, with the long reads by `helixloom polish` or with short reads by `helixloom polypolish run closed.fasta -1 R1 -2 R2`
  (`docs/POLYPOLISH.md`); that polishes the whole scaffolds and not only the filled gaps, and a change that is an insertion or a deletion moves the
  coordinates of the details file, which are not corrected. No output of the reads that were used; large genomes were not tried (the paper's subject): all reads are
  held in memory.
