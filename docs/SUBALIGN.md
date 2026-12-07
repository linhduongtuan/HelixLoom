# Aligning short reads by seed-and-vote, after Subread

`helixloom subalign` (also `subread-align`) aligns short reads, such as Illumina reads, to a reference and writes SAM. It is the fourth stage of the
plan "Read counting and long-read assembly, after Subread and NECAT" (`docs/ROADMAP.md` 2.10). The program's other mapper (`helixloom map`) is made
for long reads.

```
helixloom subalign -o reads.sam reference.fasta reads.fastq
helixloom count -a genes.gtf reads.sam
```

`REFERENCE` is FASTA; the reads are FASTA or FASTQ files (packed with gzip or not), **each read on its own**: pairs are not understood. Every read gives one
line, in the order of the reads (flag 4 when no place gets the votes). Reference and reads must be letters only (a space or a digit is refused,
naming the sequence), and each reference sequence needs a name of its own and at least one base.

| Option | Meaning | Default |
|---|---|---|
| `-o FILE` | where to write the SAM | the standard output |
| `-n N` | places of a read that 16-base subreads are taken at | 10 |
| `-m N` | the fewest places that must agree (votes) | 3 |
| `-I N` | the longest insertion or deletion, at most 200 | 5 |
| `-f N` | 16 bases that occur more often than this in the reference are not looked up | 24 |

## Where it comes from, and the licence

Subread is under the **GPL, version 3 or later**, and HelixLoom is MIT, so **none of its source was read or copied**. This follows the paper of the
method (Liao, Smyth and Shi, *Nucleic Acids Research* 2013, 41:e108; its open copy PMC3664803). The users' guide was **not** read for this stage, so
the names of the options and their defaults are the paper's or this program's, and may differ from `subread-align`'s. **Subread was not run**, so
nothing says the results are the same, and the paper's speed and accuracy are not claimed.

## What it does

| Step | The paper | Here |
|---|---|---|
| Index | every 16 bases that start at every third base; those that occur more than 24 times are uninformative | the same (`-f`, counted over every start of the reference, not only the indexed ones; a base that is not A, C, G or T breaks a stretch); built in memory for each run |
| Subreads | 10 equally spaced 16-base subreads, taken three times from the first, second and third base | the same (`-n`); in reads under 45 bases fewer places, so that no two are nearer than three bases |
| Vote | each subread, without a mismatch, votes for where the read begins; at least 3 votes | the same (`-m`), on both strands; places within the longest indel (`-I`) of one another on one target are one candidate, each place of the read counting once |
| Choice | the most votes; ties by the bases covered, then the mapping quality or the Hamming distance | the most votes; the candidates with the top votes are aligned (up to 100 of them; of any more only the number is known), and the best **score** wins, then the fewest differences, then the most bases covered by subreads, then the first place (by target, position, strand) |
| Indels | the length of one between two subreads is the shift between them, and the bases between are aligned; near an end a 4-base window with 3 mismatches starts a search for one | **this program's own way**: the whole read is aligned with affine gaps (`-I` bases at most between diagonals) over the diagonals its subreads gave, widened by `-I` at each side. An indel lands where the bases fit best, any number of them are found, and a repeat is left alone unless a gap makes it fit better |
| Ends | not said in the paper's text that was used | a part of an end that does not fit is **soft-clipped** (a clip costs 10 points; beyond the end of a reference sequence it costs nothing), so a tail that is not of the reference (an adapter) is not turned into an indel |
| Score | `MQS = 100 + 100/l (Σ matched (1 − p) − Σ mismatched (1 − p))`, 0 to 200, inserted bases as matched, divided by the number of best places | the same, as the SAM mapping quality (a read of FASTA counts p = 0, clipped bases count nothing), divided by the number of places that are as good |

The alignment scores are the program's own: match +1, mismatch −4, gap opening −6 and −1 for each gap base, clip −10. A read longer than the band
allows (about 8 million cells, so a long read with a wide `-I`) is not aligned, and comes out unmapped.

A read that lies equally well in several places is written **once**, at the first of them, with its score divided by the number of places and that
number in the tag `NH` (so `helixloom count` treats it as a multi-mapping read). Places a few bases apart in a tandem repeat are places of their
own. The tag `NM` is the number of mismatched, inserted and deleted bases. A read that reaches past the start or end of a target is soft-clipped
there. The SAM is written at the end, so the reads, the index and the SAM are all in memory: it is for millions of reads, not a whole sequencing run.

## What was measured

By the tests (58, all in `src/seq/subalign/`): each step on made-up references with known answers; 2,000 reads with 0.5 % and 2 % errors mapped to
where they came from; reads with indels and substitutions whose CIGAR must add up and agree with the reference; the cases an independent reading
found to fail in the first version (an exact read across a run of A or a repeat of CA must have no gap; one more unit in a repeat is one gap; an
insertion and later a deletion are both found; a tail that is not of the reference is clipped; a copy that needs gaps does not win over an exact one
because it covers more; 22 exact copies give `NH` 22; places in a tandem repeat are each a place; a read of 18,000 bases with a deletion; a read
that begins in a run of one base; `-I 40` on a reference that repeats a 18-base unit).

In a throwaway sweep (not kept in the tests; a random genome of 1 million bases, 6,000 reads, half on each strand, 0.5 % substitutions and 0.05 %
insertions and deletions unless said, the test build on a busy Mac):

| Reads | Placed | Placed where they came from |
|---|---|---|
| 100 bases, 0.5 % substitutions, 0.05 % indels | 99.97 % | 99.97 % (every read with MAPQ over 100 right) |
| 100 bases, 1 % and 0.1 % | 99.92 % | 99.92 % |
| 100 bases, 2 % and 0.2 % | 98.90 % | 98.90 % |
| 100 bases, 5 % and 0.5 % | 74.08 % | 73.97 % (7 of the 4,445 with MAPQ of 100 or more were wrong) |
| 36 bases, 0.5 % and 0.05 % | 94.13 % | 94.13 % |
| 50 bases | 99.38 % | 99.38 % |
| 150 bases | 100 % | 100 % |
| 250 bases | 100 % | 100 % |

One in five reads at 1 % substitutions carried a gap in its CIGAR (1,057 of 6,000), about what the indels put in. The 6,000 reads took 1.1 to 1.5
seconds in the test build on a busy Mac.

A genome of 1 million bases in which 100 or 300 stretches of 2,000 bases were copied elsewhere with 1 % differences (or 100 with 0.3 %): of reads
that came out with `NH` 1, **0.6 %, 1.8 % and 1.2 %** were not where they came from (31 of 5,353, 86 of 4,704 and 58 of 4,845); the rest, 11 %, 22 %
and 19 % of the reads, were tied between places (`NH` above 1) and are written at the first, which is no better than a guess between the copies, as
it says in the tag. (A MAPQ of 100 is a two-way tie of a perfect read, so a cut-off of "100 or more" lets such reads in: use over 100.) Each figure comes from
one random genome and one set of reads.

## Not done, and not known

* **Never run on real reads**, never compared with Subread, BWA or Bowtie.
* **Reads with many errors are lost**: a subread must match exactly, so at 5 % substitutions a quarter of 100-base reads got no 3 votes (the program's
  long-read mapper places more of them).
* **Short reads are lost more**: a read needs 3 places that agree, and a read of under 24 bases has fewer than 3, so none is placed; at 36 bases
  94 % were placed in the sweep, at 50 bases 99.4 %.
* **An indel near an end** is found only when the bases beyond it fit the other side better than a clip costs, so a short stretch (a few bases)
  after one is clipped instead of gapped.
* Indels longer than `-I`, junctions (`subjunc`) and structural variants are not found; a read across one is placed by its larger part with a clip or
  mismatches, or not at all.
* No pairs, no BAM, no index on disk, no filter on the number of mismatches, and `-n`, `-m`, `-I` and `-f` are not tuned.
* The index holds every 16 bases of the reference while it counts them (about 4 bytes a base, and 8 bytes for each indexed one), so it is for
  genomes of millions of bases, not a human genome. Reference positions are numbered in 32 bits.

## Deliberate breakages

The code was broken on purpose in 103 places (constants, comparisons, sort keys and the main branches of the index, the vote, the alignment, the
choice among places and the command line). In the first round 77 were caught and 26 survived; for the 20 that showed a real gap, tests were added
(an N cutting a stretch, the order of targets and of anchors, the defaults, the end of a target, N against N, the longer of equal ends, `-f`, a
hundred and fifty copies, qualities on the other strand, the choice by votes, by bases covered and by fewer differences, and where a gap in a repeat
lies) and all of them are now caught: **97 in all**. One more was a line that could not matter and was simplified away. **Five are not caught**: taking the first of the three offsets of a place rather than the last (it moves every subread of every place by the
same two bases); leaving out the removal of repeated diagonals (it only aligns one twice); the size of the cap on tied places (a smaller cap gives
the same answer unless a better copy lies beyond it); and two comparisons that choose between two equal-score ways of reaching a gap (the
deletion and the insertion state).

Two independent readings of the first version found more than ten faults, among them spurious gaps in short repeats and tandem repeats, a gapped
copy winning because it "covered" more, a second indel lost, indels made up in a tail that is not of the reference, the cap on tied places,
multi-mapping reads that `helixloom count` took for unique ones (no `NH` tag), and a read set with spaces or a closed pipe. Each was made into a test
and the aligner was rewritten around the whole-read alignment to fix them; the third step of that check, in which a skeptic tries to refute each
finding, timed out, so no finding was confirmed apart from the tests that reproduce them.
