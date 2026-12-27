# Polishing a draft with short reads, after Polypolish

`helixloom polypolish` puts the bases of a draft assembly right with short reads (Illumina, say) that are aligned to **every** place of the
draft where they fit, not only to the best one. That is the idea of Polypolish (Wick and Holt, *PLoS Computational Biology* 2022, 18(3):e1009802,
doi 10.1371/journal.pcbi.1009802): a read of a repeat is put at each copy of the repeat, so every copy gets coverage and an error in one copy
is seen, and a base is changed only when the reads leave no doubt.

**Licence.** Polypolish is under the GPL (version 3) and HelixLoom is MIT, so none of its source was read or copied. This program is written
from its wiki (the options, the filter, the debug table of the example) and from its first paper. The second paper (Bouras and others, 2024:
the changes of version 0.6) could not be opened (the page answered 403), so **nothing of version 0.6 beyond what the wiki says is known here**.
Polypolish was not run, and no agreement with it is claimed.

## Use

```
helixloom polypolish run draft.fasta -1 reads_1.fastq -2 reads_2.fastq > polished.fasta
helixloom polypolish run draft.fasta -1 r1.fq.gz -2 r2.fq.gz -s unpaired.fq --careful --debug bases.tsv -o polished.fasta
```

`run` does the three steps in memory with this program's own aligner, so no other program is needed. The steps are also commands of their own,
as in Polypolish, so that another aligner can take the first:

```
helixloom polypolish map draft.fasta reads_1.fastq -o a1.sam          # every place of each read (or: bwa mem -a, sorted by name)
helixloom polypolish map draft.fasta reads_2.fastq -o a2.sam
helixloom polypolish filter --in1 a1.sam --in2 a2.sam --out1 f1.sam --out2 f2.sam
helixloom polypolish polish draft.fasta f1.sam f2.sam > polished.fasta
```

| option | meaning | default |
|---|---|---|
| `-i`, `--fraction_invalid` | a text with fewer votes than this share of the depth is invalid | 0.2 |
| `-v`, `--fraction_valid` | a text with at least this share of the depth is valid | 0.5 |
| `-m`, `--max_errors` | an alignment with more mismatches and inserted and deleted bases than this is not used | 10 |
| `-d`, `--min_depth` | the least depth, and the least votes of a valid text | 5 |
| `--careful` | leave out every read that has more than one alignment | off |
| `--debug FILE` | a table of every base of the draft | none |
| `--orientation`, `--low`, `--high` | `filter`: how the mates lie (`auto`, `fr`, `rf`, `ff`), and the percentiles of the insert sizes that are usual | auto, 0.1, 99.9 |

The wiki's presets are `-m 3 -i 0.3 -v 0.4` (less conservative) and `-m 15 -i 0.1 -v 0.6 --careful` (more conservative). Option names are Polypolish's.
No output is ever written over a file that the run reads, and the files of one run are written whole or not at all.

## What it does

1. **`map`**: seed-and-vote (`docs/SUBALIGN.md`) finds the places; each is aligned over its whole read by a banded alignment with affine gaps,
   alone on each diagonal as well, so that places a few bases apart in a tandem repeat are places of their own. A place is kept when it has at most
   `-m` differences (a clipped base counts as one), and a clipped alignment that lies over a better one of the same strand is not a place (it is
   the other diagonal of a read with an indel near its end). The best is the line of the read; the others are secondary lines with no bases.
2. **`filter`** (from the wiki and the paper): the insert sizes come from the pairs in which each read has exactly one alignment, on one target.
   The usual range is from the `--low` to the `--high` percentile. A read with one alignment is never taken away. Of a read with several, an
   alignment stays when some alignment of its mate is the right way round, on the same target, at a usual distance; a read whose mate has no
   alignment keeps them all. The lines that do not stay are kept and tagged `ZP:Z:fail`.
3. **the pileup**: each alignment that is end to end (no clip, no splice) and has at most `-m` errors votes, at every base of the draft it
   covers, for the base the read has there, for `-` where the read lacks it, or for the base and the bases inserted after it. A read with
   `k` such alignments gives each a whole vote, and `1/k` of a read to the depth at each place. **The votes are whole numbers and the depth is
   not:** that is why the debug table of the wiki has more votes than depth where a read lies in a repeat.
4. **the decision**: with the depth `d`, a text is invalid with fewer than `max(1, -i x d)` votes and valid with at least
   `max(-d, -v x d)`; the base is changed only when one text is valid, every other is invalid, and it is not the draft's base.

## What the wiki leaves open, and this program's choice

Each of these is a guess to be checked against Polypolish, not a fact about it.

* **Rounding**: `-i x d` and `-v x d` are rounded to a whole number, **ties to the even number**. The rows of the wiki's example fit that (12.5 x 0.2
  is 2, 7.5 x 0.2 is 2) and not rounding up, down or half up. The depth is rounded to a millionth before it is compared with `-d`.
* **Trimming**: before an alignment votes, the items at its **right** end (in the order of the draft) that are the same as the last are taken off,
  and one more. The example's table has depth at its first base and none at its last two, which one end explains and two do not. The left end is not trimmed.
* **Status** when more than one applies: low depth, then too close (a text neither valid nor invalid), then none valid, then more than one valid, then kept or changed.
* **Errors of an alignment** are mismatches plus inserted bases plus deleted bases. An `N` (or any base that is not A, C, G or T) in a read counts as a
  mismatch and gives no vote; a read's base over an `N` of the draft is a mismatch that does vote, so reads can put a base where the draft has an `N`.
* **`k`** is counted after the end-to-end, error and filter tests, and `--careful` takes away the reads that have `k` over 1 after those.
* **An insertion** is added to the text of the base before it; at the start of an alignment, with no base before it, it is dropped.
* **Percentiles** of the insert sizes are by the nearest-rank method. The orientation `auto` is the commonest of FR, RF and FF among the pairs
  (FR where two are equal). The left read is the one that starts first, the forward one where they start together.
* **Mates** are found by equal names, or by names that end in `/1` and `/2`, or in `.1` and `.2`: whichever pairs the most reads (the first where two are equal).
  Names that end `.1` and `.2` and are equal in both files (an SRA run split in two) are equal names.
* **Lines of one read must be together** in each SAM file (`samtools sort -n -O sam`, or `map`'s own order); a file where they are not is refused, naming the read.
  A read has one primary line (flag 256 and 2048 off): a second primary line of the same name next to it is the next read, so mates that share a name in an interleaved file stay two reads.
  A line with no bases (a secondary line) takes them from a line of its read that has them, turned round if its strand differs.
* The debug table has a header row and the columns `name pos(from 0) base depth(1 decimal) invalid valid pileup status new_base`.
* A change keeps the case of the base it replaces. The ends of the draft are not extended; `polypolish` is added to each header.

## What was checked

On made-up genomes of random bases only (`helixloom checks polypolish`): the wiki's example rows come out the same through the decision; planted
errors, one of them in the second copy of a repeat, are put right through the whole of `run`, and through `map`, `filter` and `polish` apart, with the filter
adding only a tag; and each rule above has a test.

## Not done

* A comparison with Polypolish, or a run on real reads, a real draft, or aligner output (`bwa mem -a`) that another program wrote: none.
* The changes of version 0.6 and later (the second paper could not be read); `--careful` and `--max_errors` follow the wiki alone.
* Memory: the SAM files, and with `run` the reads and their alignments, are held whole; a large genome at high depth was not tried.
* Speed, and the quality of this program's aligner against `bwa mem`'s, were not measured.
* A pipeline step and a window (`polypolish` is a command only); the BAM format.
* Short-read polishing inside `helixloom gapclose` (TGS-GapCloser's `--ngs`): run `polypolish run` on the closed scaffolds (`docs/GAPCLOSE.md`).
