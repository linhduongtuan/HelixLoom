# Exact alignment of whole sequences by wavefronts, after WFA and BiWFA

`helixloom wfa` aligns every sequence of one file from end to end with every sequence of another and writes, for each pair, the alignment
that costs least, as PAF with the CIGAR. The cost is **gap-affine**: a match is free, a mismatch costs `-B`, and a gap of L bases costs
`-O` + L x `-E`. The answer is exact: no other alignment of the two whole sequences costs less (ties are broken in one fixed way).

```
helixloom wfa reference.fa queries.fa > out.paf
helixloom wfa -B 4 -O 6 -E 2 --both-strands -o out.paf reference.fa queries.fq.gz
```

It is for whole against whole: two assembled contigs, a gene against its copy, a read against the stretch of the reference it came from.
To find where a read belongs on a long reference use `helixloom map`. The program's own Gotoh aligner (`src/seq/align.rs`) is unchanged
and still does what it did.

## Where it comes from, and the licence

The wavefront algorithm is by Marco-Sola, Moure, Moreto and Espinosa, *Bioinformatics* 2021, 37(4):456-463,
[doi:10.1093/bioinformatics/btaa777](https://doi.org/10.1093/bioinformatics/btaa777), and its bidirectional form BiWFA by Marco-Sola,
Eizenga, Guarracino, Paten, Garrison and Moreto, *Bioinformatics* 2023, 39(2):btad074,
[doi:10.1093/bioinformatics/btad074](https://doi.org/10.1093/bioinformatics/btad074). The library of the authors,
[WFA2-lib](https://github.com/smarco/WFA2-lib), is under the **MIT** licence (Copyright (c) 2017 Santiago Marco-Sola; the notice is at the
end of `CREDITS.md`). Parts of its source were read for the traceback, the bidirectional search and the defaults; the program here is
written new in Rust. **WFA2-lib was never built or run**: nothing here says that the two give the same CIGAR for a pair with several
cheapest alignments, and none of the speeds in the papers is claimed.

## The idea

For each cost s, the wavefront holds, for every diagonal of the table, the farthest place that an alignment of cost s reaches. A step from
cost s-1 to s takes the wavefronts of costs s-x, s-o-e and s-e (mismatch, gap opened, gap extended) and then runs along each diagonal over
all the matching bases at once. When a wavefront reaches the end of both sequences, s is the cost. The work is about the **square of the
cost**, not the product of the lengths, so two long sequences that are alike cost little.

**BiWFA** runs a search from each end of the pair, taking turns, and keeps only the last few wavefronts of each. When the two meet, the
place where they meet lies on an optimal alignment; the same is done on the two halves, and so on until a piece is small (100 bases, or a
cost of at most 250) and is aligned with every wavefront kept. The memory grows with the cost and not with its square. The defaults for
the size of a piece are those of WFA2-lib.

## Options

| Option | Meaning |
|---|---|
| `-B N` | cost of a mismatch, 1 to 1000 (4) |
| `-O N` | cost of opening a gap, 0 to 1000 (6) |
| `-E N` | cost of each base of a gap, the first too, 1 to 1000 (2) |
| `--both-strands` | also align the reverse complement of each query and write the cheaper (strand `-`; on a tie the strand that shares more words with the reference, the forward if equal) |
| `--max-cost N` | give up a pair whose alignment would cost more (200,000) |
| `-o FILE` | write here and not to the standard output; an input is never written over |

The defaults are those of WFA2-lib. Time grows with the square of the cost, so `--max-cost` is the way to keep a run of unrelated
sequences from lasting: a pair given up is said on the standard error and the exit status is 2; the others are written. Memory is held to
1 GiB for the wavefronts of one pair, and a pair that would need more is given up the same way.

## The answer

One PAF line for each pair of a query and a reference sequence, in the order of the queries and then of the references: the query's name
and length, 0 and the length (the whole query), the strand, the reference's name and length, 0 and the length, the number of matching bases,
the number of columns, 255 for the mapping quality, and the tags `NM:i:` (the columns that are not a match), `AS:i:` (**minus the cost**) and
`cg:Z:` (the CIGAR, with `=` for a match, `X` a mismatch, `I` a base of the query alone, `D` one of the reference alone). On strand `-` the
CIGAR is that of the reverse complement of the query against the reference, as the PAF specification has it.

Letters are compared as they are after being made capitals, with U read as T: `N` matches `N` and nothing else, so a run of unknown bases is
not a run of matches. A sequence with a gap sign or any character that is no letter is refused (take the gaps out of an alignment first), and
so is a sequence of no bases. FASTA and FASTQ are read, packed with gzip or not.

## What was tested

All on simulated sequences, never on real ones.

* **Against the program's own Gotoh aligner**, which fills the whole table, with the scores that have the same optimum: 4,000 random pairs of
  fewer than 60 bases with eight sets of penalties, each both with every wavefront kept and with every piece cut in two; 4,000 pairs of two
  letters, where many alignments tie; 160 pairs of 150 to 1,650 bases with gaps of every length that mutation made, split at the default size and at tiny ones; and a pair of
  3,000 bases with 2,000 taken out of the middle, both ways. The cost was the same in every pair, no tolerance.
* **Every CIGAR** takes both sequences whole, marks matches and mismatches truly and costs what is reported.
* **The limits:** an alignment that costs just `--max-cost` is found, one that would cost one more is given up; a memory limit that is
  too small for the wavefronts is said, and one that is small but enough for the last few wavefronts of each side is not (a pair of 20,000
  bases at 10% divergence, which costs about 13,000, is aligned within 8 MiB, where all the wavefronts would take about 500 MB).
* **Both strands, input never overwritten, bad files** get a plain message each (the tests in `src/seq/wfa/cli/tests.rs`).

## What was not done or not checked

* WFA2-lib was not run, so there is no comparison with it, in cost or in time.
* The Gotoh aligner stops at about 6,000 x 6,000 bases, so a longer pair is only checked for a CIGAR that costs what is reported, not for
  there being no cheaper alignment.
* End to end only: no free ends (a read inside a longer reference), no local alignment, no two-piece gap costs, no heuristics (WFA-adapt,
  bands), no SIMD, and no threads inside one alignment (the pairs run on all cores, one pair on one).
* Nothing else in the program uses it yet: the aligners of the window, the pipelines and `variants` stay as they were. No pipeline step, window
  or workstation job.
