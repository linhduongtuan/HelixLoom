# Verifying a sequence against reads

`helixloom verify` answers the question a sequencing service answers for a plasmid or an amplicon: **is the sample the sequence that was
expected?** It maps the reads to the expected sequence, calls the consensus, counts the evidence and says PASS or FAIL. It is stage 2 of plan
2.9 in `docs/ROADMAP.md`, built on the mapper, pileup and caller of stage 1 (`docs/MAP.md`, `docs/VARIANTS.md`).

```
helixloom verify -c expected.fasta nanopore.fastq
helixloom verify -c --format json -o report.json --consensus consensus.fasta expected.fasta reads.fastq
```

`EXPECTED` is FASTA, of one sequence or several (each gets its own verdict, and all must pass); `READS` are FASTQ or FASTA files, not
compressed. A Sanger trace (`.ab1`) is not read: export its bases and qualities as FASTQ first (**Signals**). The exit code is **0 for PASS, 2
for FAIL, 1 for an error**.

| Option | Meaning | Default |
|---|---|---|
| `-c`, `--circular` | the expected sequence is a circle | off |
| `--min_depth N` | the fewest reads over a position for it to be covered | 5 |
| `--min_coverage P` | the percentage of the positions that must be covered | 100 |
| `--max_differences N` | the most differences that still pass | 0 |
| `--end_margin N` | positions at each end of a sequence that is **not** a circle that are not asked to be covered | 30 |
| `--min_mapq N`, `--min_quality Q` | the lowest mapping quality of a read used, and the lowest quality of a call of a difference | 0, 20 |
| `--format text\|tsv\|json`, `-o FILE`, `--consensus FILE` | the form and place of the report; the consensus as FASTA | text, standard output |

## The rule, which is this program's own

There is no standard rule for such a verdict. A read is **usable** at a position when it has a base of quality 13 or more there, or a
deletion. A sequence **passes** when all of these hold, and the report lists each that does not:

1. at least one read maps to it;
2. at least `--min_coverage` of the positions asked about have `--min_depth` usable reads or more;
3. at each of those positions **the reads bear the sequence out** (see below);
4. nowhere do reads **break off** (see below);
5. the consensus differs from it in no more than `--max_differences` places (a substitution, or an insertion or deletion of any length, is one).

Rules 3 and 4 are there because "no difference was called" is not "the sample is the expected sequence": the caller of `docs/VARIANTS.md`
needs several reads to believe an insertion or a deletion, counts an insertion by its exact bases (which the errors of long reads write in many
ways), and sees nothing of a read that the mapper cuts off where it goes elsewhere. Around a difference that **was** called (25 bases for an
insertion or a deletion, 2 for a substitution) rules 3 and 4 are not applied: the difference is counted by rule 5, once. A read may stop a
few bases short of an insertion or deletion, so rule 4 is also not applied within 50 bases of one.

**Rule 3** fails a position where one of these holds:

* another base, or a deletion, has as many reads as the expected base, or the expected base has a third of the usable reads or less;
* more than two reads in three have more bases inserted than deleted within 2 bases of it;
* more than one read in three (and at least 2, or 1 when `--min_depth` is 1) has an insertion or a deletion of 10 bases or more within 25.

**Rule 4** fails a place where more than one read in five (and at least 2, or 1 when `--min_depth` is 1), of those that go on past it or stop
there, **break off** within 25 bases: the alignment ends, and 100 bases or more of the read (mean quality 13 or more) are left over that do not
go on as the expected sequence does (the first 150 of them are aligned with it: with 70 % of the columns the same **and no gap of 10 bases or
more** at the place or after it, the read only ended in errors). This is how a duplication, an inversion, a long insertion or a missing repeat
shows. Within 100 bases of an end of a sequence that is not a circle it is not looked for.

These shares are choices of this program, set so that the made-up cases of the tests fail and made-up good reads do not. **A mixture passes or
fails by which molecule has most reads** (a rearranged one from about a fifth of them), and no estimate of the mixture is given. `--min_depth 1`
lets a single read decide.

The report gives, for each sequence: the alignments used, the mean and lowest depth, the positions with too few usable reads, those that the
reads do not bear out and those where reads break off (all as ranges), the differences (kind, position from 1, the bases, the reads that show
it), the positions of the expected sequence that are not A, C, G or T (**no base can be wrong there**, so they are only counted), the
**identity** of the consensus (1 less the bases that differ over the length) and, with `--consensus`, the consensus.

**Reads that map to nothing do not count against the verdict**: a sample with 99 % of something else and enough reads of the expected sequence
passes. The report says how many map, and notes it when it is under half.

## Circles and ends

A circular sequence (`-c`) is mapped as **three copies end to end** and the pileup folded back to one, so a read that crosses the start counts.
The positions in the report are those of the expected sequence as given.

The mapper aligns a read from its first anchor to its last and does not extend, so the first and last bases of a read are not in the
alignment, and the first and last tens of bases of a line have few reads however the reads lie. For a sequence that is not a circle the
`--end_margin` positions at each end (never more than a quarter of the sequence) are not asked about; **a difference there can be missed**,
and so can sequence that the sample has beyond an end. The report says what margin was used. For the same reason, reads of a circle that
**all begin at one place** (a plasmid cut with one enzyme and read whole) leave the positions at the cut uncovered, and the sample fails.

## Assembled sequences

In a pipeline file, `verify-assembly` (`docs/PIPELINES.md`) checks assembled sequences instead of reads. An assembled sequence is taken for a
consensus: each is given to the caller twice at quality 30, an indel is believed as readily as a substitution, and one read's depth is
enough; a circle may start anywhere, on either strand. **Nothing is allowed for noise**: any sequence that differs anywhere (also from another
one of them), any long insertion or deletion and any break fails, and so does an assembled sequence that maps to no expected one.
`helixloom verify` itself takes reads only: an assembly given to it as reads fails for want of depth.

## Not done, and not known

* **Never run on real reads or traces**: checked on made-up sequences with changes put in them, in the tests and in throwaway runs. No
  agreement with any service's report, bcftools or an assembly-checking tool is claimed. The shares in rules 3 and 4 have not been set against
  real data.
* Rearrangements are **not described**, only found: the report says where reads break off, not what lies beyond.
* **A change in the number of copies of a repeat** is seen only by reads that span the whole repeat with its flanks; with shorter reads it
  can pass. For a plasmid, compare an assembly too.
* **Repeats and shared stretches can fail a good sample**: a long run of a short repeat (such as 100 copies of CAG), a repeat longer than the
  reads, or several expected sequences that share long stretches (all are mapped at once and a read goes to one of them) leave positions
  without reads. Verify such sequences one at a time.
* One copy only: no mixed or heterozygous calls; no strand balance; no homopolymer correction for nanopore reads, whose systematic errors can
  fail a correct plasmid.
* All reads are held in memory; no HTML report and no pictures of the depth.
