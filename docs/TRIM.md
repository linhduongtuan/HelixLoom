# Trimming an alignment: `helixloom trim`

Takes out the columns of an alignment that are mostly gaps or little conserved, and the sequences that cover too few of the columns that
are kept. The idea is that of **trimAl** (Capella-Gutiérrez, Silla-Martínez and Gabaldón, *Bioinformatics* 25:1972, 2009), which trims
by a gap threshold, a similarity threshold, a minimum share of columns to keep and a minimum overlap of sequences.

**trimAl is GPL-3.0 and HelixLoom is MIT, so its source was not read.** The rules are this program's own, made from the paper's
description. **trimAl was not run**, and none of its automated thresholds (`-gappyout`, `-strict`, `-automated1`) is reproduced.

## Using it

```bash
helixloom trim --max-gaps 0.5 alignment.fasta > trimmed.fasta
```

```bash
helixloom trim --max-gaps 0.2 --min-conservation 0.3 --keep-at-least 0.5 --min-coverage 0.5 --columns kept.txt --out trimmed.fasta alignment.fasta
```

ALIGNMENT is FASTA (gzip is read), every row the same length, DNA or protein (protein is told from DNA as the Alignment viewer does).
The trimmed alignment is FASTA, each sequence on one line, named by the first word of its header (what follows is not kept). It goes to
the standard output, or to `--out`; what was kept and taken out goes to the standard error. At least one of the first three rules is
needed. A share is a number from 0 to 1.

| Option | Meaning |
|---|---|
| `--max-gaps F` | drop a column in which **more than** this share of the sequences have a gap (`-` or `.`) |
| `--min-conservation S` | drop a column whose conservation score is **below** this: one minus the entropy of the column over its largest value (1 for one residue, exactly; 0 for an even mix of all), the residues weighted so that near copies count less. Gaps do not count (they have their own rule), and neither do letters that are not residues (N in DNA; X, B, Z, U and O in protein; in DNA a U is a T), so a column of one residue and N's scores 1 |
| `--min-coverage F` | take out a sequence that has a residue in **less than** this share of the columns kept; then the columns in which no sequence is left with a residue go too |
| `--keep-at-least P` | keep at least this share of the columns: if the rules leave fewer, the best of the dropped ones come back (fewest gaps, then the most conserved, then the first) |
| `--out FILE`, `--columns FILE` | write the alignment, or the kept columns (counted from 1 in the alignment given, one a line), to a file; neither may be the alignment or the other |

The order is: columns are judged, then the best come back if too few are left, then sequences are judged **on the columns kept**, then the
columns that only a removed sequence had. With no rule that bites, nothing changes, not even a column of gaps. A run that would leave no
column or no sequence is refused and says so. Conservation needs at least two sequences.

## What was checked

Small alignments worked out by hand: gap shares at the threshold and on either side of it; a DNA and a protein column of one residue
against an even mix (a protein column of three residues is still above 0.5, because the largest entropy is that of twenty); the best
dropped columns coming back, and the more conserved first when the gaps are equal; a sequence that covers too little, one that covers
exactly the share, one that is judged on the kept columns and not on all; the columns only a removed sequence had; the refusals; gzip.

**Not compared with trimAl, never run on a real alignment, and whether trimmed alignments give better trees is not measured.**

## Not built

* trimAl's automated thresholds (`-gappyout`, `-strict`, `-strictplus`, `-automated1`), blocks of columns, and removing the columns
  next to a gappy one.
* A similarity-matrix threshold (the score here is the entropy of the column).
* Descriptions after a name, other formats than FASTA, a window and a pipeline step.
