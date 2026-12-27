# Putting a draft right with the reads that overlap it, after Racon

`helixloom polish` (also called `helixloom racon`) takes a draft sequence (an assembly, a contig) and the reads that were laid over it,
and gives the draft back with its bases changed to what most of the reads say. With `-f` it does the same for the reads themselves:
each read is put right by the reads that overlap it.

```
helixloom polish reads.fastq overlaps.paf draft.fasta > polished.fasta
helixloom polish reads.fastq.gz overlaps.sam.gz draft.fasta.gz -t 8 -o polished.fasta
helixloom polish --map reads.fastq draft.fasta > polished.fasta          # this program's own mapper makes the overlaps
helixloom polish -f reads.fastq overlaps_of_reads.paf reads.fastq > corrected.fasta
```

**The files.** `READS` and `TARGETS` are FASTA or FASTQ; `OVERLAPS` is PAF (with or without the `cg:Z:` CIGAR), SAM or MHAP. Any of
them may be packed with gzip. The format is found out from the first line, not from the name of the file. The answer is FASTA, on
standard output or in the file of `-o`, one line of bases for each sequence, with a header of this kind:

```
>ctg1 LN:i:5000312 RC:i:412 XC:f:0.998000
```

`LN` is the length of the sequence written, `RC` the number of different reads that took part in at least one polished window, and `XC`
the share of the target's windows that were polished (six decimals). The name is the first word of the target's header.

## Where it comes from, the licence, and what was and was not read

[Racon](https://github.com/lbcb-sci/racon) is by Robert Vaser, Ivan Sovic, Niranjan Nagarajan and Mile Sikic and is under the **MIT**
licence, as HelixLoom is. **Only Racon's README was read** for this program (what it is for, the three files, the formats, the options
and their defaults). **None of Racon's source was read**, no other file of its repository was opened, and **Racon was not run**
beside this program. The method follows what is known of the paper and of the two papers of the partial-order graph, but **the text of
those papers was not open while this was written**; where the README says nothing, the rule is this program's own, and each one is
listed below under "This program's own choices". **No agreement with Racon's output is claimed**, and none was looked for.

* Vaser R, Sovic I, Nagarajan N, Sikic M. "Fast and accurate de novo genome assembly from long uncorrected reads." *Genome Research*
  2017, 27:737-746. [doi:10.1101/gr.214270.116](https://doi.org/10.1101/gr.214270.116)
* Lee C, Grasso C, Sharlow MF. "Multiple sequence alignment using partial order graphs." *Bioinformatics* 2002, 18:452-464.
* Lee C. "Generating consensus sequences from partial order multiple sequence alignment graphs." *Bioinformatics* 2003, 19:999-1008.

## Options

| Option | Meaning | Default |
|---|---|---|
| `-u`, `--include-unpolished` | also write targets of which no window was polished, as they are | off |
| `-f`, `--fragment-correction` | correct reads: the overlaps hold each overlap both ways, and a read is not overlapped with itself | off |
| `-w`, `--window-length N` | the bases of a window, 1 or more | 500 |
| `-q`, `--quality-threshold F` | the lowest mean Phred quality of the part of a read in a window; **reads with qualities only** | 10.0 |
| `-e`, `--error-threshold F` | the highest error rate of an overlap, 0 to 1 | 0.3 |
| `--no-trimming` | do not cut the start of the first window and the end of the last | trimming on |
| `-m`, `--match N` | score of a match, 1 to 100 | 3 |
| `-x`, `--mismatch N` | score of a mismatch, -100 to -1 | -5 |
| `-g`, `--gap N` | score of each base of a gap, -100 to -1 | -4 |
| `-t`, `--threads N` | threads; 0 is one for each core; the answer is the same for any number | 0 |
| `--map` | make the overlaps with this program's own mapper (two files: `READS TARGETS`); `-` in the place of `OVERLAPS` does the same | |
| `-o`, `--output FILE` | write the answer to `FILE`; never over a file that the run reads; put whole or not at all | standard output |
| `-h`, `--help` | the usage | |

The defaults of `-w`, `-q`, `-e`, `-m`, `-x`, `-g` are those the README gives. `-o`, `--map`, the dash and the bounds on the scores are
this program's own. A value goes after its flag (`-w 300`) or, for a long name, after an equals sign (`--window-length=300`).

**Exit codes:** 0 when the run was done (also when no overlap was usable and nothing was written), 2 for an option or a number of files
that cannot be run (nothing is read), 1 for work that failed (a file that cannot be read or is not what it should be, overlaps that are
of other files, an output that cannot be put). The report goes to standard error.

## The formats

* **Reads and targets**: FASTA (a sequence may run over several lines) or FASTQ (four lines to a record; Phred+33). The name is the first
  word of the header. Bases are made capitals; **any letter is a base** (an `N` or an IUPAC code is kept as it is and meets only itself);
  anything that is not a letter is refused with its line. Two sequences of one name are refused, since an overlap could not say which it
  means. A record with no base is left out and counted; a file in which no record has a base, or that is neither FASTA nor FASTQ, or a
  FASTQ cut short, is refused with a message.
* **PAF**: twelve columns and tags. The CIGAR is the tag `cg:Z:`; `tp:A:S` marks a secondary mapping, which is not used. The columns
  are on the read as it is written; the CIGAR is of the read turned over when the strand is `-`. A CIGAR that runs over **more** than the
  columns say is refused with its line number. One that runs over **less** is believed, from its start, and the overlap ends where the
  CIGAR does: this program's own mapper writes such lines now and then (see the measurements).
* **SAM**: a CIGAR on every line; the read length is the length of the bases with soft and hard clips; the part aligned is what is not
  clipped; the strand is the flag 16; flag 256 is secondary; unmapped lines are passed over. Reverse lines have their part counted from the
  other end of the read as it is written.
* **MHAP**: twelve numbers separated by tabs or blanks: read, target, error, shared minmers, strand of the read, its start, end and length,
  strand of the target, its start, end and length. **This program's reading of it, never tried on a file that another program wrote**
  (the README says only that MHAP is read): a name that is a number is the place of the sequence in its file, counted from 1 (any other name
  is a name); the places are on the sequences as written; the overlap is on the other strand when the two strand flags differ; the error
  column is read and not used; there is no CIGAR, so the overlap is aligned here.
* A line that is none of the three, an empty file, a line with the wrong number of columns, a number that is not a number: refused with
  the line.

## What it does, step by step

1. The three files are read. With `--map`, or `-` for the overlaps, this program's own mapper (`helixloom map`) is run with its CIGAR on; with `-f` it is run in the manner of `-x ava-ont`, so that the reads and the
   targets should be the same file. The mapper uses all the cores whatever `-t` says; the run says so.
2. **Overlaps are chosen.** One is left out (and counted, for the first reason that holds) when it names a read or target that is not
   in the files; when it is secondary; when, with `-f`, the read and the target have one name; when its lengths are not those of the
   files' sequences; when it has no bases; when it lies on a part of the read that a longer overlap of the same read and target holds (the
   longer on the target stays; two that share no more than half of the later one's span on the read both stay, as when a read runs over
   the origin of a circular genome); or when its **error rate** is over `-e`. One with no CIGAR is first aligned, end to end, by the
   wavefront aligner at unit cost (a mismatch and each base of a gap cost 1).
3. **Windows.** Each target is cut into windows of `-w` bases (the last may be shorter). Each overlap's CIGAR is walked along the target
   and cut at the edge of every window (the breaking points of the paper), so that each window gets the part of the read that lies in it:
   a **layer**. Reads that lie on the other strand are turned over, with their qualities.
4. **Layers are chosen.** A layer is not used when it covers fewer bases of the target than a fiftieth of the window (at least 1, at most
   the width of that window); when the read has qualities and their mean over the layer is under `-q`; or when its alignment would need a
   table of more than 8,000,000 cells.
5. **Consensus.** A window with at least two layers is polished. A partial-order graph is made, starting as the target's bases for that
   window; each layer is aligned to it, globally, over the stretch of the graph between the places where the layer begins and ends, with a
   linear gap cost and the scores `-m`, `-x`, `-g`; and it is merged: a base that meets its node adds to its coverage, a base that
   differs takes or makes a node standing in the same column, an inserted base makes a node, and each step from one base of the layer to
   the next adds the weights of the two bases to the edge between their nodes. The new window is the heaviest bundle through the graph.
   A window with fewer than two layers keeps the target's own bases.
6. **Joining.** The windows are put end to end in order. Unless `--no-trimming`, the start of the first window and the end of the last
   window of a target are cut back past the bases that fewer than half of the layers pass through.
7. A target of which no window was polished is written only with `-u`. The report says how many overlaps were read and used and why
   the others were left out, how many windows were polished, how many layers were used and how many were left out, and how many
   sequences were written.

## This program's own choices

The README says nothing about these, or says them too shortly to follow. They are written here so that nobody takes them for Racon's:

1. **The error rate of an overlap** is (mismatched columns + inserted bases + deleted bases) over all the columns of its alignment; one
   whose rate is above `-e` is dropped, one equal to it stays. An overlap that is aligned here has a cap of ceil(`-e` x (target span +
   read span)) + 1 errors for the aligner, and one that would need more is dropped for its error rate.
2. **Which overlaps are used** (step 2): the repeat rule, that secondary ones are not used, that overlaps with different lengths from the
   files' are not used, and that, without `-f`, an overlap of a read and a target of one name is used.
3. **A quality threshold judges a layer by the mean** of the Phred scores of its bases (reads with qualities only; a read with none is
   never judged). The target's qualities, if it has them, are the weights of the backbone.
4. **The least size of a layer**, a fiftieth of the window, and that a window needs **two layers** to be polished (with one there is
   nothing to outvote).
5. **The weights of the graph:** a base weighs its Phred score, never less than 1, and 1 when there is no score.
6. **The order of the layers:** by where they begin in the window, then in the order of the overlaps.
7. **Bases of a layer before its first and after its last aligned base are not added.** They would be nodes with no edge to or from the
   graph, and the heaviest path would begin or end in them.
8. **The gap cost is linear** (each base of a gap costs `-g`): the README gives one gap score.
9. **The consensus** is the heaviest bundle in its simple form: each node takes the heaviest edge in (a tie goes to the edge whose node
   has the higher score so far, then to the older edge); the path ends at the node of the highest score (a tie goes to the later); no
   branch completion is done.
10. **Trimming is done only at the start of the first window and the end of the last window of a target**, not at every window as the
    README's words might suggest, because cutting inside the target would delete bases from the middle of the sequence. The bar is
    half of the layers that were added to that window.
11. **The tags of the header**, `LN`, `RC` (reads in polished windows, each counted once) and `XC` (polished windows over all windows).
12. **MHAP** as above.
13. **`-o`, `--map`, the dash**, and **the bounds** of 100 on the scores (the table of an alignment holds sums of them in 32 bits).
14. **The largest table**, 8,000,000 cells for one layer; a bigger layer is not added and is counted.
15. **With `--map`** the overlaps come from this program's own mapper at its default settings (with `-f` the `ava-ont` preset), as PAF with
    the CIGAR; its settings were not tuned for polishing.

## Measured

All of this is in the tests (`cargo test --bin helixloom -- seq::polish::tests::whole --nocapture` prints the lines marked `MEASURED`).
The data are **made up**: a random genome of equal parts A, C, G and T, a draft made of it, and reads taken from both strands at random
places, with substitutions, deletions and insertions each at a third of the stated error rate, at random and independent of each other.
The "edits" are the edit distance (unit cost) to the true genome. The Mac that this was run on was busy with other work.

| What | Genome | Draft errors | Reads | Result |
|---|---|---|---|---|
| Draft polished with the mapper's overlaps, PAF with CIGAR, `--no-trimming` | 6,000 bases | 3 % (183 edits) | 148 reads of up to 1,000 to 2,000 bases (179,985 bases), 9 % errors | **3 edits** left; 12 of 13 windows polished (which window was left was not looked at); 0.22 s and, in another run, 0.42 s to read the PAF and polish (the machine was busy); 0 of 144 PAF lines had a CIGAR shorter than their columns |
| The same, from PAF with CIGAR, from PAF without (aligned here), from SAM, from MHAP | 4,000 bases | 3 % (127 edits) | 25x, reads of up to 1,000 to 2,000 bases, 9 % errors | **0 edits** left with the CIGAR and **0** without; the SAM answer equals the PAF answer, and the MHAP answer equals the bare PAF answer, byte for byte |
| Reads corrected with the reads that overlap them (`-f`), `--no-trimming` | 3,000 bases | none | 25x, 1,000 to 1,500 bases, 10 % errors, each read wholly inside the genome (so the ends are thinly covered) | all 60 reads were written; **7,065 edits in 75,510 bases (9.36 %) before, 770 (1.02 %) after**; 1,580 overlaps by the mapper's `ava-ont` preset, 60 of them of a read with itself; 4 of the 1,580 lines had a CIGAR shorter than their columns |
| Six errors planted at 0, 499, 500, 999, 1000 and 1202 of a 1,203-base target, four exact reads (two on each strand) | 1,203 bases | 6 | 4 | the truth, all 3 windows polished, 4 reads |

* **How the numbers were made:** each row is one run of one test with fixed seeds, not an average of many runs. They show that the method
  works on this kind of data, **not how well it works on real reads**.
* The mapper's PAF lines now and then have a CIGAR that stops short of the columns they print (by about the length of its k-mer, 15, on
  the lines looked at), which is why a shorter CIGAR is believed rather than refused; the 4 of 1,580 lines above are such. Whether those
  lines polish better or worse than the others was not separated out.
* In the first three rows the reads are laid so that every base of the genome is covered alike, the ends too: a read that would hang over
  an end is cut there, so some reads are shorter than the lengths given. With reads that lie wholly inside the genome the ends are
  thinly covered, and with trimming on they are cut back; that is why the accuracy rows are run with `--no-trimming`.
* Time was measured for the first row only, twice (see it). Memory was not measured. Nothing larger than a few hundred kilobases of reads was run.

## Not done

* **No real data of any kind.** No real reads, no real draft, no real overlaps from another program's output; the errors of real
  nanopore or PacBio reads (runs of one base, errors that depend on the bases around) are not those of the simulation, and the simulation
  has the same chance of an error at every base.
* **No file of SAM or MHAP made by another program** was read; the SAM and MHAP in the tests were written by the tests from the PAF.
  MHAP in particular rests on this program's reading of a description that the README does not give.
* **No GPU, no wrapper that splits the targets into pieces**, whatever Racon has of them. All three files are held in memory.
* **No banded alignment**: a layer needs a table of (nodes in the stretch) x (bases of the layer), and over 8,000,000 cells it is
  refused, so a very large window with very long reads is left unpolished for those layers (counted in the report).
* **The mapper cannot be tuned** from here beyond `-f`; the overlaps of another program may well be better.
* No trimming at the edge of each window (see choice 10), no consensus quality, no polishing in more than one round: a second round is a
  second run with new overlaps.
* No test of a window size above 500 on a large genome, of many targets at once (two were tried), or of gzip on very large files.

## Not compared

* **Not compared with Racon**: no output of Racon was seen, neither on made-up data nor on real; its accuracy, its speed, its use of
  memory and its output for the same input are unknown. **Do not expect the same bases.**
* Not compared with any other polisher, and not with the numbers in the papers.
* The partial-order graph was written from the descriptions in the papers as they are remembered, with the text not open; where the papers
  and this program differ, the program is wrong.

## The tests

`cargo test --bin helixloom -- seq::polish` runs 92 tests in `src/seq/polish/tests/`: the graph (`poa.rs`: one odd base outvoted in the
backbone and in a layer, minority and majority deletions and insertions, ties decided by quality, a layer with a span, the two trimming
bars, many noisy layers, no cycles, refused layers); the breaking points (`pieces.rs`: matches cut at every edge, partial first and last
pieces, deletions and insertions at edges); the readers (`overlap.rs`, `seqs.rs`: every format, every refusal with its line, the short
CIGAR, the reverse strand, MHAP numbers, gzip, blank lines and Windows line ends); the choice of overlaps (`select.rs`: each reason, the
error rate exactly at the threshold, repeats and circles, unit-cost alignment, numbered names); the windows (`window.rs`: odd sizes,
one layer, the least layer, quality, the other strand with its qualities, trimming at the ends only, the table that is too large,
threads); whole runs (`whole.rs`: the rows above, the header, targets with no overlap, other files' overlaps, impossible options); and the
command line (`command.rs`: every flag by its short, long and `=` form, `-` and `--map`, `-f`, the never-write-over guard before any work,
outputs put whole or not at all, bad arguments with exit 2, bad files with exit 1, the report).
