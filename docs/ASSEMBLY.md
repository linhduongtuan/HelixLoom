# Assembling long reads, after NECAT

`helixloom longasm` assembles long noisy reads (nanopore) into contigs and circles, for plasmids and small genomes. It is the third stage of the
plan "Read counting and long-read assembly, after Subread and NECAT" (`docs/ROADMAP.md` 2.10).

```
helixloom longasm --raw reads.fastq -o contigs.fasta           correct (as `helixloom correct`), assemble, join
helixloom longasm corrected.fasta --raw reads.fastq -o ...     assemble reads that are corrected already, join with the uncorrected ones
helixloom longasm corrected.fasta                              assemble only
```

The reads are FASTA or FASTQ files (packed with gzip or not). The contigs are FASTA, longest first, named `contig_1 length=N reads=R`, with
`circular=true` after a circle; what happened to the reads is said on the standard error. In a pipeline file the step `longasm` does the same and can
stand where `flye` stands (`docs/ROUTES.md`).

## Where it comes from, and the licence

NECAT (Chen et al., *Nature Communications* 2021, 12:60) states **no licence**, so **nothing of its code or text was used**: this follows the method
as the paper describes it, read in its open copy (PMC7782737). **Its supplementary notes, where the numbers of the overlap filtering are, were not
read.** The classes of overlaps are those of the miniasm paper (Li, *Bioinformatics* 2016), and the removal of edges that others say is Myers'
(2005) as that paper writes it. NECAT was **not run**, and no accuracy or speed of its paper is claimed.

## What it does

| Step | The paper | Here |
|---|---|---|
| Reads | the longest corrected reads to 40 times the genome | the same with `--genome-size` (`--coverage`); every read without it |
| Overlaps | pairwise alignment | the program's mapper, minimizers of k 15 and w 5, with a base alignment along each chain |
| Trimming | overlaps over 90 % identity; a read with an uncovered stretch is cut to its longest covered one | the same (`--min-identity`); a stretch within 200 bases of an end (`--max-overhang`) reaches it; a read with nothing covered is dropped; then **every pair is aligned again** (the paper realigns only pairs with a cut read) |
| Overlap classes | overhang limits | internal when what hangs over is more than 200 bases or 0.8 of the overlap; overlaps under 500 bases dropped (`--min-overlap`) |
| Identity | a global level, and a local one for reads with good overlaps | 90 %, and for a read whose mean is at least the mean of all, its own mean less three standard deviations; both reads' levels must be met |
| Coverage | reads with too little, too much or too uneven coverage dropped (numbers in the notes) | at least 1 past the first and last 200 bases (`--min-coverage`); no most and no difference unless asked (`--max-coverage`, `--max-diff`) |
| Graph | string graph, transitive edges removed, only best in- and out-edges, tips, bubbles and spurious links removed | the same, with a length tolerance of 200 (`--fuzz`); an edge stays when it is the best out of its start **or** into its end; dead ends of up to 4 reads into another path are cut, and the weaker of two ways of up to 10 reads between the same two reads **when the two are one stretch**: lengths within the tolerance or a tenth, nine aligned bases in ten the same, and not a loop back to the read they leave; **spurious links have no rule of their own** |
| Contigs | linear paths, broken at branches | the same; a path that comes back to its start is a circle; contigs of fewer than 3 reads, those inside others counted, are not written (`--min-reads`) |
| Joining | uncorrected reads aligned to contigs; per pair of ends, reads grouped when gaps differ by under 1,000; the group with the largest sum of identity times length; transitive links removed; linear paths; one read fills each gap | the same, with **only each read's primary alignments**, at least 500 bases of each contig at 60 % identity within 500 bases of its end, and **at least 2 different reads** for a link (`--min-links`); a contig joined to itself becomes a circle |

**Only primary alignments join contigs, because of a fault found in testing**: on a circle with a repeat of 6,000 bases twice and reads shorter than it,
2 of 6 made-up genomes gave a **false circle** of about 26 kb of the 42 kb, closed through one copy of the repeat by second-best alignments. With
primary alignments only, 10 of 10 such genomes gave three contigs and no link; a test keeps that case.

**An independent reading** (a reviewer, and a second one that tried to refute each finding) then found **six faults, all confirmed**. Five are fixed,
each with a test: the cutting of second ways **dropped one of the two parts of a molecule between two copies of a repeat**, and **dropped the part
between a repeat and its turned copy**, with no word (it now compares lengths and bases, as above); a limit of ways far over the number of reads ran
out of memory; one read going round a small circle counted as two reads for a link; and a file name with a comma could not be read (also in
`helixloom correct`). The sixth is a limit that remains (the read that goes round twice, below).

## What was measured

By the tests: each rule on hand-made overlaps, graphs and sequences with known answers; error-free reads of a 30 kb circle give that circle to the
base; a chimeric read is cut and joins nothing; two molecules give two circles; uncorrected reads close a stretch of 1,000 bases that no corrected
read covers.

**A sweep with a script that was not kept**: reads simulated from random genomes with the same chance of a substitution, an insertion and a deletion,
either strand, corrected by `correct`, assembled and joined; each contig measured against the genome (matching columns over all columns):

| genome | reads | errors | depth | contigs | length | identity |
|---|---|---|---|---|---|---|
| circle 30 kb | 3 to 4.5 kb | 12 % | 40× | 1 circle | 29,975 | 99.86 % |
| circle 30 kb | 3 to 4.5 kb | 12 % | 30× | 1 circle | 29,973 | 99.86 % |
| circle 30 kb | 3 to 4.5 kb | 12 % | 20× | 1 circle | 29,958 | 99.76 % |
| circle 30 kb | 3 to 4.5 kb | 18 % | 40× | 1 circle | 29,730 | 98.54 % |
| line 30 kb | 3 to 4.5 kb | 12 % | 30× | 1 line | 29,942 | 99.88 % |
| circles 20 and 8 kb | 3 to 4.5 kb | 12 % | 30× | 2 circles | 19,980 and 7,990 | 99.88 and 99.85 % |
| circle 28 kb, a 2 kb repeat twice | 3 to 4.5 kb | 12 % | 30× | 1 circle | 27,975 | 99.87 % |
| circle 100 kb | 4 to 6 kb | 12 % | 30× | 1 circle | 99,920 | 99.88 % |
| circle 50 kb, three genomes | 3 to 4.5 kb | 12 % | 12× | 1 circle each | 49,823 to 49,855 | 99.22 to 99.27 % |
| circle 50 kb, three genomes | 3 to 4.5 kb | 18 % | 20× | 1 circle each | 49,337 to 49,430 | 96.89 to 97.14 % |
| circle 42 kb, a 6 kb repeat twice, ten genomes | 2.5 to 3.75 kb | 12 % | 30× | 3 lines each | — | 99.8 to 99.97 % |
| circle 17 kb, a 4 kb repeat twice, three genomes | 2.5 to 3.75 kb | 12 % | 30× | 3 lines each | — | 99.8 to 99.98 % |

**The contigs come out about 0.1 % short at 12 % errors and up to 1.4 % short at 18 %**: they hold the corrected reads' bases, which lack a few more
bases than they have too many, and **nothing polishes them**. The 100 kb run took 18 seconds on a Mac under load, 15 of them correction. Simulated
errors fall at random places; **real nanopore errors do not**, so this is the best case.

## Not done, and not known

* **Never run on real reads**, never compared with NECAT, Flye or Canu.
* **Small genomes only**: reads, index and overlaps are held in memory, and every pair that shares enough is aligned, twice.
* **A repeat longer than the reads breaks the assembly**; the contig of the repeat holds one copy for all, and a contig that ends at a repeat can carry a
  few bases of the wrong side (7 in one measured case; under the 200 that may hang over).
* **A read that goes round a small circle more than once** (a concatemer, common with plasmids) holds all the other reads of that circle, which then
  lie inside it: the contig is that one read, linear, and not said to be a circle. In a pipeline file the `concatemer` step cuts such a contig to one
  turn (tried on a read of two turns), which is why the nanopore route has it. On the command line nothing does.
* Circles smaller than the ordinary reads, and mixtures of near-identical molecules, were not tried.
* A gap between joined contigs holds the bases of **one uncorrected read**, with its errors.
* **No polishing here** (`helixloom polish` does it: `docs/POLISH.md`), no scaffolds with gaps of unknown length, no GFA of the string graph, no window in the program.
* The answers of the pipeline step are cached by the step, its settings and the reads, not by the version of HelixLoom.

## Deliberate breakages

**The code was broken on purpose** in 102 places, one at a time, and all are caught now. A first round of 86 of them, run without the slower tests,
caught 61; one did not compile and was rewritten. Of the 24 that got through, the slower tests caught four (the order of reads by length, the number
of reads taken, a size with no letter, the fewest reads of a contig); the rest got new tests: nested covered stretches, the other strand's
coordinates in trimming, the identity level of a read under the average, the tolerance and direction of an edge said again, the order in which dead
ends and second ways are cut, where a contig begins and ends, the identity, the ends and the gap of an alignment that joins, links said again, one
way on, the count of reads left out and the order of joined contigs. The 16 not run in the first round were run then, and one more (the genome size in
the pipeline step) got a test. The code changed after the independent reading was broken again (in the 40 places of these fixes and the
association tool's together): all caught, a few only after more tests.
