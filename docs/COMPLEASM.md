# How complete is an assembly: `helixloom compleasm`

For each gene of a **BUSCO lineage** (the genes that nearly all species of a group have, once), says whether a genome assembly has it
whole once (**S**), in more than one copy (**D**), in part (**F**), in parts at different places (**I**) or not at all (**M**), and
adds up the shares. The method is that of **compleasm** (Huang and Li, *Bioinformatics* 39(10):btad595, 2023), which does it faster than
BUSCO by aligning the lineage's proteins to the genome with miniprot, keeping the alignments that the gene's HMM profile confirms and
calling each gene from what is left.

**compleasm is Apache-2.0**, so its README, its paper and its source were read, for the rules (below) and the file formats; the code is
written anew (`CREDITS.md`). **Two things are not compleasm's:** the alignment of proteins to the genome across introns is this
program's own (`src/seq/spliced.rs`; miniprot, MIT, was not read, and it is not needed), and the two-protein rules below are left out.
**It has not been run on a real genome or a real BUSCO lineage, and it was never compared with compleasm, miniprot or BUSCO.**

## What it needs

* A **lineage dataset** from busco-data.ezlab.org, unpacked: a folder whose name ends in `_odb10`, `_odb12` or `_odb12.2` and that holds
  `scores_cutoff`, `refseq_db.faa` or `refseq_db.faa.gz`, `hmms/` and (odb10, odb12.2) `lengths_cutoff`. Nothing is downloaded by this
  program. The columns of `scores_cutoff` and `lengths_cutoff` were taken from compleasm's source and **were not checked against a real
  lineage**.
* **HMMER 3's `hmmsearch`** (a program of its own, BSD): found on the PATH or in Homebrew's folders, or named with `--hmmsearch`
  (`brew install hmmer`, `conda install -c bioconda -c conda-forge hmmer`). It was run for the checks below as HMMER 3.4.
* Memory: the six frames of the genome are indexed, **about 8 bytes for every base** (a 100 Mb genome: about 0.8 GB), and the genome
  itself is held as well. The number printed before the work starts is that of the index alone, worked out. Measured once, on a random
  genome of 30 Mb and one protein: a peak of 289 MB (253 MB were printed) and about 2 seconds, most of it the index; how long a whole
  lineage takes on a real genome was not measured. A genome of 1.2 Gb or more is refused.

## Using it

```bash
helixloom compleasm --lineage ~/busco/fungi_odb12 --out compleasm_out genome.fasta
```

The summary goes to the standard output and to `summary.txt`, which has two comment lines (the program and the lineage dataset) above the
counts. The numbers here are made up, to show the layout:

```
# helixloom compleasm 0.2.0, after compleasm (docs/COMPLEASM.md)
# The lineage dataset is: fungi_odb12 (Odb12, 758 genes)
## lineage: fungi_odb12
S:92.08%, 698
D:1.32%, 10
F:2.77%, 21
I:0.40%, 3
M:3.43%, 26
N:758
```

| Option | Meaning |
|---|---|
| `--lineage DIR` | the dataset's folder (required) |
| `--odb odb10\|odb12\|odb12.2` | the release, when the folder's name does not say; it changes how long a gene must be to count as whole |
| `--out DIR` | where the files go (default `compleasm_out`) |
| `--retrocopy` | a gene is Retrocopy (**R**) when one complete copy has introns and another has none; without it these are duplicated |
| `--max-intron N` | the longest intron looked for, 100 to 10,000,000 (default 100000) |
| `--hmmsearch PATH` | the program |

`--` ends the options (for a genome whose name begins with `-`). The lineage and the memory are printed at once, before the work, and the
output folder is made then too, so one that cannot be made, or a report's place that holds a folder, is found out before the long
part. Contigs of one name are refused, as the reports say where a gene is by the contig's name. A lineage without `lengths_cutoff` is
warned about: a gene then counts as whole when 80 % of its profile is covered.

Files, in the layout of compleasm: `OUT/summary.txt`, and in `OUT/<lineage>/`: `full_table.tsv` (gene, status, contig, start, end,
strand, score, the length of the profile covered, identity, the share of the profile covered, frameshifts, the reference protein, the
exons as `start_end_strand` joined by `|`; `Missing` genes have two fields), `full_table_busco_format.tsv` (the status is `Complete`
for a single copy and `Fragmented` for an interspaced gene, as BUSCO's table has it) and `detected_genes.gff` (an `mRNA` and its `CDS`
lines for each copy, the phase of each counted along the gene, so from the other end on the reverse strand). Coordinates are counted from 1 and include both ends. Files of an earlier run in the folder are replaced; the genome
is never written over.

## The rules

From compleasm's source and README. **The size of a hit** is the length of the profile it covers (the union of the stretches of the
profile that the domain lines of `hmmsearch` give, each counted as `to - from`), or, for odb12.2, the length of the translated alignment.

* A hit is **whole** when its size is at least: odb10 with an entry in `lengths_cutoff`, the mean less two spreads; odb12 and odb12.2
  with an entry, the least of 90 % of the median, the median less the smaller of 25 and two spreads, and 80 % of the profile; with no
  entry, 80 % of the profile.
* A gene's hits are those of the **reference protein of the best hit**, and only those that **score** at least the gene's entry in
  `scores_cutoff` against its profile (the score of the whole sequence).
* No hit: **M**. One hit: whole is **S**, not whole is **F**. Several: none whole is **F**; one whole is **S**; more than one whole is
  **S** when they all lie on one contig and their spans touch or overlap (a shared coordinate is enough), otherwise **D**, or **R**
  with `--retrocopy` when exactly one has introns and at least one has none.
* **F becomes I** when the parts, kept once for each stretch of the protein and of the genome they cover, add up (the length of the
  protein covered times the identity) to more than the best part alone.

**Left out: the two-protein rules.** compleasm, when the two best hits belong to different reference proteins and are close in score,
calls the gene from both proteins' alignments with a margin of 0.5 on their lengths. Here the best protein alone is judged. Genes that
compleasm would call from two proteins may be called differently. (Its `record_1st_2nd_gene_label` also has a branch that returns
nothing when both proteins are retrocopies; that is not copied.)

## The aligner (`src/seq/spliced.rs`)

The idea is miniprot's (Li, *Bioinformatics* 2023); the code is not. **It was compared with no other program**, only with genes made up
for the tests, and it is the part of this stage most likely to differ from compleasm's numbers.

1. The genome is read in all six frames, and every word of five amino acids (six for genomes above 150 Mb) is indexed with where it starts.
2. The words of a reference protein that stand in the genome are *anchors*. Anchors that follow each other in a gene are *chained*:
   the same diagonal is free, a small insertion or deletion costs a little, a frameshift more, an intron a price that grows slowly with
   its length (up to `--max-intron`).
3. Each chain becomes exons. Between two pieces of the chain the intron is put where the residues on both sides (BLOSUM62), the residue
   the intron splits (read from the bases on either side) and the splice sites (`GT` ... `AG`, less for `GC`) score best, to the base;
   both ends are extended while the score does not fall by more than 25. A stretch of the protein of ten residues or more that the chain
   leaves out is searched for an exon that no word anchored, on diagonals between the neighbours (and up to 3 kb past either end, or
   `--max-intron` when that is less), and
   one is taken when its ungapped score is higher than chance would give over that many places (an expected 0.05 such). The search
   covers the diagonals of at most 50,000 bases between the neighbours, so a piece that lies further from the next than that is not
   searched for exons between them.
4. A protein's alignments at several places are its copies: one whose span (from its first exon to its last, introns included, on either
   strand) is more than half over a better one's is dropped, and one that covers the same residues elsewhere is kept when it scores at
   least 95 % of the better. Introns are not charged in the score, so that a gene
   and its copy without introns score alike.

On genes made up for the tests (1 to 6 introns, 200 to 600 residues, introns of 40 to 1,540 bases, both strands, a reference that
differs by random substitutions), every intron was found in 42 of 42 genes with an identical reference, and when last measured in 41 of
42 with 20 % of the residues changed, 34 of 42 with 35 % and 13 of 42 with 50 %; of the introns found, 99 % of the boundaries were exact
at 20 % and 95 % at 35 %. **A test guards only floors** (all 42 and 99 % of the boundaries with an identical reference; at least 38
and 95 % at 20 %; at least 28 and 90 % at 35 %); the figures at 50 % were not guarded. **Limits:** an exon shorter than about twelve residues is often missed, so a gene can come out shorter than it is; a
protein that shares no word of five residues with its gene is not found, so a distant lineage will call genes missing that compleasm
finds; an insertion in the protein of more than 40 residues breaks the alignment; no protein is aligned on both strands at once;
exons are told from small insertions by the length of the gap (30 bases) and the splice sites only for where to cut. How long it takes on a
real genome was not measured.

## What was checked

* The rules of the classes, one by one, by hand-worked cases: the size a hit must have for each release at and either side of the limit,
  single and fragmented hits, copies on one run of the genome and apart, retrocopies, interspaced genes, the order of the hits not mattering.
* The reading of `lengths_cutoff`, `scores_cutoff` and the folder, and of the table of `hmmsearch` (domain stretches merged, wrong lines
  refused with their number); the choice of the best protein and the cutoff.
* The aligner on made-up genes, to the base for three introns in the three phases on both strands, a frameshift, a second copy, a gene
  that is not there, and 42 genes of random structure at four divergences (above).
* **A whole run** on a made-up genome with a gene of each kind (one copy, one on the reverse strand, a part of one, two copies, one
  that is not there, a copy with and one without introns), called as it was made: S, S, F, D, M and R, with a stand-in for `hmmsearch`
  and again, by a test left out of the usual run (`cargo test --bin helixloom -- real_hmmsearch --ignored`), **with HMMER 3.4's real
  `hmmbuild` and `hmmsearch`** on profiles built from the reference proteins: the same calls.

* Edge inputs by hand, with HMMER 3.4: relative paths for the lineage, the genome, the output and `hmmsearch`; `--lineage .`; an empty
  genome, a header only, all N, lower case, CRLF, gzip; an output folder under a file; a genome named like an option; CRLF in
  `scores_cutoff`; reference proteins that are empty, one residue long or end in `*`. None crashed; each gave its call or an error that
  names the cause.

**Not checked:** a real genome; a real BUSCO lineage (the files' columns are from compleasm's source); agreement with compleasm,
miniprot or BUSCO on any data; speed and memory beyond the one 30 Mb random genome above.

## Not built

* The two-protein rules; compleasm's protein mode (a protein file in place of a genome); `--autolineage` (needs SEPP); `--library_path`
  and the downloading of lineages; the options `--min_diff`, `--min_rise`, `--min_identity` and `--min_length_percent`.
* The files `gene_marker.fasta` and `translated_protein.fasta`, and the run's working folders; resuming a run.
* A window, a pipeline step and a workstation job.
