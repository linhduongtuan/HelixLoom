# A tree from reads or assemblies: `helixloom mashtree`

A reimplementation of **mashtree** (Katz, Griswold, Morrison, Caravas, Zhang, den Bakker, Deng and Carleton, *Mashtree: a rapid
comparison of whole genome sequence files*, Journal of Open Source Software 4(44):1762, 2019). It makes a quick tree of genomes without
aligning them: each genome is cut down to a small sample of its k-mers (a MinHash sketch, as in **Mash**: Ondov et al., *Genome Biology*
2016), every pair of samples gives a distance, and the distances give a neighbour-joining tree.

**mashtree is GPL-3.0, and HelixLoom is MIT, so its source was not read.** This was written from mashtree's README and paper and from
the documentation of Mash (the Mash paper itself could not be opened). **Neither mashtree nor Mash was run**, so nothing here says the
numbers are theirs.

## Using it

```bash
helixloom mashtree --outtree tree.nwk --outmatrix distances.tsv genomes/*.fasta reads/*.fastq.gz
```

```bash
helixloom mashtree --bootstrap 100 --file-of-files names.txt > tree.nwk
```

A genome is one file:

* **FASTQ is raw reads.** Only k-mers that occur at least `--mindepth` times take part (default 5), which drops most sequencing errors.
  With `--mindepth 0` the depth is found for each file: k-mers are counted (a sample of about a million distinct ones for a large set) and
  the depth is the bottom of the first valley of the counts. It is taken as a valley only when the k-mers from it on hold at least 5 % of
  all occurrences; when there is none, every k-mer is taken and a warning says so.
* **FASTA, GenBank and EMBL are assemblies.** Every k-mer counts. In a GenBank or EMBL file every record must end with `//` and have a
  sequence: a file that is cut short is refused, not read in part.
* Which it is, is read from how the file begins, not from its name. gzip is read; **bzip2, zip and Mash `.msh` files are not**.

The tree is written as Newick to the standard output, or to `--outtree`. `--outmatrix` writes a square tab-separated table: a first line
of names, then a line for each genome. mashtree's documentation does not describe its table, so the layout is HelixLoom's own. Neither
output may be a file that the run reads, and the two may not be one file.

| Option | Default | Meaning |
|---|---|---|
| `--kmerlength` | 21 | length of a k-mer, 1 to 32 |
| `--sketch-size` | 10000 | hashes kept of each genome |
| `--mindepth` | 5 | reads only; 0 finds it from the counts |
| `--genomesize` | 5000000 | only for the warning that k is too short (chance shared k-mers above 1 %) |
| `--truncLength` | 250 | characters of a file name kept as the genome's name |
| `--sort-order` | ABC | the order the genomes are joined and listed in: `ABC`, `random`, `input-order` |
| `--bootstrap N` | | support from N more runs, each with another hash seed |
| `--jackknife N` | | support from N draws of half of each sketch |
| `--seed` | 42 | of the hash, the draws and a random order |
| `--numcpus` | all cores | threads (mashtree's own default is 1) |

## How it works

1. **Names.** The file's name without folders, `.gz` and a sequence ending (`.fasta`, `.fna`, `.fa`, `.fastq`, `.gbk`, `.embl` and a few
   others), cut at `--truncLength`. Spaces and characters Newick uses become `_`. Two genomes with one name are refused.
2. **Sketch.** A k-mer is the smaller of itself and its reverse complement; windows with a letter other than A, C, G, T (or U) are left
   out. Each k-mer is hashed to 64 bits by a mixing that cannot give two k-mers one value, and the `--sketch-size` smallest distinct
   hashes that occur often enough are kept. The result does not depend on the order of the reads.
3. **Distance.** The sketches of a pair are walked together through the smallest hashes of both, as many as the sketch size (or all,
   when both are smaller). With *j* the share of those that both hold, the distance is −ln(2*j*/(1+*j*))/*k*, 1 when nothing is shared.
4. **Tree.** HelixLoom's neighbour-joining (negative branch lengths are set to 0), unrooted, written with three branches at the top.

### Support

Both of mashtree's wrappers, as its documentation describes them; the numbers are written after the bracket of each inner branch, as the
percent of replicate trees that have **the same split** of the genomes into two sides.

* `--bootstrap N`: the whole run again N times, each with another hash seed. Every file is read again each time.
* `--jackknife N`: N times, half of each genome's sketch is drawn without replacement (rounded up). The distance from one genome to
  another counts the shared hashes that fall in its half, over half the number walked (rounded up), and a pair takes the mean of its two
  directions. This is this program's reading of "the denominator halved".

## Memory

An assembly in FASTA and a set of reads are read one record at a time; a GenBank or EMBL file is read whole. A sketch holds little. The
one exception: **until a set of reads has given `--sketch-size` k-mers that occur `--mindepth` times, every distinct k-mer is counted**,
so much sequence at little depth (a metagenome, or a very high `--mindepth`) takes memory in proportion to its distinct k-mers. Each
file being sketched at the same time (`--numcpus`) has its own counts.

## What differs from mashtree

* **The hash is not Mash's**, so a sketch, a distance and a tree are close to mashtree's but not the same.
* Neighbour-joining is HelixLoom's, not QuickTree's: ties and negative lengths may be treated otherwise.
* The valley rule for `--mindepth 0`, the leaf names, the matrix layout and the meaning of `--genomesize` are this program's choices.
* No `--tempdir` (nothing is written while it runs), no cache, no `.msh`, no bzip2 or zip, no Bloom filter.
* The default is all cores.
* No window and no pipeline step.

## What was checked

* The distance of the Mash tutorial's example (456 of 1000 hashes shared at k = 21 is 0.0222766).
* Simulated genomes with 0.5 % and 2 % of their bases changed give distances within a fifth of those shares.
* On genomes with a known history the tree has the right split, with full support by both ways; reads of 30 times depth with 0.5 %
  errors come within 0.001 of their own assembly (without the depth filter they do not).
* The sketch is compared with counting everything and sorting, in several orders; the same assembly written as FASTA, gzip, GenBank or
  EMBL gives one sketch.

**Never run on real data, never compared with mashtree or Mash.** Speed and memory on large collections were not measured.
