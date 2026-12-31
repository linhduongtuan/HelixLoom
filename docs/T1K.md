# Genotyping HLA and KIR genes from reads, after T1K

`helixloom t1k` calls the alleles of the genes of a family that has many, very alike alleles (HLA, KIR) from sequencing reads (RNA-seq, whole-exome or whole-genome), after
T1K (Song, Bai, Liu, Li and Li, *Genome Research* 2023, 33(6):923-931, doi 10.1101/gr.277585.122, PMID 37169596). Reads that may belong to the genes are picked out, each
is put on every allele it fits, the abundance of each allele is worked out by expectation-maximisation, and the alleles of each gene are chosen and given a quality.

**Licence.** T1K (github.com/mourisl/T1K) is under the MIT licence, as HelixLoom is, so its source was read: **by page fetches, nothing of it was cloned or downloaded**,
and none of its text was pasted into this program, which was written anew in Rust. Its copyright (2021, Li Song, Bo Li and Heng Li) is kept in `CREDITS.md`.
T1K was **not run**, no agreement with it is claimed, and no allele database was downloaded.

## Use

```
helixloom t1k -f hlaidx_rna_seq.fa -1 reads_1.fastq.gz -2 reads_2.fastq.gz -o sample --preset hla
helixloom t1k -f kiridx_dna_seq.fa -u reads.fastq -o sample --preset kir-wgs --od results
```

The allele file is a FASTA file whose names are `GENE*ALLELE` (the way `t1k-build` writes them, or IPD-IMGT/HLA and IPD-KIR sequences named so): the gene is what comes before
the `*`. A header may carry the exons of the allele after its name, as a count and then the first and last base of each, all integers (`>HLA-A*01:01:01:01 8 0 69 70 …`);
a header with any other text there is read as a name only. Reads are FASTA or FASTQ, gzipped or not.

| written | holds |
|---|---|
| `PREFIX_genotype.tsv` | a line for each gene, with no header: the gene, the number of alleles called (0, 1 or 2), then for each of two alleles the allele series (the name up to the digits that are kept), its abundance and its quality (`.`, `0`, `-1` where there is none), then the other alleles that fit, each `series;abundance;quality`, joined with `|`. Alleles the reads cannot tell apart are joined with commas |
| `PREFIX_allele.tsv` | up to two full allele names for each gene, with the quality |
| `PREFIX_aligned.fa` | the reads that fit an allele (`_aligned_1.fa` and `_aligned_2.fa` for pairs) |
| `PREFIX_candidate.fq` | the reads picked out first (`_candidate_1.fq`, `_candidate_2.fq`), unless `--noExtraction` |

Options are T1K's names: `-f`, `-1`, `-2`, `-u`, `-o`, `--od`, `-s` (least similarity, 0.8), `--frac` (0.15), `--cov` (1), `--crossGeneRate` (0.04), `-n` (2000), `--alleleDigitUnits`,
`--alleleDelimiter`, `--preset`, `--relaxIntronAlign`, `--noExtraction`, and `-t` (accepted, ignored: one thread). `helixloom t1k --help` has the text. The command does not write
over a file that is an input.

## What is done

1. **Candidate reads** (T1K's `fastq-extractor`): a k-mer index of the alleles (k from the total length, at least 9), reads with a low-complexity run left out, a read kept when it has
   enough seed hits on one allele with enough of its length (a pair is kept when either mate is).
2. **Assigning a read to alleles**: seeds of the k-mers of the read (both strands), chained into overlaps with an allele (at least three hits on one diagonal band, increasing on both
   sequences), extended to the whole read by banded affine alignment (+2 match, −2 mismatch, an N matches, gap open −4, extend −1, band 5), the similarity and a count of matching
   bases, and the alleles within 10 of the best kept. Mates are paired when they fit the same allele on opposite strands facing each other; a mate that dangles off an allele or a pair that
   is cut short is dropped. With `--relaxIntronAlign` a difference inside an intron is not counted.
3. **Read groups**: the fragments are grouped by the alleles they fit (T1K's equivalence classes), with a weight that falls as the similarity falls (1, 0.5, 0.1, 0.01, in steps of
   (1 − `-s`) / 4 below 1, but at least 0.01: 0.05 wide at the default 0.8, 0.01 wide at 0.97), a tenth for a read with an N and a half for one in an intron.
4. **Abundance**: expectation-maximisation over the classes, accelerated with SQUAREM, with the likelihood filter of alleles that no class needs; every ten rounds the alleles of a series that has less than
   half of `--frac` of the gene's main series are masked, and the share of another gene taken for noise is `--crossGeneRate`.
5. **Choice**: the two alleles of each gene are chosen from the classes, the series of the second is checked against what the first leaves unexplained, genes with more than two series
   are refined by searching for the pair that covers the reads best, and a quality from 0 to 60 is worked out from the upper tail of the normal distribution of the difference of square roots
   of the abundance from the abundance expected by chance (0 when the abundance is under `--cov`).

## What is this program's own, and not T1K's

- Reads and alleles are upper-cased and every base that is not A, C, G or T becomes N (T1K does not say what happens to them).
- "Every read group of the class is covered" is a yes or no here; T1K compares sums of weights as floating point numbers for equality.
- Where T1K would divide 0 by 0 (a norm of nothing in the EM, the similarity of a gene with a very short consensus) a guard gives 0.
- Exons are read from a header only when the whole comment is integers.
- An explicit `-s` overrides a preset's.
- The quality of every assigned fragment is taken as the same, so the filter on mapping quality that T1K has is a no-op; and the merge of reads that end at different places takes the
  longer end.
- The k-mer length of the genotyper (11) and the length used to compare genes (31) were not read with certainty from the source.
- An exon in a header that is backwards, negative or larger than about a billion is dropped (T1K has no check); the first integer is skipped and a last odd one left out, as T1K does.
- A name with no `*` is refused (T1K would make a gene of every allele); the headers of IPD-IMGT/HLA and IPD-KIR files have the name in the second word and need rewriting.
- Options are checked for range (`-s` 0 to 1, `--frac`, `--cov` and `--crossGeneRate` 0 or more, `--alleleDigitUnits` -1 or 1 and up, one character for `--alleleDelimiter`); a value that starts with `-` is not taken as a
  name. The reads and alleles are held in memory (a whole-genome sample needs a machine for it). The mates of a pair are the reads at the same place in the two lists: only the numbers of reads are compared.
- `_aligned*.fa` holds the reads that were used. `_candidate*` is FASTA (`.fa`) when the reads have no qualities. The files are written one after the other once the work is done, so a failure part-way
  can leave some of them from this run beside others from an earlier run with the same prefix. A hard link to an input is not seen by the check that no output is an input.
- `_allele.tsv` can list a second allele of a series already chosen with a quality of -1, by the rule traced from T1K's source (not seen run).
- No threads.

## Checked

On made-up genes only. A gene is a random sequence of 600 bases with one to three alleles that differ at sites 60 bases apart; reads of 100 bases (and pairs from fragments of 300) are cut from a
chosen genotype on either strand with 0.5 % substitutions. A heterozygous gene comes out as two alleles with quality 60, a homozygous one as one and an empty second, several genes of one
reference are called each from its reads and a gene without reads as 0, six reads of a third series among 400 are left out, pairs give the same genotype as single reads, alleles the reads cannot tell
apart are reported together, a difference in an intron counts against an allele unless `--relaxIntronAlign`, an N in an allele does not stop the rest being read. **Four changes were made on purpose, one at a time, and a test failed each time**: a rare allele not dropped, mates
facing the wrong way, the relaxed count unused, the bases a read overhangs not credited. The other rules (the weights, the SQUAREM step, the refinement search, the quality) have a test on the result only.

## Not done

- **Never run on real reads or on real IPD-IMGT/HLA or IPD-KIR data, and never compared with T1K's output.** The accuracy of the paper is not reproduced here, and nothing in this program says how it behaves on
  real alleles of 10 kb with many near-identical copies, on real read errors, or on the real HLA names.
- `t1k-build` (making the allele file from the `.dat` files of IPD), BAM input (`-b`, `-c`), interleaved files (`-i`), barcodes and single cells, the analysis of new variants (`analyzer`, VCF), `--alleleWhitelist`,
  `--outputReadAssignment`, the abundance file (`-a`), `--stage`, `--skipPostAnalysis`, `--squaremMinAlpha`, read ranges, the copy number of KIR genes (`t1k-copynumber.py`), threads. The ones that change the
  work are refused with a message rather than ignored.
- Parts of T1K's source that were not read: the analyzer (new variants), the barcode corrector, the BAM extractor, the inside of its read reader, and the exact order in which a preset and an explicit `-s` meet.
- A window in the desktop or web app, a workstation job, a pipeline step.
