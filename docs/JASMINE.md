# Merging the structural variants of several VCF files, after Jasmine

`helixloom jasmine` merges the structural variants of several VCF files (of several samples, or of several callers) into one VCF that says,
for each variant, which inputs have it. It is plan 2.18 of `docs/ROADMAP.md`.

```
helixloom jasmine child.vcf mother.vcf father.vcf -o trio.vcf
helixloom jasmine --file-list samples.txt --min-support 2 --output-genotypes -o shared.vcf
```

The inputs may be gzipped. They are counted from 0 in the order they are named, and that is the order of `SUPP_VEC`.

## Where it comes from, and the licence

[Jasmine](https://github.com/mkirsche/Jasmine) is under the **MIT** licence (Copyright (c) 2019 Melanie Kirsche). Its Java source was read
for the rules; the program here is written new in Rust. The paper is Kirsche *et al.*, "Jasmine and Iris: population-scale structural variant
comparison and analysis", *Nature Methods* 2023, 20(3):408-417, [doi:10.1038/s41592-022-01753-3](https://doi.org/10.1038/s41592-022-01753-3).
**Jasmine itself was never run**: nothing says the two give the same file, and none of the paper's accuracy is claimed here.

## What it does

1. Each record is a **point**: its start and its length (start and end with `--use-end`; the two ends for a translocation).
2. Only records of one chromosome (or the same two), one type and the same strands are compared (`--ignore-type`, `--ignore-strand`).
3. Two records are **near enough** when their distance is within what both allow: half the length (`--max-dist-linear`), at least 100
   (`--min-dist`), and at most `--max-dist` when that is given.
4. The pairs are taken from the nearest one on, and their sets are joined **unless an input would then be in a set twice**
   (`--allow-intrasample` lifts this; `--centroid-merging` and `--clique-merging` ask more).
5. A set is written as the **line of its first record**, with `SUPP_VEC`, `SUPP`, `IDLIST`, the average and variance of its positions and
   the other keys Jasmine adds. The sets come in the order of their last records: **the output is not sorted by position**.

`--output-genotypes` writes a column for every sample of every input, `GT:IS:OT:DV:DR`. `helixloom jasmine --help` lists all options.

## As Jasmine does it, although it may surprise

* The least distance (`--min-dist`) wins over a smaller `--max-dist`.
* A caller that writes no `STRANDS` is not merged with one that does, unless `--ignore-strand`.
* The strands of a breakend without `STRANDS` are read from its brackets in a way that is not that of the VCF specification.
* With `--ignore-merged-inputs`, neither `IS_SPECIFIC` nor `SUPP_VEC_EXT`, `SUPP_EXT` and `IDLIST_EXT` of a set are brought up to date:
  the line keeps what its first record had.

## Where it differs from Jasmine (as its source of version 1.1.5 reads)

* `--use-edit-dist` takes 1 less the distance over the longer length (Jasmine takes the distance itself, so that equal sequences score 0);
  letters of either case are the same, and a pair too long to compare is refused.
* `--clique-merging` judges each pair by its own two distances (Jasmine reads those of two other records).
* An input that was merged before takes as many places in `SUPP_VEC_EXT` as its own vectors are long (Jasmine always takes one).
* The variances are worked out without overflow, and the `AVG_LEN` of an earlier merge is used without its sign.
* `AVG_LEN` is the mean of the lengths **without their signs**, with the sign of the line that is written: some callers write the length of a
  deletion without one (`helixloom severus` among them), and the signed mean of such a set is near nought.
* With `--ignore-type` or `--ignore-strand`, `END` and `SVLEN` of a line follow the type its record had. With `--normalize-type`, `OT` of a
  genotype is still that type; a colon in it is written as `_`, since it would split the column.
* `--k-jaccard` from 17 to 31 compares words of that length (Jasmine's whole numbers of 32 bits leave 1 to 15 bases of them).
* A breakend written from its other end is turned round before it is averaged also when both ends are on one chromosome.
* `VARCALLS` counts the `SUPP` of a record that has `SUPP` and no `VARCALLS` (Jasmine stops).
* A `DEL`, `DUP` or `INV` with no sequence, `SVLEN` or `END` is an error (Jasmine does not come to an end).
* With `--min-overlap` 0, inversions and duplications need not overlap.
* `CONSENSUS` is the sequence when it is made of bases (Jasmine never takes it).
* Brackets are read for the other chromosome and end before `ALT` is replaced by a symbol, and an `ALT` with brackets and no `SVTYPE` is a
  breakend (Jasmine makes it an insertion and the other end is lost).
* `IMPRECISE` is found wherever it stands in `INFO`, and an `INFO` of `.` is not kept before what is added.
* With `--normalize-type` a record that is none of the five types keeps its own; `SUPP` is declared a number even when the first input has
  no record; `--output-genotypes` writes no `FORMAT` column when no input has samples.

## Not built

Iris (refining insertion sequences with reads), the IGV screenshots, `dup_to_ins`, splitting, the preprocessing and postprocessing steps
run on their own, and numbers with suffixes (`10k`). Positions and lengths past 10^11 are refused. It is not a pipeline step.

A group with more than 50 million pairs near enough is refused: they are all held at once (Jasmine finds them as it goes). Their number grows
with the square of the samples that share a variant, so a cohort of some hundreds of samples can come to that limit; no cohort was tried.

## What was tested, and what was not

* VCF lines made by hand, rule by rule; variants moved a little in five inputs come together again, the same way on every run; and the
  VCFs of `helixloom severus` for two samples with five variants each (one of them shifted by 20 bases) merge variant by variant.
* **Never run beside Jasmine, and never on the VCF of Sniffles, cuteSV, pbsv or another caller.** Once, on made-up data, 5 files of 200,000
  records were merged in 12.5 s of processor time at about 0.6 GB of memory (about 1.5 GB with sequences compared and genotypes written);
  nothing larger was tried. All inputs are held in memory.
