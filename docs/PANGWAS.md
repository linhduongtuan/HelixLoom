# Genes that go with traits, after Scoary

`helixloom pangwas` (also `helixloom scoary`) asks, for each gene of a pan-genome and each trait of a set of isolates, whether the gene goes with
the trait, and whether that still holds when the isolates' relatedness is taken into account. It is the stage "Pan-genome-wide association" of
`docs/ROADMAP.md` 2.11.

```
helixloom pangwas -g gene_presence_absence.csv -t traits.csv -o results
```

**The gene table** is what Roary writes (`gene_presence_absence.csv`): one gene on each line, the isolates in columns from the fifteenth (`-s 15`;
4 for Panaroo's table, 2 for an `Rtab` file with `--delimiter tab`). An isolate lacks a gene where its cell is empty, `0` or `-`; anything else
means it has it. **The trait table** has the isolates as rows and the traits as columns, with `1`, `0`, and `NA`, `.` or `-` where a trait was not
measured; its first cell is not read. An isolate of the gene table with no row has no values; an isolate of the trait table that the gene table
lacks is an error. For each trait `TRAIT.results.csv` is written to the folder of `-o`.

## Where it comes from, and the licence

Scoary (Brynildsrud, Bohlin, Scheffer and Eldholm, *Genome Biology* 2016, 17:238) is under the **GPL, version 3**, and HelixLoom is MIT, so
**none of its source was read or copied**. This is written from its README (read on 29 November 2026), its paper (the open copy, PMC5124306) and the
paper's erratum (which only changes a phrase of the introduction). The pairwise comparisons are those of Read and Nee (1995) and Maddison (2000) as
the paper describes them; those two papers were not read. **Scoary was not run**, so nothing says the numbers are the same, and the paper's
measurements of power are not claimed here.

## What it does

For each trait, over the isolates that have a value for it:

1. A gene that all of them have, or none, is left out (it says nothing). With `--collapse`, genes that are in the same isolates become one, their
   names joined with `; `.
2. The 2 x 2 table of each gene, its sensitivity and specificity (in percent), its odds ratio, **Fisher's exact test** (two-sided: of all tables
   with the same margins, those no more likely than the one found), the **Bonferroni** and **Benjamini-Hochberg** values over the genes tested.
3. The genes that pass the naive filters (`-c I`, `B`, `BH`) are looked at on a **tree**: the one you give (`-n`, Newick), or UPGMA of the share of
   genes in which two isolates differ (written with `-u`).
4. **Pairwise comparisons**: pairs of isolates that differ in both the gene and the trait, chosen so that the paths between the isolates of the pairs
   share **no branch**. The most such pairs there can be; then, among the ways to take that many, the most that go with the association (gene and
   trait together, when the odds ratio is 1 or more; apart, when under 1) and the most that go against it. The **best** and **worst** p values are
   two-sided binomial tests against a half of the most and of the fewest supporting pairs.
5. With `-e N`, the trait's labels are **permuted** N times for each gene that passes: the share of supporting pairs of each relabelling that
   reaches the observed one gives `(r + 1) / (N + 1)` (North, Curtis and Sham 2002). Each relabelling is read in its own direction, as the observed
   data are (see below).
6. The genes are sorted by Fisher's p value, then by the best pairwise p value; `-m` keeps the best.

The count of pairs is this program's own walk up the tree (the paper names the algorithm and does not write it): up the branch above a node at most
one path goes on, so a node is summed up, for each kind of isolate that could be waiting for a partner on that path, by the best count below it.
A node with more than two branches is taken as written: pairs may pass through it, each on branches of its own (so on a star every pair of isolates
can be taken, as the paper says a star tree should behave).

## Options

`-g`, `-t`, `-o`, `-s` (15), `--delimiter` (`,`), `-c` (`I`; also `B`, `BH`, `PW`, `EPW`, `P`), `-p` (0.05; one for all of `-c` or one each),
`-e`, `--seed`, `-m`, `--collapse`, `--no_pairwise`, `-n`, `-u`, `-r` (a file naming the isolates to analyse). The columns of the results are those
that Scoary's README lists, in its order; the pairwise and permutation columns are empty when not worked out.

## Choices that are this program's

* **The permutations take the direction of each relabelling from that relabelling.** The paper names the statistic with the pairs of one kind (gene
  and trait together) and the README speaks of "supporting" pairs. Taking the direction from the observed data and holding it for the relabellings,
  as the first version here did, lets chance pass too often: on made-up unrelated genes and traits (2,000 trials of 99 permutations) 7.1 % of genes
  passed 0.05 with 40 isolates and 9.6 % with 128. With the direction of each relabelling, 3.3 % and 4.8 % did.
* `-c P` keeps a gene whose empirical value is **at or under** the cut-off. The README also says that these values "should be interpreted at both
  tails"; its example and the paper use one tail, and a gene that goes against the trait is judged here like one that goes with it.
* **`-c EPW` asks the whole range** from the fewest to the most supporting pairs to pass: a range that holds a half has p values up to 1 in it and
  fails, even where the two ends pass. The columns `Best_pairwise_comp_p` and `Worst_pairwise_comp_p` are the two ends, as the README describes
  them. How Scoary filters such a range is not known.
* The pairwise p values are two-sided, so `PW` and `EPW` can pass a gene whose pairs go **against** the direction of its odds ratio (the README
  describes this); `Max_supporting_pairs` shows it.
* All N permutations are done for every gene that reaches them (the README says Scoary stops early for dull genes). `--seed` sets them; the answer
  does not depend on the number of cores.
* The tree is made from all the isolates of the (restricted) table; an isolate without a value for a trait is passed over on it.
* The results are named after the trait with letters, digits, `.`, `_` and `-` only, cut at 200 characters, with no time stamp; two traits that
  would make the same file get `_2`, `_3`.
* Fisher's p value and its two corrections are worked out as logarithms, so that in thousands of isolates a p value too small for a computer's
  numbers (under 1e-308) is still written (as `3.2e-330`) and still sorts.

**One difference from the paper that is known**: the first row of its Table 1 gives a range of pairwise p values of 0.0156 to 0.1093 for one gene.
Those are two-sided binomial values of 7 of 7 pairs and of 8 of 10, so they are not the best and worst picking of one number of pairs, which is what
the paper's text and this program do. The data of that table are not at hand, so what Scoary 1.6.3 computed there cannot be told.

## What was measured

By the tests: Fisher's test against hand-worked tables and the paper's example (2.8E-6); the binomial test against the paper's values (7 of 7,
6 of 7, 10 of 10); Benjamini-Hochberg by hand; the trees of the paper's Figures 2 and 3; **the count of pairs against every way of taking pairs on
3,000 random trees** of 2 to 9 isolates with nodes of 2 to 5 branches; a made-up lineage gene that passes Fisher's test and fails the pairwise one
while a gene that changes many times passes both; each filter at its cut-off; the permutation value where it can be worked by hand (five of six
relabellings); the tables read, with what is refused; the command on files.

**The code was broken on purpose** in 106 places, one at a time: 101 were caught at the first run. Of the five that got through, one was a branch that
did nothing (an infinite odds ratio already prints as `inf`; removed) and four got tests (names with spaces, a tree distance over more than 64
genes, the best p value when not every pair supports, a shuffle that did not make every order). All 105 that remain were caught.

**An independent reading** (a reviewer, and a second one that tried to refute each finding) found **seven faults, all confirmed and now fixed**, each
with a test: `-c EPW` passed a gene whose range of pairs held a half; the permutations let chance pass too often (above); p values too small for a
number came out as 0 and lost their order; a very long trait name stopped the run; a table with old Mac line ends was refused; a delimiter that is
in a column name split the header; and the message for an unclosed quote named the wrong line. The fixed code was broken on purpose again (in the 40
places of this and the assembler's fixes together): all caught, a few only after more tests.

A walk of a tree of 1,000 isolates took about 0.3 ms on a Mac (a throwaway program), so 1,000 permutations cost about 0.3 s for each gene and core.

## Not done, and not known

* **Never run on real data**, and never compared with Scoary.
* No window in the program; no reading of VCF (`vcf2scoary`) or LS-BSR output; no writing of the reduced gene table (`-w`); no `--threads` (all cores
  are used).
* The UPGMA tree takes time with the cube of the isolates: some seconds for a few thousand.
* The internal tree is only as good as gene presence is for a phylogeny; Scoary's README advises giving a tree made from the sequences.
