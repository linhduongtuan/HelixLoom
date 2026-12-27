# Ancestral sequences: `helixloom ancestral`

For each inner node of a tree, the probability of each base at each column of an alignment, given the alignment, the tree and a
substitution model: the *marginal* reconstruction of Yang, Kumar and Nei (*Genetics* 141:1641, 1995). It is written from that paper and
from the pruning algorithm that the likelihood code (`docs/TREES.md`) already uses; no program's code was read or run.

## Using it

```bash
helixloom ancestral alignment.fasta > ancestors.fasta
```

```bash
helixloom ancestral --tree tree.nwk --tree-out named.nwk --probabilities states.tsv --min-probability 0.9 alignment.fasta
```

* **ALIGNMENT** is aligned DNA as FASTA, every row the same length. Gaps and ambiguity codes count as unknown data.
* **Without `--tree`** the maximum-likelihood tree of the alignment is found first (the same search as the *Maximum-likelihood tree*
  analysis: four models, chosen by BIC, then the stochastic nearest-neighbour search of `docs/TREES.md`).
* **With `--tree`** the tree's shape is kept and its branch lengths and the model are fitted again for this alignment (all four models,
  the best by BIC). The tips must be the alignment's sequences, each once; a root of two branches is taken out first, as the likelihood
  treats trees as unrooted. A file of more than one tree is refused. The file's lengths are only where the fitting starts: the tree is
  gone over until a round gains less than 0.001 in log-likelihood (10 rounds at the most, which sequences that are nearly random can
  use up while still gaining). A length of 0 or less starts at 0.000001
  (from 0.1 when every length is 0); one that is not written, above 5 or not a number starts from 0.1. Where a node has more than three neighbours
  the fit can stop short of the best lengths, and the file's lengths can then change the answer.
* The inner nodes are named `Node1`, `Node2`, … in the order the tree is read from its root; a sequence named like that is refused.
  Their sequences are written as FASTA to the standard output (or `--out`). The model, the number of nodes and the tree with its inner
  names go to the standard error; `--tree-out` writes the tree as Newick.
* A column in which no sequence has a base is `-` in every ancestor. `--min-probability P` writes `N` where the most probable base has a
  probability below `P`.
* `--probabilities FILE` writes one line for each node and each column that has a base: the node, the column (from 1) and the
  probabilities of A, C, G and T. It is large for a big alignment (a line for each node and column), which is why it is asked for.

## How

The likelihood of the data given base `s` at inner node `n` is the product, over the neighbours `c` of `n`, of the sum over bases `x`
of `P(s→x; t_c) · L_c(x)`, where `L_c(x)` is the likelihood of what lies beyond `c` and `t_c` the branch length. The probability of
`s` is `π_s` times that, divided by its sum over the four bases. The model is reversible, so the answer for a node does not depend on
where the tree is rooted (a test draws one tree from two roots). What lies beyond each end of each branch is worked out once, not once
for each node, for the distinct columns only, 256 at a time, so that this working memory grows with the number of branches and not with
the length of the alignment. **The answers are kept for every inner node and distinct column**, 16 bytes each, whether or not
`--probabilities` is asked for: 1,000 inner nodes and 100,000 distinct columns are 1.6 GB. A likelihood that becomes very small has its
logarithm kept aside until every neighbour of the node is multiplied in, so that a large tree does not run out of small numbers (the
same in the likelihood tree on the processor).

## What was checked

* The probabilities of a four-tip tree agree with a separate sum over every state of both inner nodes (JC69, F81 and HKY85, with
  gaps and a column of gaps) to 1e-5, and add to 1.
* A tree drawn from another inner node gives the same probabilities at the same places; the chunk size (1, 7, 1000) changes nothing.
* Where the two tips of a clade agree, the clade's ancestor has their base in at least 98 % of 300 simulated columns.
* The command's refusals (no alignment, two, a bad probability, an unknown option, an output that is an input or named twice, a ragged
  alignment, two trees, wrong tips) and that no output is touched when one is a folder, has no name, or cannot be made beside its
  place. (An output that is locked in its place is only found at its turn, with those before it written.)
* A star of 1,000 tips has the log-likelihood worked out by hand and its centre the tips' base, and 500 A with 300 C on one node give
  the same in either order; a chain of 700 tips has a likelihood below the least number there is, the same from any branch tried. A
  seven-tip tree started from lengths of 0, below 0, 0.001, 4.9, 1e20, infinite or not a number is fitted to the same likelihood within
  0.01. Trees larger than these were not tried.

**Not compared with PAML, IQ-TREE or RAxML, and never run on real data.** The transition probabilities used in the separate sum are the
program's own.

## Not built

* **Joint reconstruction** (the most probable *set* of states, which can differ from each node's most probable base).
* **Insertions and deletions**: a column gets a base in every ancestor when any sequence has one.
* **Rate variation between sites, and proteins or codons** (as in the likelihood code, DNA only).
* A window and a pipeline step.
