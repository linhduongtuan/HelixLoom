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
  analysis: four models, chosen by BIC, then nearest-neighbour interchanges).
* **With `--tree`** the tree's shape is kept and its branch lengths and the model are fitted again for this alignment (all four models,
  the best by BIC). The tips must be the alignment's sequences, each once; a root of two branches is taken out first, as the likelihood
  treats trees as unrooted. A file of more than one tree is refused.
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
for each node, for the distinct columns only, 256 at a time, so that memory grows with the number of branches and not with the length of
the alignment.

## What was checked

* The probabilities of a four-tip tree agree with a separate sum over every state of both inner nodes (JC69, F81 and HKY85, with
  gaps and a column of gaps) to 1e-5, and add to 1.
* A tree drawn from another inner node gives the same probabilities at the same places; the chunk size (1, 7, 1000) changes nothing.
* Where the two tips of a clade agree, the clade's ancestor has their base in at least 98 % of 300 simulated columns.
* The command's refusals (no alignment, two, a bad probability, an unknown option, an output that is an input or named twice, a ragged
  alignment, two trees, wrong tips) and that nothing is written when one output cannot be.

**Not compared with PAML, IQ-TREE or RAxML, and never run on real data.** The transition probabilities used in the separate sum are the
program's own.

## Not built

* **Joint reconstruction** (the most probable *set* of states, which can differ from each node's most probable base).
* **Insertions and deletions**: a column gets a base in every ancestor when any sequence has one.
* **Rate variation between sites, and proteins or codons** (as in the likelihood code, DNA only).
* A window and a pipeline step.
