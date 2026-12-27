# Trees: drawing, annotations and editing, after FigTree and TreeGraph 2

Asked on 20 November 2026: to improve the tree drawing with what FigTree and TreeGraph 2 do. Both are published under the GNU General
Public Licence, so **neither one's source code was read**: the features were taken from what their documentation, tutorials, change
logs and the TreeGraph 2 paper (Stöver and Müller, *BMC Bioinformatics* 2010) say a person sees and does, and written here from those
descriptions. Where the documentation does not give a rule, the rule is this program's own and is said so below.

The **Trees** page does all of it; the example tree and any tree the Phylogeny page estimates work as before.

## Opening trees, with their annotations

*Open Newick or NEXUS…* (or paste) reads Newick and NEXUS, with the `translate` table of a NEXUS file. What a program writes in square
brackets after a node, `[&posterior=0.98,height_95%_HPD={0.5,1.5},rate=1.2]` (the way BEAST's TreeAnnotator, MrBayes and FigTree write
it), is kept: a number, a range in braces, a word in quotes. `[&R]`, `[&U]` and NHX comments are no annotation. A tree from BEAST shows its
`posterior` beside the inner nodes at once.

*Save NEXUS…* writes the tree with those annotations again; *Save Newick…* writes it plain.

An annotation belongs to the branch above the node. When the root is moved the branch carries what is written on it.

Annotations are kept for the session, not in the results the program keeps between sessions (those keep the tree itself).

## Layouts

Phylogram, cladogram and circular as before, and **Radial**: the unrooted layout of Felsenstein's equal-angle method. Each branch leaves its
parent in the middle of a share of the circle as large as the share of the tips below it; branch lengths are to scale and the root is in the
middle. (FigTree has a layout of that name; its drawing was not compared.)

## What the annotations look like

*Annotations* on the left:

* **Colour branches by** any annotation. A number is coloured along a gradient from its least to its greatest value (violet, green, yellow),
  with a scale in the corner; anything else gets a colour for each different value, with a list of them.
* **Widen branches by** a number: from one to four times as wide.
* **Node shapes by** an annotation: a disc on every node that has it, larger for a greater number.
* **Bars across nodes**: an annotation that is a range of heights (a 95 % HPD interval) is drawn as a bar across the node on a phylogram. The
  range is taken as a height *before the tips*, which is how BEAST writes it.
* **Beside the inner nodes**: any number of annotations, and the node's own label, joined with slashes (`0.98/92`). Whole numbers are written
  whole, others to two decimals.
* **Colour tip names like their branches**.
* Hovering over a node lists everything written on it.

## An axis

*Axis*, for the phylogram: ticks at round numbers under the tree, as *distance from the root*, as *time before the tips* (0 at the tips), or as
*dates* (the tips at a date you give, the units per branch length given). Lines can run up from the ticks. This is FigTree's time scale and
scale axis in the three forms the documentation describes; the details (defaults, how it rounds) are this program's.

## Clades

Click a node, then:

* **Collapse to a triangle** (FigTree's cartoon): the clade becomes one triangle, as tall as its number of tips needs (more tips, taller, up
  to a limit), labelled with its tips; the card still lists every tip's name. *Expand* puts it back.
* **Highlight** with one of eight colours: a block of colour behind the clade on a rectangular tree, the clade's lines in that colour on a
  round one.
* **Rotate** (turn the branches of the node round), **Root here**, **Show only this clade**.

*Find tips* marks the tips whose names hold some text.

## Editing

* **Root here** puts the root on the picked node's branch, in the middle of it. The branch's length is shared between the two new branches,
  both keep what was written on the branch, every branch between the old root and the node is turned round with what is written on it, and an
  old root that is left with one branch is dissolved. (FigTree and TreeGraph 2 do not say what happens to the length; this is the usual
  choice.) *Root at midpoint* keeps node labels but not other annotations.
* **Order: smaller first / larger first** (FigTree's order nodes, TreeGraph 2's ladderize): at every node the branches are put in order of the
  number of tips they lead to. *Ladderize* is the same as the first.
* **Collapse** branches whose value is below a number (TreeGraph 2's collapse nodes by support): any annotation, or the node's label; the
  branches of a taken-out node go to its parent and its length is added to theirs. The root and the tips stay.
* **Rename tips** from a table pasted as lines of *old name, a tab or comma, new name*.

## Support from other trees

*Support from other trees* (TreeGraph 2's add support values): open a file of trees (Newick or NEXUS), or paste them, and give the value a
name.

* **Share of the trees that have the branch** (bootstrap replicates, posterior samples): each branch of the tree on the page gets the percent
  of the other trees that have it as `name`, and the percent of the trees that have the branch most often in conflict with it as
  `name_conflict`. A branch is the same in two trees when it separates the same tips; where the root is does not matter, and a branch
  counts once in a tree.
* **The value on the same branch of one tree**: the number written on the matching branch of another analysis' tree (its label, or an
  annotation you name).

Only tips that every tree has are compared (at least four); the other tips are left out. A conflict is looked for among the 5,000 branches
most of the other trees have. The value is added as an annotation and shown beside the nodes; several values (`bootstrap/posterior`) can be
shown together. A branch the other trees do not have gets 0 for the share, and no value for the written one.

## How it was checked

`seq::treeedit`: after rooting on the branch above every kind of node the set of branches, their total lengths and their values are those of
the tree before; shares and conflicts of replicates are counted on paper; `seq::treelayout`: the lengths and angles of a radial tree, the rows
and numbers after a collapsed clade; `seq::treestyle`: the gradient, the colours, the ticks; `ui::platform::trees`: the page drawn without a
window and read as text and shapes (every layout draws every tip; a collapsed clade is a triangle that says its tips; the dates are on the
axis). They are listed on **Help ▸ Checks**. Nothing was compared with FigTree or TreeGraph 2 themselves, and the page has not been looked at on
a screen by a person: ask for that before relying on how it looks.

## Not done (from what the two programs have)

From FigTree: the fish-eye zoom; the polar layout's root angle, angle range and root length; per-taxon colours written in a NEXUS taxon block and
FigTree's own `figtree` block; importing a tab-delimited file of annotations for tips and inferring the ancestors' values from them; legends
for node shapes; node bars of other kinds than a height range; hiding a branch; selection modes (node, clade, taxa) and a filter by label; the
printing dialog. From TreeGraph 2: several values from different analyses as separate text labels with their own place, format and symbols
(here they are joined with slashes), pie charts, brackets and braces with text, the document's own file format (XTG), PhyloXML and NeXML,
editing a tree by cutting, copying and pasting nodes, sorting the tips by a list, importing a table as node data, calculating a column, a
synchronised selection between open trees, and a command line for the batch. *Save figure* writes what is on the screen as SVG, PDF or PNG
(with the annotations); the older *Save SVG…* writes the plain tree.

## The search for a maximum-likelihood tree (9 December 2026)

The **Maximum-likelihood tree** analysis (and `helixloom ancestral` without `--tree`) used to start from the neighbour-joining tree and make one
nearest-neighbour interchange at a time, the first that helped. It now does a **stochastic nearest-neighbour search** in the manner of IQ-TREE
(Nguyen, Schmidt, von Haeseler and Minh, *Mol. Biol. Evol.* 32:268-274, 2015). IQ-TREE is under the GNU GPL v2: **its source was not read**;
this is written from the paper, and the paper does not give every rule, so those that it leaves out are this program's own and are named below.
**Not compared with IQ-TREE on real data or on any data.** Code: `src/seq/likelihood/search.rs` and `src/seq/likelihood/search/`.

**What it does.**

1. The distances, the neighbour-joining tree and the choice of the model by BIC (JC69, K80, F81, HKY85, each fitted on that tree) are as before. The model
   is then held fixed; **there is no rate variation between sites (no +G)**, and the model is not fitted again on the tree the search ends with.
2. **A hill climb.** The likelihood of the whole tree is not worked out again for every interchange. The partial likelihoods looking both ways along
   every branch are kept, so that for an inner branch the four subtrees around it are known; the three ways to pair them (the tree as it is, and the
   two interchanges) are each scored by setting the five branches of that quartet to their best lengths (Newton's method on the logarithm of the length,
   golden-section search where it does not settle), a sum over the patterns of 16 products per length tried. One round scores every inner branch,
   which takes time in proportion to the tips and the patterns, and then **makes every interchange that helps at once**, best first, except those
   whose six nodes (the branch's two ends and the four nodes next to them) include one that an interchange already chosen uses. If the whole tree
   with all the chosen interchanges has a lower likelihood than the best one alone gave in its score, only that one is made (this came up in 4 of 3,601
   rounds of several interchanges, in 1,500 random cases; one of them ended 1.5 in ln L lower when it was left out, and another ended higher without it: it guards a round, not the end). The rounds keep the lengths that the
   scoring gave the five branches of each interchange; **only when the climb ends** are all the branch lengths set again, by walks over the tree (up to four
   passes, fewer when a pass gains little). The paper sets them after every round, which this program does not.
   The climb stops when a round gains less than 0.001 in ln L, or after 100 rounds. After the first round only the branches within two branches of the interchanges just
   made are scored again, and when those have nothing more to give, the whole tree is scored once more before the climb ends (without that last look
   a climb stopped short: on one alignment of 100 tips the search ended 2.3 below the older climb, and ended 1.4 above it with the look).
3. **The stochastic part.** The tree of the first climb is the first of at most **five** kept trees, each of a different shape (a different set of
   splits). Then, over and over: one of the kept trees is drawn at random, **max(2, round(0.5 (n - 3))) random interchanges** are made on it, the
   result is climbed, and kept if it is among the best five. The search ends when **100 climbs in a row** have not given a tree better than the best
   (a climb that is better by more than 0.001 in ln L starts the count again), or when the cap below is reached. The best tree has its branch lengths set
   again, up to eight walks, and is returned. The random numbers come from `seq::tree::Rng` with a fixed seed (20261209): the same alignment gives the
   same tree and the same ln L, run twice in one program, **and with 1, 2, 3, 8 and 10 workers** (forced in a private copy of the code, on three alignments of 20 to 40 tips: the
   ln L to the last bit, the splits and the Newick text were the same in all five, in separate programs).
4. **A cap on the climbs.** Without one the search would take longer than anyone waits for a big tree. The most climbs are
   `40,000,000 / ((tips - 3) x patterns)`, between 6 and 1000. For 100 tips and 3,000 patterns that is 137, and the 100-in-a-row rule decides (101 climbs); for
   200 tips and 5,000 patterns it is 40; for 100 tips and 10,000 patterns 41. The constant was set from the timings below: the 200-tip case takes about two minutes on this Mac,
   and a tree of 100 tips with 3,000 patterns needs no cap and takes about a minute and a half.
5. **Where it is not used.** On a processor only. Where the likelihood is on the GPUs, which keep no partial likelihoods of the whole tree, and where the
   search would take more than 1.5 GB, the older search is used, and the report says so. The parts of the tree are 2 per branch and 40 bytes per pattern; a whole
   search takes **about 2.5 times** that (measured at 2.4 on a 40-tip tree with 200 to 6,000 patterns, and taken as 2.5 beyond), and the guard counts that. It is
   per search, so a pipeline that runs several at once can pass it. A search that really reaches 1.5 GB was not run, only the guard's decision and its message. The GPU path was
   not run (this Mac has none; only the tests that compare the cards with the older search, which are the older search on both sides, were run).
6. **Pipelines.** The built-in *tree* step of a pipeline file (when IQ-TREE is not chosen) calls the same analysis, so it now answers differently
   for the same alignment (on a made-up locus of five sequences, the tree and the species tree made from such trees). `ENGINE` in `src/pipeline/flow.rs`
   is raised from 1 to 2, so answers that earlier runs kept are not used again, and the digests of the test that watches this are new.

**How to read the numbers.** The *Tree search* line of the details says, for example: `stochastic nearest-neighbour search: 101 hill climbs, ln L
-147884.96 (the first climb alone: -147884.96); stopped because 100 perturbations in a row found nothing better`.

* *ln L* is of the tree returned, with its branch lengths set, under the model that BIC chose. It is not IQ-TREE's number: that program's model
  choice, rate variation and branch-length settings are not these.
* *The first climb alone* is what the tree reached before any perturbation, so the difference is what the stochastic part added: on the 20
  simulated alignments below the two were equal on 15, and the perturbations added 0.2, 3.4, 11.3, 15.5 and 40.9 on the other five.
* *Stopped because 100 perturbations in a row found nothing better* is the normal end. *Stopped because the limit of N climbs ... was reached* means
  the size of the tree and the alignment cut the search short, and a better tree may be left. What a cap costs was measured on three simulated alignments
  of 48, 54 and 58 tips with 1,000 columns, whose searches left to themselves took 115, 107 and 160 climbs: **40 climbs ended 0.0, 0.0 and 0.2 below the
  ln L that the whole search reached**, 10 climbs 1.1, 0.0 and 2.7 below, and 5 climbs 14.1, 0.1 and 2.7 below. The cap at 200 tips and 5,000 patterns (40 climbs)
  was **not** compared with a longer search, so what it costs there is not known.
* A tree of three tips has nothing to search and one of four tips has one inner branch, whose three trees the first climb tries; the report says so.

**Time and quality, measured** on a Mac (other programs were running, the load average between about 10 and 300: **seconds are rough, ratios less
so**), in the optimised test build, for the whole analysis from the alignment on (distances, the tree, the four models, the search); the alignments are simulated.

| Tips x patterns | New search | Older search | ln L new / older |
| --- | --- | --- | --- |
| 10 x 638 | 1.9 s | 0.1 s | -6371.990 / -6371.990 |
| 40 x 2,000 | 24.4 s | 7.5 s | -44504.059 / -44504.060 |
| 100 x 3,000 | 96.4 s | 37.7 s | -147884.963 / -147886.360 |
| 200 x 5,000 | 149.8 s (the cap, 40 climbs) | not run | -477896.653 / - |

On 20 simulated alignments of 20 to 58 tips and 1,000 columns (random trees, gaps and ambiguity codes in the columns): the new search reached a **higher ln L on 6
(by 0.2, 5.7, 11.3, 15.5, 18.2 and 39.0), the same on 14 (within 0.01), a lower one on none**, in 289 s against 36 s (**8.0 times as long**).

**How much of that is the search, and how much the old climb's limit.** The older climb makes **at most 20 interchanges** (`NNI_MOVES`), and on one alignment it
was stopped by that: of the 39.0, 26.5 is what the older climb would have gained by going on (43 interchanges, -25689.878; capped -25716.397; new search -25677.408), so
the search over a climb that had finished is 12.5 there, and the six gains are 0.2, 5.7, 11.3, 12.5, 15.5 and 18.2 (the other 19 alignments are the same with the limit lifted). The
branch lengths are not the reason: with the older path's tree set to converged lengths, ln L moved by 0.000 on all 20 alignments. At 100 tips and 3,000 patterns the
older climb stops by itself (a limit of 1,000 gives the same ln L), so the 1.4 there is a better tree. In the test below (chains of 8 to 16 tips) the older climb is stopped by the
limit in 17 of 20 cases; against a climb that is let to finish, the new search is better on 6, equal on 14, worse on none.

It takes longer: 8 times on these, 2.6 to 3.3 times at 40 to 100 tips in the table (19 times at 10 tips, which is 1.9 s), and **the seconds can be a lot**: 20 tips with 926 patterns take
8.6 s, where the older search took 0.2 s; 40 tips take 29 s against 7.6 s; 50 tips x 1,000 columns 16.9 s against 7.7 s; 100 tips x 1,500 columns 51.9 s against 16.3 s (ln L -73703.3
against -73709.2); 300 tips x 200 columns 239 s (564 s of processor time) and a 400-tip chain-shaped tree 203 s (the neighbour-joining start was -25575, the search ended at -22302): no
panic and no stack problem at those sizes. **Tools ▸ Phylogenetic Tree used to run the analysis on the interface thread, so that the whole program waited for it; it now runs it on a worker thread, as the Phylogeny page does.** The window shows the seconds the build has been going and its button waits; a build that is going is in the job tray; the tree that was shown stays, and stays in the session, until the new one arrives (a build that fails takes it away, unless another tree was put there meanwhile by the Phylogeny page or by opening a file: that one is left with its lines and its record). This was tested without a screen (the window drawn while a build is held, the work seen to run on another thread, the button seen pale, the redraws it asks for); **it was never looked at in a real window.** **A browser page has no threads: there the build is meant to run inside the click and the page to wait for all of it, about the processor time; this was read from the code and not run (the WebAssembly target is not installed here).** There is no way to stop a search or to see its progress.

**What it was tested against** (`src/seq/likelihood/search/tests.rs`; they are listed on **Help ▸ Checks**):

* the score of every interchange from the four subtrees around it (70 interchanges, in random trees of 5, 8, 13 and 21 tips, with gaps and ambiguity codes in the
  columns) equals, to 1e-8, the likelihood of the whole tree with the same five branches set; the five lengths equal what a sweep of the whole tree sets; Newton's method finds what golden-section search finds
  from any start; the walk that sets all the branch lengths reaches what sweeps of the whole tree reach and never lowers the likelihood;
* **every tree there is:** the 3 trees of four tips, the 15 of five and the 105 of six, each set to its best lengths; in six short alignments (5 and 6 tips),
  from a chain of tips and from the first and the last of the shapes, with three seeds each, the search ends on the best of all of them (to 1e-6), and **the older climb alone,
  from the chain, ends on a worse tree in four of the six**; the same seed gives the same tree and ln L twice; on 20 random cases of 8 to 16 tips, started from a chain of tips, the search is never
  worse than the older one (better on 19, the same on 1, where the older climb is stopped by its limit of 20 interchanges in 17: let to finish it is 6 better, 14 equal);
  for 7 tips (945 trees, 44 alignments, 24 of them with little signal) the search from the neighbour-joining tree was within 0.001 of the best of all trees every time and the older search
  missed it in 4 (by 0.3 to 1.4), and for 8 tips (10,395 trees, 3 alignments) it found the best;
* the rule for interchanges that touch (made-up scores, and a real tree of 60 tips: every interchange that helps and does not touch a better one is made);
  a branch of no length, a saturated one, columns that repeat, trees of three and four tips, a node with one child and a node with many;
  the report says which search was made and why the older one was used.
* **Seen to fail.** Each kind of test above was seen to fail once on a deliberate one-line breakage (with one gap, said below), the line put back and the file compared byte for byte
  with what it was: the score of an interchange (the sum over the patterns left out of the part that adds what the four parts took out; the wrong base for a frequency in the middle
  branch's weights; the wrong sibling in a side branch's weights: the local-score test, the five-branches test and the real-tree test failed); no perturbation at all (the
  test that every tree there is is found); the random numbers started from the clock (the same-seed test); the worst of the kept trees returned and not the best (three tests in `search::tests`);
  the check for interchanges that touch switched off (the made-up-scores test failed; **the test on a real tree of 60 tips did not fail when the rule was cut down to the two ends of a branch**,
  because it perturbs only 8 times; a test written after the review, on 40 real trees of 24 to 64 tips, now does: with the two-ends rule 44 of 120 trees came out with a node of the wrong degree or a cycle, and with
  the six-node rule none); the check for a tree with no inner branch, and for one with a
  single inner branch, changed (the tests of three and four tips and of a node with many children failed). After the review these have a test that fails when they are taken out: the floor on a length in the partial likelihoods
  (`a_branch_of_no_length_...`), the floor and the clamp on Newton's start (`newtons_method_does_not_need_a_start_that_is_a_length`), and the fall-back to the best interchange alone
  (`a_round_whose_moves_together_...`, which pins one case, so a change to the search on purpose may need a new number). The two floors cannot be reached from the analysis (the lengths are
  set between 1e-6 and 5 before they matter), so these tests are of the parts as they are. **Not shown:** a node of one child or of many is kept out of an interchange by three checks that cover one another, so
  taking out any one of them makes no test fail (all three out make the test of a node with one child panic).

**What was not done or not tried.** No comparison with IQ-TREE, RAxML or PhyML; no real alignment; no rate variation between sites (+G), no protein or codon
models; one starting tree (neighbour-joining), where the paper starts from many parsimony trees; the model's own parameters are not fitted again after the search;
the search with the GPUs was not run, and a search that comes near the 1.5 GB limit was not run; on the web build (WebAssembly) it was not tried; the time on a Windows or Linux machine was not taken; no
way to stop a search or to watch it. The search can still stop on a tree that is not the best: it found the best of all trees in the cases tried for 5 to 8 tips (above), and for more tips nothing shows it either way. The
neighbour-joining distances count U as a gap while the likelihood counts it as T (older code, not changed): an alignment written with U starts from another tree than the same one with T.

**Where it differs from the paper** (as the open-access text reads, fetched through a tool that summarises, not read as a PDF). The paper keeps the 5 best trees (here too). It
makes 100 parsimony trees, climbs the best 20 of them and keeps the five best as its first set; this program climbs one tree (neighbour-joining), once, and then perturbs. The paper perturbs
with 0.5 (n - 3) random interchanges; here at least 2 (with one the climb undid it, in the tests with five tips). The paper makes interchanges together that do not operate on the same inner
branch or on adjacent ones; this program's footprint is stricter (a branch one step away is excluded too), because two interchanges a step apart can take one another's neighbour away. The paper
tags the inner branches where an interchange was made and then looks at branches at most two away from them: `near` does that, so it is not this program's own. The paper sets all the branch lengths after
each round of interchanges; this program sets them when the climb ends. Newton's method on the logarithm of the length, the cap on the climbs, the fall-back to the best interchange alone and the one look
at the whole tree at the end of a climb are this program's.
