# Pipelines as files, and connectors to databases

Two things that turn the tools into a platform: a **pipeline** is a short text file of typed steps that can be run on a whole folder
and that does not repeat work it has done, and a **connector** fetches a record from a public database by its accession and
remembers where it came from. Both were built in November 2026 and tried on a Mac only.

## A pipeline file

```text
helixloom-pipeline 1
name: Gene trees, then a species tree
input: alignment
step tree engine=builtin bootstrap=0
step species
```

* The first line is the format and its version (a file of a later version is refused, with what to do).
* `input:` is what each file of the folder holds: `sequences` (FASTA, not aligned), `alignment` (FASTA, rows of one length) or
  `trees` (Newick), or `gfa` (a GFA assembly graph), or `reads` (FASTQ, names ending in `.fastq` or `.fq`), or `sam` (alignments, for `severus`; BAM does not flow through a pipeline). A file of any of these may be packed with gzip, with `.gz`
  after its ending (`reads.fastq.gz`); when the plain file is there too, only the plain one is read. A workflow export does not take packed files.
  What a step can end with besides these is `sam`, `vcf` and `report` (below).
* `step NAME key=value …` are the steps, in order. A line that starts with `#` is a comment (a `#` after something is not).

| Step | Takes | Gives | Settings |
|------|-------|-------|----------|
| `align` | sequences | alignment | `engine=builtin` (centre-star) or `engine=mafft` |
| `tree` | alignment | tree | `engine=builtin` (likelihood search) or `engine=iqtree`; `bootstrap=N` (only with `iqtree`) |
| `species` | trees | tree | none (the ASTRAL method: `helixloom astral --help`) |
| `gfa-inspect` | gfa | graph-summary | none. Produces the same six metrics as `helixloom gfa inspect`. |
| `trim`, `filter`, `assemble`, `hybrid`, `flye`, `longasm`, `concatemer`, `circularize`, `rotate`, `medaka` | reads, gfa or sequences | reads, gfa or sequences | the assembly routes: see `docs/ROUTES.md`. |
| `qc`, `filtlong`, `map`, `variants`, `verify`, `verify-assembly`, `gapclose`, `severus` | reads, sequences or sam | report, reads, sam, vcf or sequences | reads, mapping and checking: below. |
| `trim-alignment` | alignment | alignment | `max-gaps=1`, `min-conservation=0`, `min-coverage=0`, `keep-at-least=0` (shares from 0 to 1; at least one of the first three): `helixloom trim` (`docs/TRIM.md`). `trim` is another step: it trims reads. |

Each step must take what the one before gives; the file is refused otherwise, saying which step. **A tree made for each file is
gathered into the list of trees that `species` takes**, so the steps before the first one that takes trees are done for each file
of the folder (on all the cores at once) and the rest once. `engine=mafft` and `engine=iqtree` mean *that program*: if it is not
installed the step fails and says so, rather than quietly using the built-in engine and giving other answers. `bootstrap` with the
built-in search is refused for the same reason, and with `iqtree` it must be 0 or at least 1000 (IQ-TREE's ultrafast bootstrap makes at
least 1000, so a smaller number would not be what is run).

### Steps for reads, mapping and checking

Each is the library of a command of the program, with the command's defaults.

| Step | Takes | Gives | Settings (the defaults) | The command |
|------|-------|-------|-------------------------|-------------|
| `qc` | reads | report | `format=html` (`text`, `tsv`, `json`) | `helixloom qc` (`docs/QC.md`) |
| `filtlong` | reads | reads | `min-length`, `max-length`, `target-bases` (sizes such as `20kb`), `min-mean-q`, `min-window-q`, `keep-percent` (each `none`), `window-size=250`, `length-weight=1`, `mean-q-weight=1`, `window-q-weight=1`, `ref=` (empty; an assembly to judge by), `trim=no`, `split=none` | `helixloom filtlong` (`docs/FILTLONG.md`) |
| `map` | reads | sam | `ref=PATH` (required) | `helixloom map -a` (`docs/MAP.md`, `docs/VARIANTS.md`) |
| `variants` | reads | vcf | `ref=PATH` (required), `min-depth=5`, `min-quality=20` | `helixloom variants` (`docs/VARIANTS.md`) |
| `verify` | reads | report | `ref=PATH` (required: the expected sequence), `circular=no`, `min-depth=5`, `min-coverage=100`, `max-differences=0`, `end-margin=30`, `format=text` (`tsv`, `json`), `on-fail=report` (`stop`) | `helixloom verify` (`docs/VERIFY.md`) |
| `verify-assembly` | sequences | report | as `verify`, without `min-depth` | the same, for assembled sequences |
| `gapclose` | sequences | sequences | `reads=PATH` (required), `tgstype=ont` (`pb`), `min-idy=auto`, `min-match=auto`, `max-candidate=10`, `min-nread=1`, `max-nread=-1`, `correct=no`, `g-check=no` | `helixloom gapclose` (`docs/GAPCLOSE.md`) |
| `severus` | sam | vcf | `control=PATH` (empty; the SAM or BAM of the matched normal), `calls=all` (`somatic`, which needs a control), `min-support=3`, `min-sv-size=50`, `min-reference-flank=10000`, `vaf-thr=0.05` | `helixloom severus` (`docs/SEVERUS.md`), structural variants from long reads |

* `ref=`, `reads=` and `control=` name a file, or a **folder** that holds, for each input file, a file of the same name before the dot (as the assembly routes
  do). A path in a pipeline file has no space in it. The key of a kept answer holds a checksum of that file.
* A **report** is written with the ending of its form (`.html`, `.txt`, `.tsv`, `.json`), a `map` answer as `.sam`, a `variants` answer as `.vcf`,
  with `--out` or `--out-dir`. Only `severus` takes a SAM, and no step takes a report or a VCF: such a step ends its pipeline. The columns of the
  VCF of a `severus` step are `sample` and, when a control is given and `calls=all`, `control`. Merging the VCFs of several samples (`helixloom jasmine`) is not a step: only trees are
  gathered by a pipeline.
* **`verify` says PASS or FAIL in its note and in the report, and the step itself succeeds either way.** With `on-fail=stop` a FAIL fails the
  step, so the run exits with 1 and no report is written for that file.
* A setting that cannot work (`max-length` below `min-length`, `min-nread=0`, and so on) is refused when the pipeline file is read, before
  anything runs. `filtlong` **fails** a file of which it keeps no read, instead of handing an empty one on.
* A pipeline with a step that reads a file named in its settings (`ref=`, `reads=`, `control=`, `genes=`, `long=`) **runs on this computer only**: a workstation
  refuses it, because it would look for that name on its own disk (and `--server` refuses it before anything is sent).

### The cache, and resuming

With a cache folder, the answer of every step is kept under a key made from the step, its settings, the version of the installed
program that made it (when there is one), and the input. A step whose key is there is **not run again**. That is also how a run
that stopped is resumed: run it again, and what was done is found, and only the rest is done. Change one locus, and only its steps
and the gathering step run again. Answers are written beside, then moved into place, and each carries a checksum of its body, so a
crash leaves no half file, and a file that is cut short or changed counts as not there. The key holds the version of this program
as well as the step and the input: **a new release does not read the answers of an earlier one** (and a test fails when a built-in step
begins to answer differently between releases, to make the engine number in the code be raised). `clear-cache` removes only files that
this program wrote.

**A cache that is kept to a size.** The cache grows with every new answer and never shrinks by itself (a workstation's can, see below):

```bash
helixloom pipeline prune-cache ./cache --max-size 2g          # the least recently used answers go until 2 GB (a thousand to the kilo) is left
helixloom pipeline prune-cache ./cache --older-than 30        # answers last used more than 30 days ago go (a number above 0, 0.5 is a half)
```

An answer is **used** when it is made and when a run finds it again (its time of change is then made now), so what a run needs again and again
stays (**only for an account that may set the time of the file, its owner: in a cache that several accounts share, an answer that another account
made is kept by when it was made or last found by its owner**). With both limits, the old ones go first, then the oldest of the rest until what is left fits. At least one limit is needed, and a folder
that is not there is not made. Only files that this program wrote as answers are counted or removed (not the half files of a run that is
under way, nor anything else in the folder). A run that is going while this runs may find an answer gone: it is then made again, which is all; two prunings at once are fine too (an answer that is gone when its turn comes is as good as removed).
There is no limit that applies by itself to a cache that runs here use: run it by hand or from `cron`. (A workstation's cache can be kept to a size by the server itself: `helixloom serve --flow-cache-size`, in *On the workstation*.)

A file whose chain fails (too few sequences for a tree; a fault in a step is caught and counted as a failure too) is **left out of what is
gathered and named in the report**; the others go on, and the species tree is made from the rest. So is a locus whose gene tree has
**fewer than four leaves**, which says nothing about how species are related (the report says so in a line of its own). The run says
"N failed; left out: …" and the command exits with 1 when a step failed. Look at that line: a species tree from three loci of ten
is still a species tree. A folder is read before anything runs: a file of the wrong kind (an alignment whose rows differ in length), or
two files that would have the same name (`a.fa` and `a.fasta`), stop the run at once, naming the file. Files whose names do not end in
one of the accepted endings are not read, and not mentioned.

### Using it

```bash
helixloom pipeline example > loci.txt          # a pipeline file to start from (`example unaligned` aligns first)
helixloom pipeline check loci.txt              # what it does, and that its steps fit
helixloom pipeline run loci.txt ./loci --cache ./cache --out species.tre --out-dir ./gene-trees
helixloom pipeline run loci.txt ./loci --server workstation.local:7878 --token-file token.txt --out species.tre   # on the workstation (below)
helixloom pipeline clear-cache ./cache
helixloom pipeline export loci.txt ./loci --out-dir ./workflow   # a Snakefile and a main.nf for the same pipeline (below)
```

In the window: **Pipelines ▸ Pipeline file** (next to *Fixed route*, at the right of the page's header): open or save a file, start from a built-in example, choose the
folder and the cache folder, and run. The page lists what each step did (run now, or from the cache), and the species tree can be
copied or drawn in Trees. **The run that the page shows is kept with your session** (18 November 2026), in either mode of the page, with its
record: the next start offers it again with the open sequences (`docs/WEB.md`, *What the page keeps*). The folder and the cache folder are not
kept with it: choose them again to run again.

### A package of a run (RO-Crate)

```bash
helixloom pipeline run loci.txt ./loci --crate ./species-run
```

`--crate DIR` writes, besides what the run does anyway, a folder that holds the run, to keep or to hand on: an
[RO-Crate](https://www.researchobject.org/ro-crate/) 1.3 that says it follows the Process Run Crate profile 0.6 (written from the two
specifications, December 2026). `DIR` must not exist or be empty: nothing in it is ever written over.

| In the folder | What it is |
|---|---|
| `inputs/` | the files that were run, byte for byte (a packed one stays packed) |
| `pipeline/` | the pipeline file |
| `side/stepN/` | the file that step N is set to read besides its input (`ref=`, `reads=`, `genes=`, `long=`); when the setting names a folder, its files are under `side/stepN/folder/`, one for each input, as its name is, and not one that is not there |
| `outputs/`, `result.*` | what `--out-dir` and `--out` would write: each input's answer, and that of the steps done once on all |
| `run.log` | every step, one to a line, with what made its answer and whether it came from the cache |
| `ro-crate-metadata.json` | every file with its size and **SHA-256**, HelixLoom's version and those of the programs the pipeline names that are installed (MAFFT, IQ-TREE, Flye, Medaka), and the run: when it began and ended, what it was given and made, and whether a step failed |

* The input and side files are summed before the run and again when the package is written. **One that changed meanwhile is a fault**, and no
  package is written.
* A run with failed steps is packaged too, and marked as failed: the metadata names the input and the step of each (the first ten), and
  `run.log` says why. A run that could not start (a file that cannot be read) is not.
* The side files and the programs are those that the pipeline **names**: a step that did not run, as one before it failed on that input,
  still has its files in the package and its program in the metadata.
* **Names that differ only in their capital letters** (`a.fa` and `A.fa`) are refused, before the run starts: a computer that does not tell
  them apart (macOS, Windows) would keep one of them, and a package is to be handed on.
* `--out`, `--out-dir` and `--cache` may not point into `DIR`. `--out-dir` may point into the input folder: the package is written first.
* `ro-crate-metadata.json` is written last: a folder without it is not a whole package (a full disk).
* **Look at it before you hand it on.** It holds your data, and the pipeline file and the notes in `run.log` may hold paths of your computer
  (the metadata file itself names none: not in the failures either). The pipeline file is as it was run, with the paths of the computer
  that ran it: `helixloom pipeline reproduce` (below) points them at the copies under `side/` for you.
* **No licence and no author are written** (the profile says they should be): add them if you publish it.
* **Not checked with any RO-Crate validator or reader.** The tests read the metadata back and compare every size and sum with the files.
  The tool results that stay inside a step (an alignment of a locus that a later step used) are not kept. The window and the workstation do
  not write a package, and neither does `export`.

### Running a package again

```bash
helixloom pipeline reproduce ./species-run [--out-dir ./again]
```

Reads a package that `--crate` wrote, **runs its pipeline again** on the inputs it holds, and says whether every output is **the same** as the
package's (the SHA-256 that the metadata gives for it). *Reproduced* exits 0; a difference, or a package that is not as it was written, exits 1.

* **The package is checked first**, before anything runs, and it may come from anyone: every file the metadata lists must be there, of the size
  and with the SHA-256 it says; every file in the folder must be listed (a name that is not UTF-8 is refused); a place must be a plain relative
  path to a plain file inside the folder (no `..`, no root, no drive, no link anywhere on the way), and the metadata file is one too. Anything
  else is refused, with what is wrong (the first ten).
* **Nothing on this computer is read besides the package**: a step set to read a file (`ref=`, `reads=`, `genes=`, `long=`) is given the copy
  in `side/stepN/` (the folder `side/stepN/folder/` if the setting named a folder), and a setting whose file the package does not hold names a
  place that is not there, so that the step fails as it did. The run is never taken from a cache.
* It says each output that **differs** (`outputs/gene1.tre: DIFFERENT`), is in the package and was not made now, or was made now and is not in
  the package, whether the package says the run failed and this one did, and, as notes, the programs (MAFFT, IQ-TREE, Flye, Medaka) and
  HelixLoom itself when their versions are not what the package says. The log is not compared: it holds the time each step took.
* `--out-dir DIR` writes what this run made (`DIR/outputs/…`, `DIR/result.*`), over what is there, to look at what differs; it may not be
  inside the package, however it is spelled (`..` and links are followed to see where it leads).
* **A different version of a program, or of HelixLoom, can give other outputs without anything being wrong** (a tree search, an alignment):
  the notes say when that is so. **Tried on small runs on this computer only**; a package from another computer, or one with a program that is
  not installed here (a step with `engine=mafft` fails then, and says so), was not tried. The inputs are read again from the package, so a big
  run takes as long as the first.

### Evaluating a folder of assembly graphs

```sh
helixloom pipeline example gfa > inspect-graphs.txt
helixloom pipeline run inspect-graphs.txt ./graphs --cache ./graph-cache --out-dir ./summaries
```

The pipeline takes `input: gfa` and runs `step gfa-inspect` once per file. For example, `graphs/sample.1.gfa` produces
`summaries/sample.1.tsv`. Each TSV gives the segment, link, component and isolated-segment counts, the sum of known segment lengths,
and the number of segments of unknown length. A malformed graph record is reported under its input file, while valid files still produce
summaries. The command returns a failing exit status if any graph failed. As with other pipelines, an unreadable file or invalid UTF-8 stops
folder loading. When you reuse an output folder, an older TSV for an input that now fails or has been removed can still be on disk.
To check a single input and choose its output filename, pass that input file and `--out summary.tsv`.
On a rerun the cache reuses summaries for unchanged inputs.
The input folder's graph files are read into memory for the batch. [Supported GFA records and metric definitions](DEBRUIJN.md#inspecting-a-graph)

On the desktop, choose the assembly graph preset under **Pipelines ▸ Pipeline file**, choose the input folder, and press **Run pipeline**.
The **Graph summaries** table has one row per successful file. **Copy TSV** copies the six metrics for that file.

### Exporting to Snakemake and Nextflow

`helixloom pipeline export PIPELINE INPUT [--out-dir DIR] [--mafft NAME] [--iqtree NAME] [--helixloom NAME]` writes the pipeline as a
**`Snakefile`** and a **`main.nf`** (Nextflow, DSL 2) into `DIR` (default `workflow`), which do for every file of the folder `INPUT` what
`pipeline run` does: `mafft --auto --quiet`, `iqtree3 -s … -m MFP [-B n] -seed 1 -redo -quiet --prefix …` (the flags the engine itself uses), the trees put
together, and `helixloom astral -i … -m 4` (a gene tree of fewer than four leaves is left out, as the engine leaves it out). The programs are
called by the names given (`iqtree2` for an older IQ-TREE, a path for `helixloom`); a name may hold letters, digits and `/ . _ + -` only.

* **Export requires a command for every step.** The graph pipeline uses `helixloom gfa inspect` and publishes a TSV for each input
  in `results/summaries/`. An alignment or tree step with `engine=builtin` (the default) is done by this program's own code,
  which no other workflow engine can run, so the export is refused and says which step and what to change (`engine=mafft`,
  `engine=iqtree`) or to use `pipeline run`.
* The workflow finds its files by **one ending** (`*.fasta`): a folder that has `.fa` and `.fasta` files is refused. The folder is written into the
  files as an **absolute path** that may hold letters, digits and `/ . _ + - ~ @ , : =` only (no space, quote, brace or star), so the files
  are tied to this computer's folder; edit the one line (`glob_wildcards(...)`, `params.input`) to move them.
* A pipeline that ends in trees (no `species` step) leaves one tree for each file; one whose input is `trees` gets a species tree from each file.
* Sequence names must be plain (letters, digits, `- _ .`): IQ-TREE refuses others, and the engine here, which renames sequences itself, does not
  have that limit.
* **Tried:** the text of both files is compared with the text expected, for the pipelines above and the errors; the `main.nf` of a pipeline
  (align with MAFFT, a tree with IQ-TREE 3.1.4, `species`) was read by Nextflow (`-preview`) and **run for real** on three loci of five
  sequences with the MAFFT and IQ-TREE installed here and this program's `astral`: 7 processes ran and the species tree it wrote is the very tree
  that `helixloom pipeline run` gives for the same folder. **Snakemake is not installed on the computer this was built on, so the Snakefile has not been run or
  parsed by it**; it follows Snakemake's documented `glob_wildcards` and `expand` idioms.

### On the workstation

With a workstation connected (the Workstation page) a pipeline file goes there like the other jobs: the choice *This computer / Workstation /
Automatic* is drawn on the page, and with *Automatic* a run is sent when its folder holds more than 100 files, or more than a million bytes, or when a step asks for
more than 200 bootstrap replicates (the same limits as the other jobs; the bytes of the files stand for the letters). The files are read on this computer and sent with the
pipeline in one request (at most 20,000 files, 128 MiB of files, 5,000 sequences in a file, and the server's `--max-upload-mb`); the report that comes back is the
same report a run here makes, and opens on the same page, saying it ran on the workstation. A job is in the Workstation page's list like any other, and its result can be
fetched from there later.

**From the command line:** `helixloom pipeline run PIPELINE INPUT --server HOST[:PORT] --token-file FILE [--out FILE] [--out-dir DIR]` reads the files here, sends them with the pipeline
to the workstation (`helixloom serve`), waits until it is over, and writes what comes back as a run here does: the same lines, the same `--out` and `--out-dir`, the exit code 1 when a step failed, and a
line that says **Ran on the workstation HOST:PORT**. The token is in the file of `--token-file`, or in `HELIXLOOM_TOKEN` (never on the command line, where other users' `ps` would show it), and is
not written in any message. The address is `HOST` (port 7878) or `HOST:PORT`. It is refused, before anything is sent, with `--cache` (the workstation keeps its own answers: below) or `--crate` (a
package names the programs that ran, and the workstation's are not known here), and for a pipeline with a step that reads a file named in its settings, and for a file whose name a message would change (spaces at its ends, a tab or a line break in it). A report that is about a file that was not sent (a name such as `../../x`) is not used, and nothing is written from it: the report is written under the names of the files, and a workstation is not trusted with them. If the connection drops while waiting, the job goes
on there and its result is in the Workstation page's list. **Tried** with a server on this computer (`tests/remote.rs`: the same species tree as a run here, and the answers found in the cache on the second run);
not across a network.

**The answers are kept on the workstation, in its own folder** (`flow-cache`, beside `jobs` in the server's `--data-dir`): a request names no folder, so the cache folder chosen on this
page is not used for a run there. A run sent again with one locus changed does only that locus's steps and the gathering; the cache is not emptied by the server's
`--keep-days`, which removes results only, and has no size limit unless the server is given one: `helixloom serve --flow-cache-size 5g` keeps the cache to 5 GB by itself (when a pipeline-file job is over, before it is shown as done, the answers least lately used go until the rest fit; a size too small for one run's answers makes that run's own answers go too; a job that runs at the same time may have an answer it was to find forgotten, and does that step again; the half files of a job that was stopped while it wrote an answer are not counted). Without it the cache keeps growing: on the workstation `helixloom pipeline clear-cache DATA-DIR/flow-cache` forgets it all, and `helixloom pipeline prune-cache DATA-DIR/flow-cache --max-size 5g` keeps it to a size (by hand, or from `cron`). If the folder
cannot be written the run still goes, every step is done, and the report says so. `engine=mafft` and `engine=iqtree` mean the programs installed on the
workstation, as they mean those installed here for a run here.

**Tried** on a Mac only, with the server and the app on the same computer (the app's own tests, and `tests/remote.rs` with the real program, in which a second job finds all five
answers the first kept). Not tried: a workstation across a network, a Linux or Windows server, a run of thousands of files, or IQ-TREE or MAFFT started by a job of the server.

## Connectors: File ▸ Fetch from a Database…

| Database | Accession looks like | What comes | Goes to |
|----------|---------------------|------------|---------|
| NCBI nucleotide (E-utilities `efetch`) | `NC_000913.3`, `U00096.3`, `NZ_CP009072.1` | GenBank file | a new tab in Sequences |
| NCBI protein | `NP_414542.1` | FASTA | the list of the Alignment page |
| UniProt (REST) | `P69905`, `A0A024R161`, an isoform `P69905-2` | FASTA | the list of the Alignment page |
| PDB (RCSB) | `1A3N` | PDB file | the Structure page |
| AlphaFold DB | a UniProt accession | PDB file (found through the entry's `pdbUrl`, which must be a file of `alphafold.ebi.ac.uk`) | the Structure page |

* The accession is checked against the form of the database's own accessions before it goes into an address, so nothing typed or
  pasted can add to a request.
* The web is reached with **`curl`** (the same way the structure prediction is), restricted to `https` (also for redirects, of which
  there are at most five), without the person's `.curlrc`, one minute at most, and a limit of 200 MB that curl applies only when the
  server says the size beforehand. NCBI requests are spaced 350 ms apart (its limit without a key is three a second). Records are kept in the `downloads`
  folder of the settings folder: asking again for a kept record asks the database nothing (*Get a fresh copy* does).
* **Where it came from is kept**: beside each kept file a `.provenance` file says the database, the accession, the address, the day,
  the licence and a checksum (a file changed on the disk is fetched again), and a sequence opened from a record carries the same line
  in its comment, which a GenBank file saved from it keeps. A record that cannot be kept (the folder cannot be written) is still opened,
  with a line saying it was not kept. A PDB entry that has no file in the legacy PDB format (large structures come only as mmCIF) says so.
* The licence lines are written from what the databases say on their policy pages (NCBI: public data, but a submitter may claim
  rights; UniProt and AlphaFold DB: CC BY 4.0; PDB: CC0). They were not fetched by the program: **check them before relying on one
  for a publication.**

**Tried live** on 11 November 2026 from one Mac: UniProt, the PDB (including the complex 1VFB) and the AlphaFold DB's file server answered; NCBI's `efetch` redirected
that computer to its abuse page (so NCBI's address is unconfirmed), and the AlphaFold DB's entry service answered 403, which is why the program then looks for the file by its name
(`AF-<accession>-F1-model_v6.pdb`, then v5, v4). The live check is an ignored test that must be asked for: `cargo test --bin helixloom -- --ignored live --nocapture`.

Not built: searching a database (only an accession is fetched), NCBI Datasets, ENA/SRA and Ensembl, an NCBI API key or e-mail (NCBI asks
for them; without them the limit is three requests a second), downloads of many records at once, and any of it in the browser build
(a browser page has no `curl`, and the window is hidden there).
