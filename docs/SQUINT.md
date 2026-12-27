# SQUINT: multiple alignment that leaves unrelated sequences apart

SQUINT (Sergei L. Kosakovsky Pond and others; [github.com/veg/squint](https://github.com/veg/squint), MIT) is an aligner that
aligns what it finds evidence for and leaves the rest unaligned. Its source is part of HelixLoom, in `vendor/squint/` (commit
`c605371`, version 0.2.2; the changes made there are listed in `vendor/squint/VENDORED.md`). The method is described in upstream's
`vendor/squint/README.md` and in the preprint it names (bioRxiv, doi 10.64898/2026.12.11.773213). **Nothing the preprint or the
README says about accuracy or speed has been checked here.**

## On the Alignment page

Choose **SQUINT (multiscale)** under Method and press Align. It runs on this computer or on the workstation, like the others.

* The sequences are aligned as **protein** or as **DNA**, by the letters they hold (more than a tenth of the letters that are no
  nucleotide code means protein).
* **The rows hold exactly the letters that came in**, gaps, dots and blanks left out. Lower case stays lower case, `U` stays `U`, a
  stop `*` or a letter SQUINT does not know keeps its place. SQUINT reads such a letter as an unknown one. If its answer did not
  hold every letter, the alignment would be refused, not shown.
* **Sequences with nothing found in common are not forced against each other.** SQUINT sorts the sequences into groups. Each
  group has columns of its own, where every other row is gaps, and the engine's name says how many groups there are. A column
  therefore never holds letters of two groups, and conservation in such a column is that of one group among gaps.
* **Expect some gaps even between sequences without insertions.** SQUINT puts residues it is not sure of into columns of their
  own. 100 made-up proteins of 300 that differed only by substitutions came back in 314 columns instead of 300, with 99.91 % of
  residue pairs aligned correctly. Upstream's own program gives the same.
* A sequence with no letters gets a row of gaps. One with a character that is not plain text (a non-breaking space out of a
  document, an accented letter) is refused by name.
* For coding DNA, tick **Align by the translation**: the proteins are aligned by SQUINT and the codons put back.
* SQUINT's **codon mode is not used on this page**, because it changes the sequences (below).
* A workstation of an earlier HelixLoom does not know SQUINT and answers with the built-in aligner. The page says so, and the
  record names what ran.
* **In the web version SQUINT runs in a Web Worker**, as the other built-in aligners do (`docs/WEB.md`): a thread of the
  browser's with a copy of the program of its own, so the page can be used while it aligns, and *Cancel* ends the run. Where a
  worker cannot be had (the browser refuses it, its files
  do not load, its stack is too small for the run, or the page was not made by `scripts/build-web.sh`), the page aligns by itself
  and freezes until it is done. The stack is for Safari, whose workers have a small one: in its JavaScript engine (run by itself,
  not in Safari) 500 nearly alike sequences finished in a worker's thread and 750 or more overflowed it.

### How much it can take

SQUINT's memory grows with the number of sequences and their length, so the page and the workstation refuse, before it starts,
more than **5,000 sequences, 1,000,000 letters in all or 50,000 in one**, and an answer of more than 200 million cells (each
unrelated group has columns of its own: 1,400 unrelated proteins of 300 would already be 590 million). In the web version the
limits are 2,000, 200,000, 5,000 and 50 million.

Measured on a busy 10-core Mac with made-up families of proteins of 300: 100 sequences took about 2 s and 0.3 GB, 500 took 11 s
and 1.2 GB. A second reviewer's families took longer for about the same memory (100: 20 s; 500: 67 s), and 5,000 took 193 s
and 8.4 GB. Two unrelated or repetitive sequences of 40,000 took 18 to 27 s and 3 to 4 GB. So expect seconds to minutes, and
gigabytes near the limits. `helixloom squint` on the command line has none of these limits.

## On the command line

`helixloom squint ...` is SQUINT's own command line, with its commands `index`, `search`, `fingerprint`, `ancestors`,
`convert`, `subset` and `inspect`. `helixloom squint --help` lists them.

```bash
helixloom squint sequences.fasta -o aligned.fasta
```

**The default for coding DNA changes the sequences.** Without `--mode`, SQUINT picks its codon mode for DNA that reads as genes.
That mode repairs frameshifts, and in the FASTA it writes, stop codons, bases around a frameshift and bases after the last whole
codon can be missing. On upstream's `kringle_frameshift.fa` one of five sequences lost two bases, and in a made-up set of three
short genes all three lost bases. `--mode dna` keeps every letter:

```bash
helixloom squint genes.fasta --mode dna -o aligned.fasta
```

After an alignment written as FASTA, HelixLoom compares it with what was read and warns, naming sequences, when the letters are
not the same. It does not check `.hnex` or `-j` answers, or input from the standard input.

**Never over an input.** An output that names a file the run reads is refused before squint starts, as are two outputs in one
file. This covers other spellings and links of the name, and the archives that a manifest given to `index` or `search` lists.
On Windows a hard link under another name is not seen.

## What differs from upstream

* The `.hdb` archive (SQLite) is left out, so that no system SQLite is needed (Windows has none). Those files are refused with a
  message. To build with it: `cargo build --features squint-hdb`.
* Its web page, browser class and benchmarks are not included. The web build of HelixLoom has the aligner, not the command line.
* `squint search` calls the `zstd` program when it is given a `.zst` file, as upstream does.
* Two multiplications are done in 64 bits. As upstream has them, they overflow in a browser on long sequences and end the page.

## Not done, not checked

* Not compared with MAFFT, MUSCLE or any other aligner, and the preprint's benchmarks were not run.
* Run only on made-up sequences and on upstream's example files. No real biological data of yours.
* SQUINT's search, fingerprint, index and ancestor commands were not tried beyond what upstream's own tests do.
* **The web version is much slower than a workstation**, in a worker too: 19 s for 100 proteins of 300 where a job on the
  workstation took 3 s on the same Mac, and minutes near the web's limits (as WebAssembly in Node: 2.5 minutes for 2,000 related
  proteins of 100; 40 unrelated proteins of 5,000, or 8 of 5,000 made of one short repeat, were stopped unfinished after 2 to 2.5
  minutes). There is a timer and no progress bar.
* The worker was tried by hand in the built app in one Chromium browser: a run of 19 s with a change of page in the middle,
  Cancel, DNA by its translation, a refusal, a worker whose files were missing, one whose stack overflowed and a browser
  refusing workers. `cargo test` does
  not run it. Not tried: Safari, Firefox, a phone, the page without a network.
* Tried in the built web app on 16 December 2026, in one browser on a Mac: protein and DNA from the button, two unrelated families
  kept apart, the message for a sequence over the limit, and a job sent to a workstation. Not tried: other browsers or a phone.

## Tests

`cargo test squint` runs HelixLoom's tests of it (the letters that come back, the groups, the command's two checks, the page, the
workstation and the request, and the limits). `cargo test -p squint` runs upstream's own, without the `.hdb` ones; `vendor/squint/VENDORED.md`
says how to run those.
