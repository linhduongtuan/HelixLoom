# `helixloom hifiadapt`: removing HiFi reads that still hold adapter sequence

`helixloom hifiadapt` (also `helixloom hifiadapterfilt`) takes PacBio HiFi (CCS) reads, finds the ones that still hold adapter sequence
anywhere in them, on either strand, and writes the reads without adapter. It is the job of HiFiAdapterFilt (Sim, Corpuz, Simmonds and
Geib, *BMC Genomics* 2022, 23:157, doi:10.1186/s12864-022-08375-1; github.com/sheinasim-USDA/HiFiAdapterFilt), done by this program's own
search, since HiFiAdapterFilt searches with BLAST+ and this program has no BLAST.

```
helixloom hifiadapt [-p PREFIX] [-o OUTDIR] [-l 44] [-m 97] [-t N] [--adapters FASTA]... INPUT...
```

## What was read, and what was not

* **Read:** the README of HiFiAdapterFilt, nothing else of it. From it came: the kinds of input (it names `.bam`, `.fastq`, `.fastq.gz`,
  `.fq` and `.fq.gz`: a PacBio BAM, and FASTQ packed with gzip or not), the defaults of 44 for the least length (`-l`) and 97 for the
  least percent identity (`-m`) of an adapter match, a thread count (`-t`, for blastn, default 8), an output folder (`-o`), a file
  prefix (`-p`), and the four outputs (`{prefix}.contaminant.blastout`, `.blocklist`, `.filt.fastq.gz`, `.stats`; the first is said to be
  the "output of BLAST search"). **Not from it, but this program's own:** FASTA as an input (plain or packed with gzip), the files
  being named on the command line (in the original `-p` is the prefix of the file to read, and of what is written; here the inputs are
  named and `-p` only names what is written), `-t` meaning every core when it is 0 or left out (the original's default is 8), and the
  columns of the table (the README does not say that they are BLAST's `-outfmt 6`). The paper itself was not read; only its title,
  which the README cites, was seen.
* **Not read:** its scripts, its adapter database, BLAST+ or its parameters, and the UniVec entry NGB00972.1. The repository is under the
  GPL-3.0 (its README says public domain in the United States; it is treated here as GPL), so none of it was looked at. This code is
  written anew in Rust, and is MIT like the rest of the program.
* **Not run:** HiFiAdapterFilt and BLAST were not run beside this code, so nothing here says that it finds what they find.

## Options

| Option | Meaning | Default |
|---|---|---|
| `INPUT...` | one or more files of reads. The original runs on every sequence file of the working directory when given none; here the files must be named, and `-` (standard input) is not read | required |
| `-p`, `--prefix PREFIX` | the start of the names of the four files, which go under `-o` (one that is an absolute path is used as it is, and `-o` is then not used); only with one input | the name of the input without a last `.gz` and then a last `.bam`, `.fastq`, `.fq`, `.fasta`, `.fa` or `.fna` (any case); a name left empty by that is used whole |
| `-o`, `--outdir DIR` | where the files go; made (with the folders above it) when it is not there | `.` |
| `-l`, `--min-length N` | the least length of a hit, in columns of its alignment (at least 1) | 44 |
| `-m`, `--min-match P` | the least identity of a hit, in percent of its columns (above 0, at most 100) | 97 |
| `-t`, `--threads N` | the most threads that search; 0: one for each core. The files are the same whatever N is. Reading and the gzip packing of the output are done by one thread | 0 |
| `--adapters FASTA` | the adapters, in place of the built-in one; can be given again, and the files are joined. Packed with gzip or not | built-in |
| `--flag=value` | every option that takes a value can be written so; `--` ends the options | |
| `-h`, `--help` | the usage | |

`-f` and `-r` (the mode of HiFiAdapterFilt that takes a report of NCBI FCS-adaptor) are refused with an explanation: see "Not done".

Exit status: 0 done (also for the help); 1 work that failed (a file that cannot be read, is cut short or is not what it says, an adapters
file that is wrong, a file that cannot be written); 2 a command line that is wrong, which includes an output that would be written over
a file that the run reads, or two inputs that give one prefix. Those are found before any file is opened for reading or written.

## Inputs

The kind of a file is told by its first bytes, not by its name. A file packed with gzip is unpacked first, so a file of several gzip
members (bgzip, `cat a.gz b.gz`) is one file. Files are read as they come, a batch at a time: a batch ends at 20,000 reads or 32,000,000
bases, whichever comes first (this program's own numbers; the answer does not depend on them, which is tested with batches of 1 read).

* **PacBio BAM** (`BAM\1`, packed as BGZF, through the program's own BAM reader): every record is a read, the bases as the file has them
  (not turned by the flag of the record), with its name and its qualities. A record without qualities (all ones) is written with the
  quality `I` (Phred 40) at every base; a Phred score above 93 is written as `~` (93). Flags are not looked at, so an aligned BAM that
  holds secondary or supplementary records would give a read for each of them. A file cut short (no end block of BGZF) is an error, and so is a BAM that is not packed as BGZF (the message then says that the end block is missing). SAM
  text is not read. A file named `.bam` that holds nothing is an error.
* **FASTQ**: four lines to a record; empty lines or lines of blanks between records are passed over, and a read of no bases is an empty
  second line. The third line must begin with `+` and is not otherwise looked at. The qualities must be as long as the bases and
  between `!` and `~`; the bases may be any printable characters (a letter that is not A, C, G or T never matches). A line end of CR LF is
  taken as LF.
* **FASTA**: a record is a line with `>` and the lines to the next one, of any length; blank lines are passed over. A header with no
  bases is a read of no bases.
* A file with nothing in it, or only blank lines, holds no reads and gives four files of zeros (said on the standard error).
* **The name** of a read is its header up to the first blank (a space, a tab or another ASCII blank). A read without one is an error. The header
  is kept as the bytes it is: one that is not UTF-8 (a Latin-1 letter, say) is written back, and put on the blocklist and in the table, byte
  for byte. Names are not compared with each other:
  each record is judged for itself, so of two records with one name only the one with an adapter is removed (the blocklist, being names,
  cannot tell them apart if it is used by another program).

## Outputs

Four files for each input, in `OUTDIR` as `PREFIX.…`, and nothing else. They are all put in place at the very end of the run, so that a run
that fails (a second input that is cut short, a disk that is full) leaves no file of any of the inputs, and a file that was there before is
then as it was. Each is made beside its place as `PATH.PID.tmp` and renamed; a file that is there is replaced. The renames are made one
after another: one that fails after others were made (which no test makes happen) would leave those.

* **`PREFIX.contaminant.blastout`**: the hits that pass, one a line, in the order of the reads and then of the place in the read, as BLAST's
  `-outfmt 6` has the columns (tab separated): query (the name), subject (the name of the adapter, first word of its FASTA header),
  percent identity (three decimals), alignment length (columns), mismatches, gap openings, start and end in the read (from 1, in the read
  as it is written), start and end in the adapter (from 1; the start is above the end when the read holds the reverse complement of the
  adapter), e-value (always `-`: **not computed**) and bit score (here **the raw score of the local alignment**, not a bit score).
  Whether the file of the original holds all the BLAST hits or only those that pass is not said in its README; this one holds those that
  pass.
* **`PREFIX.blocklist`**: the name of each removed read, one a line, in the order of the input.
* **`PREFIX.filt.fastq.gz`**: the reads without a hit, in the order of the input, as FASTQ packed with gzip (the quickest level of
  flate2). The header line is the input's whole, and so are the bases and the qualities, byte for byte; the third line is `+` alone. FASTA
  reads, and BAM reads without qualities, are given the quality `I` at every base.
* **`PREFIX.stats`**: a name, a tab and a value a line: `input`, `adapters` (`built-in` or the files given, joined with commas),
  `min_length`, `min_identity_percent`, `reads_in`, `reads_removed`, `reads_kept`, `percent_reads_removed`, `bases_in`,
  `bases_removed`, `bases_kept`, `percent_bases_removed`, `hits_reported`. Percents have four decimals and are `NA` for no reads. The README
  of the original says only "simple math on number of reads removed, etc", so this list is this program's own.

A folder that was made for the files stays, empty, when the run fails after it was made; a run that is killed (not one that fails) leaves its
`.tmp` files. Nothing is written to the standard output; the run says what it did on the standard error, a line for each input.

## The method, step by step

1. **The adapters.** The built-in one is the PacBio SMRTbell blunt adapter, `ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT` (45 bases),
   written as the author of this code knew it. It was **not** checked against the database of HiFiAdapterFilt nor against UniVec
   NGB00972.1, neither of which was fetched or read. With `--adapters` every FASTA record is an adapter in its place (A, C, G, T or U,
   11 to 1,000 bases; any other letter is an error; characters that are not letters are dropped from a sequence by the FASTA reader, and a record with no letter is passed over). Each
   adapter is searched as it is written and as its reverse complement (a sequence that is its own reverse complement is one target).
2. **The seeds.** Every 11-mer of every target is put in an index (two bits a base; a table of one bit for each of the 4^11 possible
   11-mers is looked at first, and then a hash table). 11 is this program's own choice.
3. **A read that is too short** to hold a hit that passes is not searched: its matches cannot be more than its bases, and they must be
   at least `m` percent of at least `l` columns, so a read of fewer than `l` x `m` / 100 bases has no hit. This is exact, not an
   approximation.
4. **The places.** Every 11-mer of the read with only A, C, G and T in it (either case) is looked up. Each place where it stands in a target
   gives a diagonal (the place in the read minus the place in the target). The diagonals of one target are sorted and joined into a stretch
   while each is within `slack` of the one before it and no further than the length of the target from the first one; `slack` is
   ceil((100 - m) / 100 x the length of the target) + 2, which is the number of gaps a hit that passes can hold, and two more. The stretch
   of the read is from `slack` before the first diagonal to the length of the target and `slack` after the last, within the read. A place
   is held once for each diagonal, as often as it is found (a read of 20,000 A and an adapter of 1,000 A would otherwise hold 20 million
   places at once; the list is cut down each time it has doubled, which a test checks).
5. **The alignment.** The whole target is aligned with the stretch by a local alignment (Smith-Waterman with affine gaps, Gotoh). A match
   scores +2 and a mismatch -3; a gap of g columns costs 5 + 2 g; a letter is a match only with itself, so N never matches. Where scores
   are equal the cell found first (by target, then by read) ends the alignment. The traceback counts the columns (gap columns included),
   the matches, the mismatches, and the gaps (each run of gap columns once).
   `crate::seq::align` was not used: it is an alignment of whole sequences with free ends, and gives no coordinates.
6. **A hit** is an alignment with at least `l` columns and at least `m` percent matches among its columns: identity = matches / columns,
   length = columns, as the columns of a BLAST HSP. There is no e-value and no other test. A hit that is also found from another stretch
   is listed once (a test: an adapter of a 5-base unit nine times, whose copy of 44 bases is reached from two stretches). One alignment is made for each stretch (the best in it), so two copies of an adapter within one stretch are not both
   listed; they are, when their seeds fall into two stretches.
7. **The read** is removed when it has at least one hit anywhere: at either end or inside, on either strand.

### Whether a hit that could pass can be missed

A hit is looked for only where an 11-mer of the adapter stands exactly in the read. An alignment of `c` columns with `e` columns that are
not matches has `e + 1` runs of matches at most, so one run of at least ceil((c - e) / (e + 1)) matches; when that is 11 or more for every
`c` the hit may have, no hit that passes is missed by the seeds. The program works this out for `-l`, `-m` and the longest adapter, and says
so on the standard error when it is not so. In the tests: it holds for 44 and 97, for 44 and 95 and for 20 and 100; it does not hold for
44 and 90, for 20 and 95 and for 5 and 100. That every hit is found once the seeds point at it depends on the stretch holding it and on the best alignment of the stretch being the one
that is reported. That was checked (`tests/seeds.rs`) against the best alignment of the adapter anywhere in the whole read, found with no
seeds at all (the aligner of `local.rs`, whose score `tests/local.rs` checks against a plain Smith-Waterman on 4,000 random pairs): the
built-in adapter, on both strands, in a read of its own and with 40 other bases on either side or both, with every one change, missing
base or added base, and every pair of two of them, at the 13 places that are the worst (the ends, the middle, next to each other: 40,776
reads), at `-m 95` too (the same reads), at all 46 places in a run that is left out of the usual run (`--ignored`: 521,320 reads, about
half a minute), and with three to six at random, the ends over-represented (24,000 reads). In every one the search reports a hit if and
only if the best alignment of the whole read passes, and every hit says what the read and the adapter hold (the columns are the pairs and
the bases that have no partner; a hit without a gap has the matches that comparing the read with the adapter on the strand given counts;
the start is above the end exactly on the reverse strand). Two copies of the adapter in one read (five kinds, with and without a change,
a missing or an added base, on either strand, 0 to 100 other bases apart: 275 reads) are two hits, where they were put. The claim is for
the built-in adapter at the defaults and at `-m 95`; other adapters, and two copies that overlap, were not tried.

**A hit that passes by the numbers is not always found, by design.** A hit is the best-scoring local alignment, as a BLAST HSP is, and an
error two or three bases from an end of the adapter costs more than the bases beyond it earn, so the alignment stops short of it. Of the
364 single edits of the adapter on one strand (135 bases changed, 45 missing, 184 added), 28 give **no hit** at 44 and 97 although a
piece of 44 or 45 columns with one column that is not a match is in the read: the changes of the 2nd base from either end to any of the
three other bases (6; 45 columns at 97.8 percent, but the best alignment is the 43 columns beyond the change, exact), the 2nd to 4th and
the 42nd to 44th base missing (6), and a base added before the 3rd, 4th or 5th base or before the 42nd, 43rd or 44th (16, not every base
at each place). This was worked out by a plain Smith-Waterman in another language and is pinned by a test. If BLAST cuts its alignments
the same way, the original misses the same reads; that was not checked. Among the reads of the test of all places (one or two edits),
11,308 of the 521,320 reads hold such a piece without being a hit; for each the test requires the best alignment to be exact and under 44 columns.

## What is this program's own choice

The README gives none of these; none is claimed to agree with the original.

* The search itself: no BLAST; seeds of 11; the stretches and their slack; the local alignment and its scores (+2, -3, gap 5 + 2 g: the
  numbers the author remembers as the defaults of BLAST's `-task blastn`, which were **not checked**, and the parameters that
  HiFiAdapterFilt passes to BLAST are not in its README); one alignment per stretch.
* Hits count by length and identity of the alignment alone; there is no e-value. A local alignment drops the end bases that do not pay for
  themselves: with these scores a mismatch at the first base of an adapter takes that base off (44 columns), and one at the second takes
  two off (43 columns, so it is no hit at `-l 44`); one at the third base is kept. The same at the other end.
* The built-in adapter and its name `SMRTbell_blunt_adapter`; that `--adapters` replaces it and does not add to it.
* That the table holds the hits that pass; that its score column is the raw score; the layout of the stats file.
* The kinds of input that the README does not name (FASTA, plain or packed with gzip) and what is done with each (the quality `I`, the cut
  at `~`, the header kept whole, the third line `+` alone, every BAM record taken, names compared record by record); the batch sizes; the
  level of gzip; `-o` as a folder made when it is not there; the prefix from the file name; `-p` only with one input; that `-t` is every
  core by default (the original's is 8); that the table has the columns of BLAST's `-outfmt 6`; that a missing input is a failure and that
  an empty one is not; all outputs put or none; the exit codes.

## Measured in the tests

All from the tests in `src/seq/hifiadapt/tests/`, run with `cargo test --bin helixloom hifiadapt`. The reads are simulated: random bases
(a deterministic generator) of 5,000 to 20,000, with substitutions at 0.06 %, insertions at 0.02 % and deletions at 0.02 % (0.1 % in all),
and the adapter planted at known places. Nothing was run on real reads.

| What | Result |
|---|---|
| 36 simulated reads; the adapter planted at the 5' end (3 reads), 3' end (3), inside (3), as reverse complement at the 5' end (3) and inside (3), inside with one base of 45 changed (3), and that reversed (3): 21 with an adapter, 15 clean | the blocklist is the 21 names in order; the filtered FASTQ is the 15 clean reads in order, byte for byte; the table has 21 lines, each with the planted start and end in the read and 1 and 45 (or 45 and 1) in the adapter; identity 100.000 and score 90 for the 15 exact copies, 97.778 and score 85 for the 6 with one base changed; the stats say 36, 21, 15, 58.3333, the planted bases and 21 hits |
| the same reads at `-l 46`; at `-m 100` | none removed (45 columns are below 46); the 15 exact copies only (97.778 is below 100) |
| an adapter cut to 43 bases | 43 columns, 100 %: no hit at `-l 44`, a hit at `-l 43` |
| an adapter with two bases changed (43 of 45 columns, 95.56 %) | no hit at `-m 97`, a hit at `-m 95` |
| an adapter of 100 bases with four changed (96.0 %) | no hit at `-m 97` and `-m 96.5`, a hit at `-m 96` and `-m 95` |
| one base changed, or one missing, in 45 columns (97.78 %) | a hit (44 matches of 45 columns; for the missing base one gap) |
| 20,000 random bases; poly-A; poly-N; (GGA)n and (ACAAC)n repeats; the empty read | no hit |
| a read that is the adapter only; 44 bases of it; 30 bases of it | a hit; a hit of 44 columns; none |
| the alignment on cases worked out by hand | scores 90 (exact), 85 (one mismatch), 81 (one base missing), 83 (one too many), 73 (three missing) |
| the built-in adapter on both strands, with every one or two of a base changed, missing or added: at the 13 worst places (40,776 reads), at the same at `-m 95` (40,776), at every place (521,320, left out of the usual run) and with three to six at random (24,000) | a hit is reported exactly when the best alignment of the whole read passes; every hit's coordinates, columns and matches agree with the read and the adapter; none was wrong in any of them (`tests/seeds.rs`) |
| two copies in a read: five kinds, 0 to 100 bases apart (275 reads) | two hits, where they stand |
| the 28 of the 364 single edits of the adapter that are no hit at the defaults | the changes of the 2nd base from either end, 6 of the missing bases, 16 of the added bases (listed in the test) |
| the aligner on 4,000 random pairs | the score is the best of a plain Smith-Waterman with three tables; the matches, mismatches and gap opens of the traceback give the score back |
| places of seeds near each other, 4 and 5 apart; 44 and 48 from the first; at 90 percent 7 and 8 apart | one stretch and two; one and two; one and two |
| an adapter of a 5-base unit nine times, a read that holds all of it but the first base | five or more stretches, one hit |
| a header with a Latin-1 letter (and bytes 0xFF, 0xFE) in FASTQ and in FASTA | written back byte for byte; the name as it is on the blocklist and in the table |
| 64.4 percent of 250 columns; a read that has the matches that are needed and no more | 161 matches are enough, and the read is searched |
| an adapter of 1,000 A and a read of 20,000 A | 20,979 places, one for each diagonal, and no list of a million |
| a read with an adapter on each strand, beside a read with one and a clean read | two reads removed, three lines in the table, each name once in the blocklist, 3 hits in the stats |
| 24 of those reads, output with no `-t`, with `-t` 0, 1, 3 and 64, and with batches that end at (reads, bases) of (1, 1), (3, 1,000), (5, 200,000) and (1,000,000, 1) | the four files byte for byte the same in all nine runs, the gzip file too |
| FASTQ and FASTA, plain and packed; a BAM; two gzip members; CR LF; BAM without qualities; a read of no bases | the same blocklist and the same reads |
| `-l 20 -m 90` on 3 reads | the run says that the seeds could miss a hit that passes (a line on the standard error); at the defaults it says nothing of the kind |
| a gzip file cut at a half, at 4 bytes before its end, and after 1 byte; a BAM cut short, or not packed as BGZF; a text file; several wrong FASTQ files | exit 1 with the name of the file and no file written |
| an output that is an input (each of the four), another name of it, the adapters file, a folder in the way, two inputs of one prefix | exit 2, the input as it was, nothing new in the folder |

## Not done

* The mode that takes a report of NCBI FCS-adaptor (`-f` and `-r`): the README does not give the format of the report, so it is refused.
* No search by BLAST, no e-value, no UniVec or other adapter database; only the one adapter built in, and any in `--adapters`.
* Paired or demultiplexed handling, adapters trimmed out of reads (a read with an adapter is removed whole, as in the original), a
  report of where in the read the adapter was beyond the table.
* Reading from the standard input, SAM text, the default of working on every file of a folder.
* Aligned BAM files are not handled specially (flags and orientation are not looked at).

## Not compared

* The output has not been compared with that of HiFiAdapterFilt or BLAST on any reads, simulated or real: how many reads it removes
  beyond or short of them is unknown.
* The built-in adapter sequence is not checked against any database or against the files of a real SMRTbell prep.
* No real HiFi reads (BAM or FASTQ) were run. By hand, on a Mac that was heavily loaded by other jobs, a FASTQ of 2,000 random reads of
  15 kb (60 Mb) and one of 6,000 (180 Mb) took about 100 MB at the most (`/usr/bin/time -l`) and 0.5 s and 1.4 s with every core;
  300,000 reads of up to 120 bases took 19 MB and 2.3 s, the same output with one thread. That is a measurement by hand of a debug
  build, not a test and not of a real file.
* Whole copies of the adapter, and copies with one to six changes, missing bases or added bases, were planted (above). An adapter cut at
  the end of a read is by the rule of `-l` and `-m` no hit, which was tested for 30, 43 and 44 bases. A read of one letter against an
  adapter of one letter (1,000 bases against 20,000) is held in memory a place for each diagonal and not for each pair of positions, which
  a test checks.
* The files are put in their places by renaming, one after the other, at the very end. A rename that fails after others were done (a
  folder made read-only at that moment) would leave those; that was not tried.
