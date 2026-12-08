# Assembly statistics and editing (`helixloom gfastats`)

A reimplementation in Rust of **gfastats** (Formenti et al., *Bioinformatics* 2022, 38:4214; <https://github.com/vgl-hub/gfastats>, MIT
licence). Because the licence allows it, its README, its list of instructions and parts of its source (and of its library gfalibs, also
MIT) were read. No C++ was copied. **gfastats was not run, and its output was not compared with that of this program.**

```bash
helixloom gfastats assembly.fa
helixloom gfastats assembly.fa 2900000 -t
helixloom gfastats graph.gfa --discover-paths -o assembly.fa.gz
helixloom gfastats assembly.fa -k changes.sak -o fixed.fa gfa
```

## What is read and what it becomes

FASTA, FASTQ, GFA 1 (`S`, `L`, `J`, `P`) and GFA 2 (`S`, `E`, `G`, `O`), compressed with gzip or not, from a file or standard input (`-`).
GFA lines `W`, `C`, `F` and `U` are passed over, and so are other records of one capital letter (such as the `A` lines of hifiasm) and a
GFA 2 edge that is not an overlap of one end with another.

Everything becomes **segments** (stretches without a gap), **links** between their ends and **paths** (the scaffolds). A FASTA record is a
path; its runs of N or X split it into segments `NAME.1`, `NAME.3` with gaps `NAME.2` between. A graph without paths has no scaffolds and no
contigs until `--discover-paths` makes a path for each chain of segments along its `J` lines.

A GFA 2 ordered group (`O`) may name segments, gaps and edges; one that names another group is refused, and so is one that follows an
edge that is not an overlap of one end with another. A group (or a `P` line) that names a segment left out by the lists, or an edge or gap
of one, goes with it.

Segments that overlap are not made shorter: `-i`, `-e`, a region and `--homopolymer-compress` are refused when one of them would shorten a
segment that an overlap of a link or path reaches, since the overlap would no longer count the same bases.

A gap or a jump longer than 2^30, or a segment said to be longer than 2^40, is refused as a mistake in the file.

## What is written

* **Summary** (the default; `-t` for tabs): scaffolds, contigs and gaps (count, total, average, N50, auN, L50, largest, smallest; NG50, auNG
  and LG50 with a genome size), base composition, GC, soft-masked bases, segments, gaps, paths, and for a graph its edges, degree,
  components, dead ends, bubbles (`--out-bubbles` lists them), circular segments and paths.
* `--nstar-report`, `--path-report`, `--segment-report`.
* `-b a` AGP 2.1; `-b s|c|g` BED of scaffolds, contigs or gaps; `-s s|c|g` their names and lengths.
* `-o fasta|fastq|gfa|gfa2`, or file names with those endings, `.gz` to compress. FASTA and FASTQ give the paths, then each segment that no
  path holds. FASTQ writes `!` where there is no quality. With a file, the summary is written to standard output too.
* A file is never written over when the run reads it (the input or a list of changes), nor is anything that is not a plain file. All
  outputs are first written beside their places (`NAME.<number>.tmp`) and then put there, so that when one cannot be written there, none is touched (an output that is locked in its place is only found at its turn).
  Because a file is replaced rather than written into, another name for it (a hard link) keeps the old content.

## Changes, in the order they are made

1. what is kept: `-i`, `-e`, a name or `NAME:START-END` after the genome size (as BED: from 0, the end not included), and
   `--homopolymer-compress N` (runs longer than N become one base; runs of N or X are gaps and stay as long as they were);
2. `--discover-paths`;
3. `-a FILE.agp`: the paths become the objects of the AGP file; a `W` line names a path of the input, or a segment;
4. `-k FILE`: one instruction to a line, fields by tabs or blanks (below);
5. `--remove-terminal-gaps`;
6. `--discover-terminal-overlaps [N]`: a link for each two ends that share N bases or more exactly (default 1000; N may be at most 20000,
   and a longer overlap is not found);
7. `--sort`.

| instruction | what it does |
|---|---|
| `JOIN path1+ path2- distance gap name` | one path of two with a gap between; `path(start:end)` takes a stretch (from 1, both included). A path used whole is used up |
| `SPLIT contig1 contig2 name1 name2` | cuts the path between two contigs that follow each other, dropping the gap. Each keeps its whole segment: where they overlapped, the shared bases are in both |
| `EXCISE segment distance gap` | the segment and the gaps beside it become one gap |
| `REMOVE segment` | takes out the segment and the paths that hold it |
| `EXCLUDE path` | takes out the path and the segments no other path holds |
| `ERASE segment:start-end` | cuts bases (from 0, the end not included). An overlap of a path or a link can be cut from the end of the segment where it lies (a cut that starts in its middle is refused, and so is any cut into an overlap that has insertions or deletions), and loses what was cut from it; a segment left empty is taken out, and so is a path left with no segment |
| `RVCP name` | reverse-complements a path, or else a segment; its links and jumps stay on the same bases, and the paths lose their overlaps with it |
| `INVERT segment` | reverses a segment without complementing; its links go, since their overlaps are no longer true |
| `RESIZE gap size` | the gap's length |
| `MASK path start end [distance]` | that stretch of the path (from 0, end not included) becomes a gap; a segment no path holds any more is taken out |
| `CLEAVE segment position name1 name2 [edge]` | two segments where one was; `edge` links them. A cut inside an overlap of a path moves the shared bases, so that the path reads as before; a link whose overlap is longer than the half at its end is dropped |
| `RENAME path name`, `COMMENT path text` | |

## Where this differs from gfastats on purpose

* The letters of a gap are not kept, only its length: a run of `n` comes back as `N`.
* AGP gaps are written as AGP 2.1 has them (`N`, length, `scaffold`, `yes`, `unspecified`), not with the gap's name.
* With both `-i` and `-e`, what is in the first and not in the second is kept.
* A bubble is counted once: segments with one neighbour at each end that share both neighbours, or one such segment beside a direct link.
* N50 and its kin are found with whole numbers. A lowercase `n` in a gap is not counted as soft-masked.
* `JOIN` onto the name of another path is an error (gfastats adds to that path). `MASK` may cover more than one segment.
* `-o` before the input takes one value, so that the input is never taken for a file to write, and the input is never written over.
* A GFA path that takes a part of a segment writes that part as a segment `NAME:from-to` (with `_2`, `_3`, … when something else has
  that name).
* A tab in the comment of a path is written to a graph as a blank. A segment taken only in parts is not written
  whole: its links and jumps go to the part that holds that end, and are left out when no part does, or when a link's overlap is longer
  than that part.
* A GFA 1 `P` line says its overlaps when it has any, even when the file read said `*` and they came from the links.
* A `J` line of unknown length (`*`) is 100 bases, as NCBI writes gaps of unknown length.
* Gaps at the two ends of a path are written to GFA 1 as `J` lines from the end segment to itself, with a tag `pn:Z:PATH` that says whose
  gap it is, and read back as gaps of that path. A `J` line without the tag (as gfastats writes it) goes to the first path that has that end. Every `J` line from a segment to itself that this program writes
  says whose gap it is (`pn:Z:`), or that it is no path's (`np:i:1`).
* A segment whose name holds `+,`, `-,`, `+;` or `-;` cannot stand in a `P` line: GFA 1 is refused for it, GFA 2 is not.
* A path that is all gap (after `MASK` or `EXCISE` of all it had) is written as FASTA; GFA cannot hold it, and says so.

## Not done

`--locale`, `--verbose`, the instructions `COMPRESS` and `DECOMPRESS`, and threads (`-j` is accepted and not used). Everything is held in
memory. The bases of GFA walks are not read.
