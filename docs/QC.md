# A quality report on reads

`helixloom qc` says what a set of reads is like, as one page of HTML or as text, a table or JSON. It is stage 3 of plan 2.9 in
`docs/ROADMAP.md`, in the manner of fastp's report. fastp is MIT; FastQC and MultiQC are GPL, and **only what their manuals say they measure
was used, no source**.

```
helixloom qc reads_R1.fastq reads_R2.fastq -o report.html
helixloom qc --format tsv nanopore.fastq
helixloom qc --adapter mine=ACGTACGTACGT reads.fastq -o report.html
```

`READS` are FASTQ or FASTA files, packed with gzip or not, held in memory (about three times the size of the unpacked reads); **several files make one report** (pairs are not told apart). The report goes
to the standard output unless `-o` names a file. In a pipeline file it is the step `qc` (`docs/PIPELINES.md`), one report for each file.

| Option | Meaning | Default |
|---|---|---|
| `--format html\|text\|tsv\|json` | the form of the report | `html` |
| `-o`, `--output FILE` | write it here | standard output |
| `--title TEXT` | the title of the page | `Read quality report` |
| `--adapter SEQ` or `NAME=SEQ` | look for this adapter (A, C, G, T, N; at least 4); give it again for more. **Given, it replaces the list below** | Illumina TruSeq read 1 and 2, Nextera, Illumina small RNA |
| `--length_bins N` | the bins of the length distribution | 20 |

## What is counted

| Number | How |
|---|---|
| reads, bases, shortest, longest, mean and median length, N50 | N50: the length such that reads that long or longer hold half the bases |
| GC and N | percentages of all bases |
| mean quality, Q20, Q30 | Phred scores, over all bases that have one; reads of FASTA have none |
| lengths | a histogram of equal bins from the shortest to the longest |
| mean quality of a read | the number of reads at each mean, rounded to a whole number |
| by position | mean quality (none where only reads of FASTA reach) and the share of A, C, G, T and other, along the read. When the longest read is over 100 bases, positions are grouped so that there are at most 100 groups along it |
| adapters | the number of reads with each adapter, found the way fastp finds it to trim (at least 5 bases of overlap, one difference in 8). A read of up to 300 bases is searched whole; a longer one only in its first and last 150 |
| duplicates | reads whose bases are **exactly** those of a read before them (compared by a 64-bit fingerprint; the other strand does not count) |

The page has the numbers and the charts in one file, drawn as SVG, with **no script and nothing loaded from outside**, and follows the dark
setting of the system. The table (`tsv`) holds the single numbers only; `json` holds the distributions too.

## Not done, and not known

* **Not compared with fastp or FastQC**, and not run on real data: the numbers are checked on made-up reads whose answers are known.
* No passes and warnings (FastQC's traffic lights), no per-tile quality, no over-represented sequences or k-mers, no insert sizes, and no
  report that joins several samples (what MultiQC does).
* **The adapter count is loose by design**: 5 bases of overlap at the very end of a read are found by chance in about one read in a thousand,
  for each adapter. Look at the numbers well above that.
* Duplicates are exact copies only: with the error rate of long reads the number is near 0 even when a library has many.
