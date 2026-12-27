# Genome size and heterozygosity from k-mers, after GenomeScope

`helixloom genomescope` takes the k-mer spectrum of short reads and, without a reference or an assembly, estimates the size of a diploid
genome, its heterozygosity, how much of it is repeated, and the error rate of the reads. It is plan 2.19 of `docs/ROADMAP.md`.

```sh
helixloom kat hist -k 21 -o reads.hist reads_1.fq.gz,reads_2.fq.gz
```

```sh
helixloom genomescope -o genomescope reads.hist
```

For a small genome the reads may be given in the place of the spectrum, and are counted here:

```sh
helixloom genomescope reads_1.fq.gz reads_2.fq.gz
```

## Where it comes from, and the licence

[GenomeScope](https://github.com/schatzlab/genomescope) is under the **Apache-2.0** licence. Its script `genomescope.R` was read, and the
model, the rounds of fitting, the choice between fits and the report follow it; the program is written anew in Rust. The paper is Vurture
*et al.*, "GenomeScope: fast reference-free genome profiling from short reads", *Bioinformatics* 2017, 33:2202,
[doi:10.1093/bioinformatics/btx153](https://doi.org/10.1093/bioinformatics/btx153). **GenomeScope itself was
never run** (R is not installed): nothing says the two give the same numbers.

## What it reads

* **A spectrum**: lines of a coverage and a number of k-mers, as `jellyfish histo` or `helixloom kat hist` write them, packed with gzip or
  not. Lines that start with `#` are passed over; a `# k: N` line gives `k`. The line of coverage 0 and **the last line are left out**, as
  the last line of a `histo` holds everything higher. Coverages that are not listed count as nought.
* **Or reads** (FASTA or FASTQ, packed or not, several files): their k-mers are counted in memory (`k` is 21 unless `-k` says another),
  and the read length is their mean length.

## What it does

The spectrum is explained by four negative binomial peaks, at one to four times the coverage of a k-mer that is on one of the two copies:
five numbers are fitted (the share of the genome that is duplicated, the heterozygosity, that coverage, the overdispersion and a length).
The fit is made from two first guesses of the coverage (the highest point of the spectrum, and half of it), in four rounds that leave out
more and more of the low coverages where the errors are. The fit with the least left over wins, except that between two that are nearly
as good the one with ten times the heterozygosity is kept. What the model does not explain at low coverage is taken to be errors.

## What it writes

Without `-o`, the summary goes to the standard output. With `-o DIR`:

| File | What is in it |
|------|---------------|
| `summary.txt` | heterozygosity, haploid, repeat and unique length, model fit and read error rate, each as a lowest and a highest likely value (two standard errors either way) |
| `model.txt` | the five fitted numbers with their standard errors |
| `plot.svg`, `plot.log.svg` | the spectrum with the model, its unique part, the errors and the peaks, on a linear and a logarithmic scale |

When no fit converges, the figures are -1 (as in GenomeScope), a warning is printed and the program still ends with status 0.

## Where it differs from `genomescope.R`

* The fit is by Levenberg and Marquardt with at most 200 steps (50 over more than 10,000 coverages), where the script uses R's `nls` with
  at most 20: the two need not stop at the same numbers, nor fail on the same data.
* A fit that does not say what the heterozygosity is (a standard error above 50 %) is not used. Without this rule a genome with no
  heterozygosity was reported at half its size.
* The overdispersion has a floor just above nought, and a fit that ends on it is taken when it accounts for half of the k-mers. Reads
  spread more evenly than a Poisson process gives (simulated ones can be) have their best fit there.
* The read error rate is the exact root of the script's equation.
* A spectrum with coverages left out (`jellyfish histo` without `--full`) has them as noughts, where the script counts rows.
* A fit whose lowest likely coverage is below 1 is not used.
* Reads may be given instead of a spectrum. The plots are SVG; there is no `progress.txt` and no web page.

## Not built

GenomeScope 2.0 (polyploid genomes); a window; a workstation job.

## What was tested, and what was not

* Spectra made from the model itself; and reads of 100 bases simulated from a random diploid genome of 100 kb with 1 % of its places
  different between the copies, 0.5 % wrong bases and 60 times coverage. There the heterozygosity came out at 0.95 to 0.96 %, the length at
  99.8 to 99.9 kb and the error rate at 0.49 %.
* **A genome with little or no heterozygosity, or a haploid one, has a single peak, and it can still be taken for the peak of one of two
  copies: the length then comes out at half.** The rule above cures the simulated cases that were tried, not every one: a noise-free
  single peak and some very uneven spectra still give half, with a heterozygosity of some 10 to 17 % and narrow bounds. Compare the length
  with what you expect, and look at the plot.
* **The repeat length of a genome without repeats came out slightly below nought** (-173 bases), because it is the difference of two
  estimates.
* **Never run on real reads, on a spectrum written by jellyfish, or beside GenomeScope.** A real genome has repeats, uneven coverage and
  contamination that the simulation does not.
