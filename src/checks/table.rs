//! The table of checks. Every line here is a claim to a person who has to decide whether to trust a result: write what a test
//! really compares, the tolerance it really uses, and what nobody has compared yet. A test that is left out of the usual run
//! (`#[ignore]`) is not listed under `tests`; say in `limits` that it exists and what it needs.

use super::{Check, Standard};

const CLONING: &str = "Sequences and cloning";
const SIGNALS: &str = "Sequencing signals and reads";
const ALIGNMENT: &str = "Alignment";
const TREES: &str = "Trees";
const SPECIES: &str = "Species trees";
const STRUCTURE: &str = "Structure";
const MOTIFS: &str = "Motifs and domains";
const PIPELINES: &str = "Pipelines and other programs";

pub const CHECKS: &[Check] = &[
    Check {
        group: CLONING,
        analysis: "Melting temperature (Tm)",
        standard: Standard::Reference,
        against: "The original program's own Tm procedure, on eleven oligos, one of them at a second setting of DNA and salt.",
        result: "Equal to the tenth of a degree that is shown.",
        limits: "Eleven oligos, not a random set. The number is as good as the original's method, which takes the DNA and salt concentrations and nothing else.",
        tests: &[("src/seq/dna.rs", "melting_temperature_matches_the_original")],
    },
    Check {
        group: CLONING,
        analysis: "Primer design (Primer3)",
        standard: Standard::Reference,
        against: "primer3 itself, built from its source: its melting temperature for ten oligos, and the pairs it designs around a target and anywhere in a template of 1,000 bases.",
        result: "Melting temperatures agree to 1e-8 °C; the pairs have the same places and product sizes, and penalties within 1e-5.",
        limits: "One template. Not ported from primer3: the thermodynamic dimer and hairpin checks (its older complementarity scores are used), template mispriming, internal oligos, excluded regions and several product-size ranges; with those options primer3 chooses differently.",
        tests: &[
            ("src/seq/primer3.rs", "melting_temperature_matches_primer3"),
            ("src/seq/primer3.rs", "pairs_around_a_target_match_primer3"),
            (
                "src/seq/primer3.rs",
                "the_best_pairs_anywhere_in_a_template_match_primer3",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "TaqMan probe design (between the primers)",
        standard: Standard::Independent,
        against: "A plain restatement of the rules, written apart from the program for the rules themselves (the melting temperature, the dimer scores, the enumeration and the weights are the program's own, so a misreading shared there would pass): every placement, strand and length between the primers of eight pairs, judged one by one, for four settings, and, for the best assays as a whole (the best pairs, each with its best probe, for upper and lower case), against the same search over forty pairs. The probes the program lists are exactly those that pass, with the penalties that the text of the module gives. The rules are Applied Biosystems' published ones, as the defaults are written (and a test pins the defaults): no G at the 5' end, no run of four G, G+C 30 to 80 %, at most 30 bases, a melting temperature about 10 °C above the primers, primers close to the probe without overlapping it. The guidance says only to avoid runs of other bases: the limit of four, the window of 6 to 14 °C around the 10, the smallest size of 18 and a gap of one base are this program's choices.",
        result: "The same set of probes and the same penalties (within 1e-9), for every pair and setting tried (and at least one probe passes in each setting); the G+C limits are tried at exactly 30 and 80 %.",
        limits: "Not compared with Primer Express, nor with primer3's internal oligo, on the same template. The melting temperature is primer3's (SantaLucia, 50 mM salt) and is placed against the primers' by a difference; Primer Express's own numbers differ, and the 10 °C is a guideline for its calculator. The weights of the penalty are this program's choice. Minor-groove-binder probes are not modelled; no check that the probe is unique in a genome or avoids a known variant. The preference for more C than G is widely quoted but was not in the Applied Biosystems documents read, so it is only a small penalty.",
        tests: &[
            (
                "src/seq/probe/tests.rs",
                "the_probes_for_a_pair_are_all_of_those_that_pass_and_the_best_comes_first",
            ),
            (
                "src/seq/probe/tests.rs",
                "every_probe_found_follows_the_rules_and_lies_between_its_primers",
            ),
            (
                "src/seq/probe/tests.rs",
                "each_rule_on_its_own_refuses_what_it_names_and_nothing_else",
            ),
            (
                "src/seq/probe/tests.rs",
                "the_assays_are_the_best_pairs_each_with_its_best_probe_for_any_case_of_the_template",
            ),
            (
                "src/seq/probe/tests.rs",
                "the_g_plus_c_limits_are_inclusive_at_thirty_and_eighty_percent",
            ),
            (
                "src/seq/probe/tests.rs",
                "the_defaults_are_the_published_guidelines_and_the_choices_the_module_names",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "Annotation files (GFF3 and GTF): transcripts, sequences, filters",
        standard: Standard::Known,
        against: "Cases worked out by hand: a gene of two exons and an intron on each strand (the same gene on the minus strand is the reverse complement with its coordinates mirrored), a CDS that begins in the middle of a codon (phase 1 and 2), a stop inside, the same gene as GFF3 and as GTF, UTR and codon lines that must be left out, exons made from CDS and UTR, a CDS with no parent and a gene with CDS under it (bacterial annotations), an exon with two parents, features in several lines with one ID, names with the characters GFF3 escapes. What is written (GFF3 and GTF) is read back to the same transcripts. Every filter, every error with its line, and the command with its outputs.",
        result: "Every sequence, protein, coordinate and refusal is what the test says by hand.",
        limits: "Not compared with gffread itself: its repository's examples (an annotation, a genome, the outputs its test script expects) would be the test, and fetching them is a download not yet asked for. Taken on trust from its documentation and not verified: that the stop codon at the end is left out of the protein, that the phase trims the first segment of the CDS, and the symbol for a stop inside. Only the standard genetic code. Merging transcripts into loci (-M), BED, TLF and the other options of gffread are not done. The features put on a sequence were not compared with another program's.",
        tests: &[
            (
                "src/seq/gff/tests.rs",
                "the_spliced_transcript_the_cds_and_the_protein_are_cut_from_the_genome_as_the_annotation_says",
            ),
            (
                "src/seq/gff/tests.rs",
                "a_gene_on_the_minus_strand_gives_the_same_transcript_and_protein",
            ),
            (
                "src/seq/gff/tests.rs",
                "a_cds_that_begins_in_the_middle_of_a_codon_loses_the_bases_its_phase_says",
            ),
            (
                "src/seq/gff/tests.rs",
                "gtf_gives_the_same_transcript_and_start_and_stop_codon_lines_are_ignored_when_there_is_cds",
            ),
            (
                "src/seq/gff/tests.rs",
                "what_is_written_is_read_back_the_same_as_gff3_and_as_gtf",
            ),
            ("src/seq/gff/tests.rs", "the_filters_keep_what_they_say"),
            (
                "src/seq/gff/tests.rs",
                "the_filters_that_read_the_genome_judge_splice_sites_and_stops",
            ),
            (
                "src/seq/gff/tests.rs",
                "an_annotation_becomes_features_of_the_sequence_with_the_strand_the_gene_and_the_product",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "K-mer counting and spectra (after KAT)",
        standard: Standard::Independent,
        against: "A plain string-based counter written apart from the program (every window of random sequences with letters that break windows, lower case and U, canonical by the smaller of the k-mer and its reverse complement as text), for k = 1, 2, 3, 5, 11, 21, 27, 31 and 32; cases worked out by hand (the spectrum, the G+C matrix, the comparison matrix, the section of a sequence); reads simulated from a random genome of 20,000 bases (30-fold, both strands, one base in 200 wrong) whose spectrum has its peak where the k-mer coverage is and whose size comes out within 10 % of the genome; synthetic spectra with one peak and two.",
        result: "Every count equals the plain counter's; the peak of the simulated reads is within 21 to 27 for a k-mer coverage of 24, and the size within 10 % of 20,000.",
        limits: "Not compared with KAT: its program and its example data were not run (that needs a download), so no claim of the same numbers. The genome size is the textbook estimate (k-mers from the valley on over the peak), not KAT's fit of distributions, whose method the pages read do not give; where the first rise after the errors is only a small bump on a long error tail the valley may be put after it. The default k of 27 is the manual's example, not KAT's documented default. Counting is in memory (not a human genome); filter, blob, cvg and the plots are not done.",
        tests: &[
            (
                "src/seq/kmer/tests.rs",
                "the_counts_are_those_of_the_plain_way_for_every_length_with_other_letters_and_lower_case",
            ),
            (
                "src/seq/kmer/tests.rs",
                "the_spectrum_the_gc_matrix_and_the_comparison_are_what_they_are_worked_out_to_be",
            ),
            (
                "src/seq/kmer/tests.rs",
                "reads_of_a_simulated_genome_give_a_peak_at_the_coverage_of_the_k_mers_and_the_size_of_the_genome",
            ),
            (
                "src/seq/kmer/tests.rs",
                "a_spectrum_of_errors_and_one_peak_gives_the_valley_the_peak_and_the_size",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Assembly routes as pipeline files (Galaxy plasmid collapse, NanoSeq, multiplex MinION)",
        standard: Standard::Known,
        against: "Reads and contigs of random bases: the adapter, quality tail and length of short reads, the paper's selection of long reads by length and by the worst window of 100 bases, a concatemer of two to five copies, a contig with an overlap of 30 bases and of 25, a start gene on either strand; every setting that is refused; the Galaxy route run whole on simulated short and long reads of a circle with a repeat; stand-in programs that write the files Flye and Medaka write.",
        result: "The short-read route gives the plasmid as one circular replicon of its own length, equal to it up to where the circle is cut, and a second run finds all three steps in the cache while other long reads make only the joining run again; the long-read selection keeps the reads the paper's rule keeps; a concatemer is cut to one unit, a circle is closed at 30 bases and 95 % and not at 25, and a start gene turns the circle to begin at it; the routes have the steps, in the order, and with the numbers that the three sources give, and (in tests that only run on Unix, so that this page cannot name them) Flye and Medaka stand-ins are called with the arguments their documentation gives and their contigs and circles are read back.",
        limits: "Never run on real reads; none of the routes was compared with the program it follows. Flye and Medaka were not run (neither is installed here). The NanoSeq README could not be found again, so its order and numbers are the roadmap's note and how the concatemer and circle checks work is this program's own; the Galaxy paper could not be fetched (only its README was read). No demultiplexing, no basecalling, no evaluation or read quality steps, one file for each sample (pairs joined first), not exported to Snakemake or Nextflow, and the workstation would read the files of the settings from its own disk.",
        tests: &[
            (
                "src/pipeline/asm/tests.rs",
                "the_galaxy_route_runs_whole_and_gives_the_plasmid_as_one_circle_and_the_cache_keeps_it",
            ),
            (
                "src/pipeline/asm/tests.rs",
                "the_nanopore_checks_collapse_a_concatemer_close_the_circle_and_turn_it_to_the_gene",
            ),
            (
                "src/pipeline/asm/reads/tests.rs",
                "the_long_reads_are_selected_as_the_paper_does",
            ),
            (
                "src/seq/circular/tests.rs",
                "an_end_that_repeats_the_start_is_an_overlap_of_that_length",
            ),
            (
                "src/seq/circular/tests.rs",
                "a_contig_of_copies_of_a_unit_is_found_with_its_unit_and_the_number_of_copies",
            ),
            (
                "src/pipeline/asm/tests.rs",
                "the_routes_have_the_steps_of_their_papers_in_order",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Variants and consensus of reads against a reference, and SAM (after samtools and bcftools)",
        standard: Standard::Known,
        against: "Reads simulated from a random reference with a substitution, a deletion of two bases and an insertion of one planted, with the substitutions, insertions and deletions of nanopore reads at 3 to 12 % in all, on either strand; pileups and SAM lines made by hand; qualities worked out apart from the code (212.5 for ten bases of quality 20, 3.18 for two of quality 13, 17.3 and 36.3 for 13 and 14 of 20 reads showing a deletion).",
        result: "The planted substitution, deletion and insertion come out as a VCF at the right places with the right bases and the consensus of the sample, and nothing else; the VCF made from the SAM that the first run wrote is the same one; in a throwaway sweep of 150 runs (3 to 12 % error, depth 15 to 60) there was no false call, and at 6 % error and 30 times depth every planted difference was found, while at 12 % error some insertions and deletions were missed; a read on the other strand is written as its reverse complement with its qualities turned and the bases that were not aligned as soft clips; an insertion is kept after the base before it and not after a deletion or at the start of a read.",
        limits: "The model is this program's own (the paper's formulas could not be read); one copy of the sequence only; base alignment quality is not done and the errors of reads are taken as independent, so qualities are too sure at high depth; insertions are found by the exact bases that reads write; neither samtools nor bcftools was run and nothing was run on real reads (the simulated errors are at random places, which real nanopore errors are not); BAM is read but was never compared with samtools (the BAM files of its tests are written by the tests themselves, and one record is typed byte by byte from the specification); no genotype likelihoods.",
        tests: &[
            (
                "src/seq/variants/call/tests.rs",
                "a_base_that_every_read_shows_is_a_substitution_with_the_quality_that_the_model_gives",
            ),
            (
                "src/seq/variants/call/tests.rs",
                "a_deletion_that_few_reads_show_is_not_called_and_where_the_line_is_depends_on_the_reads_that_do_not",
            ),
            (
                "src/seq/variants/call/tests.rs",
                "an_insertion_that_the_reads_show_is_written_after_the_base_before_it",
            ),
            (
                "src/seq/variants/pileup/tests.rs",
                "an_insertion_with_no_base_before_it_is_not_counted",
            ),
            (
                "src/seq/variants/sam/tests.rs",
                "a_read_that_maps_on_the_other_strand_is_written_as_its_reverse_complement_with_the_qualities_turned",
            ),
            (
                "src/seq/variants/cli/tests.rs",
                "reads_of_a_sample_with_three_planted_differences_give_those_and_the_consensus_of_the_sample",
            ),
            (
                "src/seq/variants/bam/tests.rs",
                "a_bam_file_gives_the_records_that_its_sam_gives",
            ),
            (
                "src/seq/variants/bam/tests.rs",
                "a_record_typed_byte_by_byte_after_the_specification_is_read",
            ),
            (
                "src/seq/variants/bam/tests.rs",
                "a_file_cut_short_or_wrong_inside_is_refused",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Structural variants from long reads (after Severus)",
        standard: Standard::Known,
        against: "Alignments written by hand, one rule at a time; and reads of 3,000 to 9,000 bases with 1 % of each kind of error, simulated from a random genome of 60,000 bases with two deletions (1,500 and 300), an inversion (4,000) and an insertion (250) planted in one of two copies, mapped by this program's mapper, with reads of the unchanged genome as the control.",
        result: "The four planted changes are found, each within 30 bases in its start, end and length, none of them in the control, and the unchanged genome alone gives nothing; deletions, inversions and breakends of every pair of strands are written as the rules say; a call is somatic when the control lacks it or hardly has it.",
        limits: "Severus was not run, so no call has been compared with it; its source was read for the rules (BSD-3). Never run on real reads or on minimap2's alignments. In the simulation the shares of reads with a variant came out low, 0.35 to 0.39 where about 0.5 was expected; the mapper's share of that at the inversion has been mended, and the rest of the cause was not settled. No breakpoint graph, complex event types, VNTR handling, genotypes or phasing output. Speed and memory on a large genome were not measured.",
        tests: &[
            (
                "src/seq/severus/tests/mapper.rs",
                "changes_planted_in_a_random_genome_are_found_through_the_mapper",
            ),
            (
                "src/seq/severus/tests.rs",
                "a_deletion_seen_as_two_pieces_or_in_one_cigar_is_called_with_its_ends",
            ),
            (
                "src/seq/severus/tests.rs",
                "the_two_junctions_of_an_inversion_make_one_record",
            ),
            (
                "src/seq/severus/tests.rs",
                "translocations_are_written_with_the_brackets_of_each_pair_of_strands",
            ),
            (
                "src/seq/severus/tests/filters.rs",
                "a_somatic_call_is_one_that_the_control_lacks_or_hardly_has",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Merging structural variants of several VCF files (after Jasmine)",
        standard: Standard::Known,
        against: "VCF lines made by hand; variants moved a little in five inputs; and the VCF files that this program's structural-variant caller writes for two samples with five variants each, the second 20 bases to the side.",
        result: "A set is written as the first record's line with Jasmine's INFO keys in its order; the moved copies come together again, the same way on every run; the five variants of the two samples merge one to one.",
        limits: "Jasmine was not run, so no output has been compared with it; its source was read for the rules (MIT), and where this program differs on purpose is listed in docs/JASMINE.md. Never run on the VCF of Sniffles or another caller. Iris and the screenshots are not built.",
        tests: &[
            (
                "src/seq/jasmine/tests.rs",
                "two_inputs_with_one_deletion_give_the_first_line_with_jasmines_keys_in_jasmines_order",
            ),
            (
                "src/seq/jasmine/tests.rs",
                "variants_moved_a_little_in_five_inputs_come_together_again_the_same_on_every_run",
            ),
            (
                "src/seq/jasmine/tests/formats.rs",
                "the_records_of_two_samples_called_by_severus_merge_side_by_side",
            ),
            (
                "src/seq/severus/tests/merge.rs",
                "what_the_caller_writes_for_two_samples_is_merged_variant_by_variant",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Genome size and heterozygosity from a k-mer spectrum (after GenomeScope)",
        standard: Standard::Known,
        against: "Spectra made from the model with chosen numbers; peaks narrower than any negative binomial; and reads of 100 bases simulated from a random diploid genome of 100 kb with 1 % of its places different between the copies, 0.5 % wrong bases and 60 times coverage.",
        result: "The numbers a spectrum was made with are fitted again. On the simulated reads the heterozygosity comes out within a twentieth of the 1 % planted, the length within a hundredth of 100 kb and the error rate within a twentieth of 0.5 %.",
        limits: "Never run on real reads or on a spectrum written by jellyfish. GenomeScope was not run (it needs R), so no number has been compared with it; its script was read (Apache-2.0), and the fit is this program's own in the place of R's. Diploid genomes only, and one with little or no heterozygosity can still be reported at half its size. Differences are listed in docs/GENOMESCOPE.md.",
        tests: &[
            (
                "src/seq/genomescope/tests.rs",
                "size_heterozygosity_and_errors_of_a_simulated_diploid_genome_are_found",
            ),
            (
                "src/seq/genomescope/tests.rs",
                "the_model_that_a_spectrum_was_made_from_is_found_again",
            ),
            (
                "src/seq/genomescope/tests.rs",
                "peaks_narrower_than_poisson_are_fitted_at_the_least_overdispersion",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Exact gap-affine alignment of whole sequences (WFA and BiWFA)",
        standard: Standard::Independent,
        against: "The program's own Gotoh aligner, which fills the whole table, with the scores that have the same optimum: 4,000 random pairs of under 60 bases with eight sets of penalties, each both with every cost kept and with every piece cut in two; 4,000 pairs of two letters, where many alignments tie, with random penalties and sizes of pieces; 160 pairs with long gaps, the references of 150 to 1,650 bases; and a gap of 2,000 bases.",
        result: "The same cost in every pair (no tolerance), and every CIGAR takes both sequences whole, marks matches and mismatches truly and costs what is reported. A limit of just the cost gives the alignment, one less gives it up.",
        limits: "WFA2-lib was not built or run. The Gotoh aligner stops at about 6,000 x 6,000 bases: longer alignments are only walked to see that they cost what is reported, not that no other is cheaper (a reviewer's own checker, run once outside the suite over about 45,000 simulated pairs up to 200 kb and one of 20 Mb, found every one exactly optimal; it is not kept). Simulated sequences only, never real ones. End to end only: no free ends, local alignment or two-piece gap costs. It is not always faster than the Gotoh aligner: at 15 % difference in 6 kb pairs it was slower (203 against 141 ms); two unrelated 100 kb sequences were given up at the default limit after 37 s.",
        tests: &[
            (
                "src/seq/wfa/tests.rs",
                "short_pairs_cost_what_gotoh_finds_with_every_cost_kept_and_with_every_piece_cut_in_two",
            ),
            (
                "src/seq/wfa/tests.rs",
                "pairs_of_two_letters_where_many_alignments_tie_cost_what_gotoh_finds",
            ),
            (
                "src/seq/wfa/tests.rs",
                "long_pairs_with_long_gaps_cost_what_gotoh_finds_when_split_at_the_default_and_tiny_sizes",
            ),
            ("src/seq/wfa/tests.rs", "a_gap_longer_than_the_rest_is_found_whole"),
            (
                "src/seq/wfa/tests.rs",
                "what_would_cost_more_than_allowed_is_given_up_and_what_costs_just_that_is_not",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Quality, completeness and phasing of an assembly by the k-mers of reads (a port of merqury)",
        standard: Standard::Known,
        against: "Cases small enough to count by hand (every QV, completeness and spectrum file of two small assemblies; phase blocks on laid-out hap-mers; the formulas of the scripts, with awk's way of printing numbers); reads simulated from random genomes of 30 and 60 kb with 20 planted wrong bases, a deletion of 3,000 bases and a duplication of 1,000; and a trio with a switch of 10 kb and five single-base switches.",
        result: "The QV is within 0.5 of what the planted errors give, the completeness within 0.3 of the share of the genome's k-mers that the planted errors and the deletion leave, the duplicated k-mers are counted as two copies (to 10), the 10 kb switch gives three phase blocks whose ends are within 600 bases of the planted ones, and each lone base switch shows as some 21 hap-mers of the other parent inside its block. Reads listed twice give the completeness of the reads once (a first version, which took a multiplicity that no k-mer has for 0, gave 50.6 % instead of 100 %).",
        limits: "merqury and meryl were never run, and their Java and scripts were read only through a summarising tool, so nothing says the numbers are merqury's. The cut-off for solid k-mers is this program's own rule, which a reviewer showed to fail at very high coverage of a tiny genome (10 kb at 3,000x: 2 % completeness for an error-free assembly) and with uneven coverage; the run now says so when the solid k-mers outnumber the assembly's three times over, but it cannot see every such case. Random genomes up to 1 Mb with no natural repeats, simulated short reads only; counting is in memory, about 30 bytes a base of reads, and a set of over 1,000,000,000 bases is refused. No R plots or blob plots.",
        tests: &[
            (
                "src/seq/merqury/tests.rs",
                "qv_completeness_and_the_spectra_of_two_assemblies_are_what_a_count_by_hand_gives",
            ),
            (
                "src/seq/merqury/tests.rs",
                "the_cut_off_is_one_below_the_first_rise_of_the_histogram",
            ),
            (
                "src/seq/merqury/tests/whole.rs",
                "planted_errors_a_deletion_and_a_duplication_are_what_the_numbers_say",
            ),
            (
                "src/seq/merqury/tests/whole.rs",
                "a_trio_gives_the_planted_switches_the_phase_blocks_and_the_sizes",
            ),
            (
                "src/seq/merqury/tests/whole.rs",
                "reads_listed_twice_have_every_count_even_and_give_the_completeness_of_the_reads_once",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Clustering of long transcriptome reads by gene (after isONclust)",
        standard: Standard::Known,
        against: "Reads simulated from genes made up here, whose gene of origin is known: eight genes of five exons with isoforms that skip an exon and two paralogues that differ at about 3 bases in 20, 250 reads with 5 to 12 % errors and the qualities to match; and six genes of four exons with 60 reads at 1 % errors.",
        result: "The reads of the ONT preset have a homogeneity above 0.99 and a completeness above 0.9 (0.919 in the run that the documents quote), every read is in one cluster, and the same run twice gives the same clusters; the Iso-Seq preset gives homogeneity, completeness and V measure of exactly 1.",
        limits: "Written from the paper and the README of isONclust (GPL-3.0; none of its source was read) and never run beside it, so the clusters may differ from its. Simulated reads only: none real, no homopolymer errors, reads of both strands (by design these give two clusters), no more than 12,000 reads (about 11 times the FASTQ in memory, 83 s). A gene splits at high error rates: with 1 to 25 % errors 30 genes gave 88 clusters (V 0.918, in a reviewer's simulation).",
        tests: &[
            (
                "src/seq/isonclust/tests/whole.rs",
                "reads_of_many_genes_with_isoforms_and_paralogues_are_clustered_by_gene",
            ),
            (
                "src/seq/isonclust/tests/whole.rs",
                "the_iso_seq_preset_clusters_accurate_reads_by_gene",
            ),
            (
                "src/seq/isonclust/tests/whole.rs",
                "the_v_measure_is_one_for_the_truth_and_less_for_a_split_or_a_merge",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Assembly from the overlaps of long reads (a port of miniasm)",
        standard: Standard::Known,
        against: "Cases made by hand, one rule at a time; error-free reads with exact overlaps; and 190 simulated reads with 9 % errors of a random genome of 50 kb, overlapped by this program's mapper.",
        result: "Each trimming and cleaning rule does what miniasm's source says. Error-free reads give an exact stretch of the genome. The noisy reads give one unitig of 49,930 bases that covers 99.86 % of the genome at 91.8 % identity.",
        limits: "miniasm was not run, so no graph has been compared with it; its source was read (MIT). Never run on real reads, on minimap2's overlaps, on a genome with repeats or on a large data set. There is no consensus step: the bases of a unitig are as wrong as those of its reads.",
        tests: &[
            (
                "src/seq/miniasm/tests/whole.rs",
                "error_free_reads_on_both_strands_give_an_exact_stretch_of_the_genome",
            ),
            (
                "src/seq/miniasm/tests/whole.rs",
                "noisy_reads_overlapped_by_the_mapper_assemble_into_unitigs_that_cover_the_genome",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Aligning short reads by seed-and-vote (after Subread)",
        standard: Standard::Known,
        against: "Random genomes with planted answers: reads cut from them on either strand with substitutions, insertions and deletions; references made by hand with a run of one base, a repeat of two, two copies that differ by a few bases, copies in their hundreds, a letter N, and a read that runs past the end; two copies of a stretch searched over every phase of the index for the rule that decides between them.",
        result: "Of 6,000 reads of 100 bases from a random genome of a million bases, 99.97 % with 0.5 % errors were placed where they came from, 99.92 % with 1 %, 98.9 % with 2 % and 74 % with 5 %; reads of 150 and 250 bases, all. A perfect read across a run of one base or a repeat has no gap, one more unit in a repeat is one gap put at its left end, an insertion and a later deletion are both found, a tail that is not of the reference is clipped and not turned into an indel, and the place with more votes is taken, then the better score, then the fewer differences, then the bases covered. In a genome with copies, 0.6 to 1.8 % of the reads that came out with one place were not where they came from.",
        limits: "Never run on real reads and never compared with Subread, BWA or Bowtie (Subread is under the GPL; none of its source was read, and the users' guide not at all). The alignment of the whole read with gaps, its scores, the clipping and the cut-off at 100 tied places are this program's; the paper fills in gaps differently. A subread must match exactly, so reads with many errors are lost (a quarter of 100-base reads at 5 %), short reads more than long. No pairs, no junctions, no BAM, an index held in memory, built again each run, so not for a human genome. Of 103 deliberate breakages 97 were caught, one line that changed nothing was simplified away, and five are not caught: two tie-breaks between equal alignments, two that change nothing and the size of the cap on tied places.",
        tests: &[
            (
                "src/seq/subalign/tests.rs",
                "nearly_every_read_with_few_errors_is_mapped_to_where_it_came_from",
            ),
            (
                "src/seq/subalign/tests.rs",
                "an_exact_read_across_a_short_repeat_has_no_gap",
            ),
            (
                "src/seq/subalign/tests.rs",
                "a_read_with_an_insertion_and_later_a_deletion_has_both",
            ),
            (
                "src/seq/subalign/tests.rs",
                "a_tail_that_is_not_of_the_reference_is_clipped_and_no_gap_is_made_for_it",
            ),
            (
                "src/seq/subalign/tests.rs",
                "the_place_with_more_votes_is_taken_though_another_scores_a_little_better",
            ),
            (
                "src/seq/subalign/tests.rs",
                "of_places_that_tie_the_one_the_subreads_cover_more_of_is_taken",
            ),
            (
                "src/seq/subalign/tests.rs",
                "a_hundred_and_fifty_copies_are_a_hundred_and_fifty_places",
            ),
            (
                "src/seq/subalign/vote/tests.rs",
                "every_place_of_an_exact_read_votes_for_where_it_came_from",
            ),
            (
                "src/seq/subalign/index/tests.rs",
                "every_third_stretch_of_each_target_is_indexed_and_found_again",
            ),
            (
                "src/seq/subalign/fill/tests.rs",
                "the_score_is_that_of_the_papers_formula",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Filtering long reads by length and quality (after Filtlong)",
        standard: Standard::Known,
        against: "Hand-made reads with each threshold at its limit; the README's own numbers (a read all of Q10 has the quality 90, a read of 5 kbp scores 50, a mean quality score of 60 with half the window quality scores 30); the keeping by a target and by a percentage checked against plain loops with whole-number sums on 3,000 random cases; trimming and splitting checked against a base-by-base reading on 4,000 random reads; the bases a reference covers checked against a search of every window; reads cut from assemblies on either strand; and simulated reads with a stated error rate, some with other sequence in the middle.",
        result: "On 3,000 simulated reads of 8.4 % mean error, keeping the best half of the bases by the score cut the mean error of what was kept to 5.5 % and raised the length N50 from 17.5 to 21.2 kb (5.0 % with a mean quality weight of 10); with the genome as the reference, --trim and --split 500 cut each of the 401 reads that carried 1,500 bases of other sequence in two, and none of them was among the best half. Every threshold keeps a read at its limit and drops it just past it, a read of one Phred score has exactly that quality, and a target or a percentage never keeps or throws out more than it says.",
        limits: "Never run on real reads and never compared with Filtlong (GPL: only its README was read, and it gives no formulas, so the length score, the scaling of the mean quality, the combination into a score, the rule for the percentage, ties, the 3 sightings a short-read 16-mer needs and counting both strands are this program's own). FASTQ of four lines, Phred+33, packed with gzip or not; the standard input is copied to a temporary file; no paired reads. A short-read reference is held as a table of 16-mers (ten to twenty bytes each). Of 142 deliberate breakages 135 were caught (7 only after tests were added), 3 cannot be seen (a fallback for 32-bit machines, a window equal to the read, either choice of the canonical k-mer) and 4 were lines that did nothing and were removed.",
        tests: &[
            (
                "src/seq/filtlong/tests.rs",
                "the_best_reads_are_kept_up_to_the_target_and_written_in_the_order_of_the_input",
            ),
            (
                "src/seq/filtlong/tests.rs",
                "keep_percent_throws_out_the_worst_so_long_as_no_more_than_the_rest_goes",
            ),
            (
                "src/seq/filtlong/tests.rs",
                "how_many_to_keep_agrees_with_plain_loops_on_many_cases",
            ),
            (
                "src/seq/filtlong/tests.rs",
                "the_weights_decide_between_a_long_read_and_a_good_one",
            ),
            (
                "src/seq/filtlong/tests.rs",
                "trim_cuts_the_ends_the_reference_does_not_support_and_names_the_piece_by_its_range",
            ),
            (
                "src/seq/filtlong/tests.rs",
                "the_thresholds_judge_the_pieces_so_a_read_with_a_hole_in_it_is_not_lost_with_the_hole",
            ),
            (
                "src/seq/filtlong/pieces/tests.rs",
                "the_pieces_agree_with_a_plain_reading_on_many_random_reads",
            ),
            (
                "src/seq/filtlong/kmers/tests.rs",
                "the_covered_bases_agree_with_a_plain_search_of_every_window_on_many_reads",
            ),
            (
                "src/seq/filtlong/score/tests.rs",
                "a_read_of_5_kbp_scores_50_and_longer_reads_score_more_but_never_100",
            ),
            (
                "src/seq/filtlong/quality/tests.rs",
                "a_read_all_of_q10_has_the_quality_90_as_the_readme_says",
            ),
            (
                "src/seq/filtlong/records/tests.rs",
                "fastq_records_keep_header_bases_and_qualities_as_written",
            ),
            (
                "src/seq/filtlong/cli/tests.rs",
                "every_option_is_read",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Closing the gaps of scaffolds with long reads (after TGS-GapCloser)",
        standard: Standard::Known,
        against: "Sequences of random bases with runs of N put in them and reads cut from the truth on either strand, with and without errors; the paper's score worked out by hand; the limits on the reads that bridge, the stricter rule for a shorter fill, overlapping scaftigs and runs at the ends of a scaffold, each on its own.",
        result: "With reads without errors the scaffold comes back as the genome it was cut from. In a sweep on 5 December 2026 (not in the suite) all 20 gaps of 500 to 1,500 bases were closed at 5, 10 and 20 times depth; without correction the filled bases were about 97, 92 and 87 % identical to the truth with about 3, 9 and 15 % errors in the reads. With short reads (--ngs, measured on 28 December 2026 by an ignored test in the repository) the filled bases of 97, 94 and 92 % identity came to 99.9, 99.9 and 99.4 to 99.8 % after up to three rounds (error-free pairs at 15 to 60 times depth; the details file stays true when the changes are insertions and deletions).",
        limits: "Never run on real data and never compared with TGS-GapCloser (GPL: only its paper and README were read; which alignments make a candidate, the rule for a fill that shortens a gap, --max_nread and --g_check are this program's own). Random sequences have no repeats, and gaps are mostly repeats: nothing here says what happens at one. Correction is off unless asked. --ngs polishes the filled bases after the fill with this program's polypolish, not the raw reads with Pilon as the README says; the short reads of the measurement had no errors, and it was one genome and one seed for each case.",
        tests: &[
            (
                "src/seq/gapclose/ngs/tests.rs",
                "short_reads_make_the_filled_bases_better_and_leave_everything_else",
            ),
            (
                "src/seq/gapclose/ngs/tests.rs",
                "a_base_of_a_scaftig_is_not_changed_though_the_short_reads_vote_for_it",
            ),
            (
                "src/seq/gapclose/ngs/tests.rs",
                "the_edges_move_by_the_changes_before_them",
            ),
            (
                "src/seq/gapclose/tests.rs",
                "reads_without_errors_give_back_the_genome_whatever_the_n_say",
            ),
            (
                "src/seq/gapclose/tests.rs",
                "reads_with_errors_fill_the_gap_with_something_close_to_the_truth",
            ),
            (
                "src/seq/gapclose/tests.rs",
                "scaftigs_that_overlap_become_one_when_a_read_shows_it",
            ),
            (
                "src/seq/gapclose/candidates/tests.rs",
                "the_score_is_the_papers_formula_with_the_weights_a_and_b",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Verifying a sequence against reads (as a sequencing service's report)",
        standard: Standard::Known,
        against: "Reads cut from made-up sequences: the sequence itself, with a substitution, deletion or insertion put in, rearranged (a tandem copy, an inserted element, a stretch turned round, a copy of a repeat gone), mixed, of low quality, round a circle across its start, and with errors.",
        result: "The expected sample passes and each changed one fails, with the reason in the report. In a throwaway run on 5 December 2026 (not in the suite; 8 random 4 kb sequences a case, reads of 1,200 bases with up to 9 % errors) circles at 20 times depth passed but for one, circles and lines at 50 times or more all passed; below that, lines often failed, mostly for positions without enough reads.",
        limits: "Never run on real reads or traces; the shares that fail a position are this program's own, set on made-up data. A mixture goes with the majority, and reads of something else do not count against the sample (5 good reads among 500 others pass, with a note). A change in the copies of a repeat that no read spans is not seen; long runs of a short repeat, repeats longer than the reads and expected sequences that share long stretches can fail a good sample.",
        tests: &[
            (
                "src/seq/verify/tests.rs",
                "reads_of_the_expected_sequence_pass_with_full_coverage_and_no_difference",
            ),
            (
                "src/seq/verify/tests.rs",
                "a_substitution_in_the_sample_is_a_difference_and_the_sequence_fails",
            ),
            (
                "src/seq/verify/tests.rs",
                "reads_that_break_off_fail_a_rearranged_sample",
            ),
            (
                "src/seq/verify/tests.rs",
                "a_short_repeat_copy_that_is_gone_is_not_taken_for_noise_where_the_mapper_cuts_the_reads",
            ),
            ("src/seq/verify/tests.rs", "good_noisy_reads_pass"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Assembly statistics, coordinates, edits and format conversion (after gfastats)",
        standard: Standard::Known,
        against: "Small assemblies whose counts, N50 and its kin, gaps, graph numbers and AGP and BED coordinates were worked out by hand; FASTA, FASTQ, GFA 1 and GFA 2 read and written back; each editing instruction on a made-up assembly.",
        result: "The numbers are those worked out by hand and the sequences come back through either GFA. On 5 December 2026 (not in the suite) the summary of a made-up FASTA file agreed with counts made by a separate script.",
        limits: "gfastats was not run and its output was never compared with this program's. Not checked on real or large assemblies, which are held in memory whole. Where the output differs from gfastats on purpose is listed in docs/GFASTATS.md; the letters of a gap are written as N.",
        tests: &[
            (
                "src/seq/gfastats/stats/tests.rs",
                "the_summary_of_two_scaffolds_is_what_is_counted_by_hand",
            ),
            ("src/seq/gfastats/stats/tests.rs", "coordinates_in_agp_and_bed"),
            (
                "src/seq/gfastats/write/tests.rs",
                "through_either_gfa_the_sequences_and_numbers_stay",
            ),
            (
                "src/seq/gfastats/edit/tests.rs",
                "join_uses_up_paths_given_whole_and_keeps_those_given_in_part",
            ),
            (
                "src/seq/gfastats/cli/tests.rs",
                "the_input_is_never_written_over",
            ),
        ],
    },
    Check {
        group: SIGNALS,
        analysis: "Read quality report (in the manner of fastp)",
        standard: Standard::Known,
        against: "A few reads written by hand, with the counts, N50, median, histograms, quality and bases by position, adapters and duplicates worked out by hand; reads without qualities; no reads.",
        result: "The numbers and bins are as worked out.",
        limits: "Not compared with fastp or FastQC, and no quality is judged (no pass or fail). Adapters are looked for only as the sequences given, in a long read only at its first and last 150 bases; duplicates are whole reads of exactly the same bases. All reads are held in memory.",
        tests: &[
            (
                "src/seq/qc/tests.rs",
                "the_counts_of_a_few_reads_are_exact",
            ),
            (
                "src/seq/qc/tests.rs",
                "n50_and_the_median_are_what_their_words_say",
            ),
            (
                "src/seq/qc/tests.rs",
                "an_adapter_is_found_in_the_reads_that_have_it_and_counted",
            ),
            (
                "src/seq/qc/tests.rs",
                "reads_with_the_bases_of_one_before_them_are_duplicates",
            ),
        ],
    },
    Check {
        group: PIPELINES,
        analysis: "Pipeline steps for reads, mapping, checking, gap closing and structural variants",
        standard: Standard::Known,
        against: "Small made-up inputs run through the steps of a pipeline file: a verdict on a good and a changed sample, a folder of references named as the inputs, a reference file that changes, settings that cannot work.",
        result: "Each step gives the answer expected of these inputs, a kept answer is not reused once its reference has changed, and a setting that cannot work is refused when the file is read.",
        limits: "Only the wiring is checked here: what the numbers mean is under each analysis. Not run on real data; a workstation refuses a pipeline whose step names a file; the steps are not exported to Snakemake or Nextflow.",
        tests: &[
            (
                "src/pipeline/seqsteps/tests.rs",
                "verify_says_pass_or_fail_and_stops_the_pipeline_only_when_told_to",
            ),
            (
                "src/pipeline/seqsteps/tests.rs",
                "trim_alignment_drops_gappy_columns_and_the_sequences_that_cover_too_little",
            ),
            (
                "src/pipeline/seqsteps/tests.rs",
                "a_folder_gives_each_input_the_file_of_its_own_name",
            ),
            (
                "src/pipeline/seqsteps/tests.rs",
                "an_answer_is_kept_until_the_reference_file_changes",
            ),
            (
                "src/pipeline/seqsteps/tests.rs",
                "severus_calls_the_variants_of_a_sam_and_keeps_those_that_the_control_lacks",
            ),
            (
                "src/pipeline/seqsteps/tests.rs",
                "a_setting_that_does_not_fit_is_refused_by_name",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Counting reads over genes (after featureCounts)",
        standard: Standard::Known,
        against: "Annotations and alignments made by hand, with each overlap at its first and last base and each rule at its exact limit; reads simulated inside three genes of a random sequence and mapped by the program's mapper.",
        result: "An alignment counts for the gene its aligned bases overlap, once however many exons it spans; the filters stop an alignment in the order the users' guide gives; the fractions are one over the places and one over the genes; a run on simulated reads counts exactly the reads simulated in each gene and none from between them.",
        limits: "featureCounts was not run, so no count has been compared with it; written from its users' guide and paper (Subread is under the GPL; none of its source was read). Pairs are not counted as fragments (they are refused unless each read is asked to be counted), BAM is read but was never compared with samtools; no junction counts, no read shifting or extension; never run on real data.",
        tests: &[
            (
                "src/seq/count/assign/tests.rs",
                "only_aligned_bases_overlap",
            ),
            (
                "src/seq/count/assign/tests.rs",
                "the_filters_come_in_the_order_of_the_guide",
            ),
            (
                "src/seq/count/assign/tests.rs",
                "an_overlap_must_be_enough_in_every_way_that_is_asked",
            ),
            (
                "src/seq/count/assign/tests.rs",
                "a_fraction_shares_a_count_between_the_places_and_the_genes",
            ),
            (
                "src/seq/count/cli/tests.rs",
                "reads_simulated_from_genes_and_mapped_are_counted_on_the_genes_they_came_from",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Correction of long reads (after NECAT)",
        standard: Standard::Known,
        against: "Hand-made alignments for each rule of the consensus; reads simulated from random genomes with 6 to 18 % of substitutions, insertions and deletions, measured against the bases each came from.",
        result: "The threshold, the coverage limit and the votes behave as written; on simulated reads the errors fall from over 8 % to under 1 %, and in a throwaway sweep 12 % errors at 30 times depth became 0.11 % after two rounds (1.9 % after one), 8 times depth lost a fifth of the bases, and a repeat whose copies differ at 1 base in 100 was corrected a little less well.",
        limits: "Never run on real reads, whose errors are not at random places, and never compared with NECAT (which states no licence: only its paper was used). The consensus is the program's own; reads of near-identical repeats or mixed samples are blurred; every read is held in memory, so small genomes only.",
        tests: &[
            (
                "src/seq/correct/tests.rs",
                "reads_of_a_genome_with_errors_come_out_with_far_fewer",
            ),
            (
                "src/seq/correct/select/tests.rs",
                "the_threshold_is_the_mean_less_five_deviations_and_never_under_the_floor",
            ),
            (
                "src/seq/correct/select/tests.rs",
                "a_candidate_is_passed_over_only_when_all_of_its_span_is_covered",
            ),
            (
                "src/seq/correct/consensus/tests.rs",
                "a_position_is_left_out_when_more_reads_delete_it_than_have_a_base_there",
            ),
            (
                "src/seq/correct/consensus/tests.rs",
                "pieces_are_the_corrected_stretches_that_are_long_enough",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Assembly of long reads and joining of contigs (after NECAT)",
        standard: Standard::Known,
        against: "Hand-made overlaps, graphs and contigs for each rule; reads simulated from random circles, lines, chimeras and genomes with a long repeat, error-free and with 12 to 18 % errors.",
        result: "Error-free reads of a 30 kb circle give that circle to the base, a chimeric read is cut and joins nothing, and uncorrected reads close a stretch of 1,000 bases that no corrected read covers. In a throwaway sweep, 12 % errors gave one circle at 99.8 to 99.9 % identity, about 0.1 % short, and 18 % errors 96.9 to 98.5 %.",
        limits: "Never run on real reads and never compared with NECAT (which states no licence: only its paper was used, and not its supplementary numbers), Flye or Canu. Contigs are not polished. A repeat longer than the reads breaks the assembly, and a contig that ends at one can carry a few bases of the wrong side; joining by second-best alignments once closed a false circle through such a repeat, and cleaning the graph once dropped the parts between copies of a repeat, both now prevented and kept by tests. A read that goes round a plasmid more than once becomes the contig. Small genomes only.",
        tests: &[
            (
                "src/seq/longasm/tests.rs",
                "error_free_reads_of_a_circle_give_one_circle_that_is_the_genome",
            ),
            (
                "src/seq/longasm/tests.rs",
                "a_repeat_longer_than_the_reads_breaks_the_assembly_and_joins_nothing_wrongly",
            ),
            (
                "src/seq/longasm/bridge/tests.rs",
                "contigs_that_end_deep_inside_a_repeat_are_not_closed_into_a_circle_through_it",
            ),
            (
                "src/seq/longasm/graph/tests.rs",
                "an_edge_that_two_others_say_is_taken_out_with_its_twin",
            ),
            (
                "src/pipeline/asm/long/tests.rs",
                "uncorrected_reads_come_out_as_one_circle_that_says_so",
            ),
            (
                "src/seq/longasm/graph/tests.rs",
                "two_loops_from_a_node_back_to_it_are_no_bubble",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Joining an assembly graph with long reads (after Unicycler)",
        standard: Standard::Known,
        against: "Circles of random bases with a repeat that short reads cannot span, graphs that the HelixLoom assembler makes of error-free short reads of them, and long reads simulated from them with 6 % errors on either strand; segments with a gap that the graph lacks; graphs and bridges made by hand with the sequences known; genes taken from the circle, on both strands and across the join.",
        result: "A circle with a repeat twice in it becomes one circular segment equal to the genome in each of the three modes, a bridge quality that nothing reaches leaves the graph as it was, reads of another genome change nothing, a gap the graph lacks is closed with the reads' own bases and the ends stay the graph's, a segment lacking part of its circle is closed, the better of two bridges takes an end, and a start gene is found on either strand and turns the circle to start at it. In a throwaway run, a chromosome of 50 kb with three copies of a repeat and a plasmid of 9 kb with two came out as two circular replicons equal to their sequences.",
        limits: "Never run on real reads and never compared with Unicycler. Only part of the paper could be read as text, and its README not at all; the bridge quality formula, every tolerance, the use of the mapper for the long-read alignment, the median read for a consensus and the nucleotide search for the start gene are this program's. A plasmid at another copy number than the chromosome is not bridged; a gap of nothing with no link is not bridged; no short-read bridges, no polishing, no TBLASTN.",
        tests: &[
            (
                "src/seq/hybrid/tests.rs",
                "long_reads_that_span_the_repeat_make_the_circle_one_circular_segment_in_every_mode",
            ),
            (
                "src/seq/hybrid/assemble/tests.rs",
                "two_segments_with_a_gap_between_them_that_no_graph_has_are_joined_by_the_reads_bases",
            ),
            (
                "src/seq/hybrid/copies/tests.rs",
                "single_copy_segments_have_one_copy_and_a_repeat_has_the_sum_of_what_leads_into_it",
            ),
            (
                "src/seq/hybrid/route/tests.rs",
                "a_repeat_between_is_passed_and_adds_its_length_less_two_overlaps",
            ),
            (
                "src/seq/hybrid/apply/tests.rs",
                "two_bridges_through_the_repeat_make_the_line_one_segment_and_use_the_repeat_up",
            ),
            (
                "src/seq/hybrid/rotate/tests.rs",
                "a_gene_on_the_other_strand_flips_the_circle_and_starts_there",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Assembling short reads with a de Bruijn graph (after SPAdes)",
        standard: Standard::Known,
        against: "Reads simulated from sequences of random bases, so that the answer is known: a line, a circle, a line with 1 % errors at 60 times, two copies that differ by a base, a chromosome and a plasmid at different depths, a repeat of 28 bases and one of 300 against reads of 100, a stretch at low coverage beside a genome; the k-mers against a plain count and the reverse complement against a plain one for every k; the links of the graph against the k-1 overlap.",
        result: "A line and a circle come back whole at one k and at three, with errors the genome comes back and nothing else, a bulge is one contig with the coverage of both, a chromosome and a plasmid are two circles, a repeat shorter than the larger k is resolved by the iteration and one longer than the reads is not (and the graph shows it), a low-coverage stretch goes with the automatic cutoff and stays without, the strands and the runs give the same contigs, and every link overlaps by k-1 bases. In a throwaway run on random genomes, 100 kb and 1 Mb at 10 to 100 times with 0.1 to 1 % errors came back as one contig (two at 10 times) with no wrong 31-mer.",
        limits: "Never run on real reads and never compared with SPAdes or any assembler. Only part of the two papers could be read in full, so the tip length, the bulge length and the isolated-path length are second-hand; the bulge similarity test and the automatic cutoff are this program's choices. No read correction, no paired reads (a repeat longer than a read stays a repeat), no scaffolds, no paths in the GFA, k to 63; the k-mers are in memory. The simulated genomes have no repeats beyond the ones made, errors are substitutions only, and coverage is even, so real data is harder.",
        tests: &[
            (
                "src/seq/debruijn/tests.rs",
                "perfect_reads_of_a_line_give_the_line_back_at_one_k_and_at_several",
            ),
            (
                "src/seq/debruijn/tests.rs",
                "errors_in_the_reads_are_cleaned_away_and_what_is_left_is_the_genome",
            ),
            (
                "src/seq/debruijn/tests.rs",
                "a_repeat_shorter_than_the_larger_k_is_resolved_by_it_and_not_by_the_smaller",
            ),
            (
                "src/seq/debruijn/tests.rs",
                "a_repeat_longer_than_the_reads_is_not_resolved_without_pairs_and_the_graph_shows_it",
            ),
            (
                "src/seq/debruijn/clean/tests.rs",
                "a_short_dead_end_with_little_coverage_beside_a_way_on_is_a_tip_and_is_removed",
            ),
            (
                "src/seq/debruijn/pack/tests.rs",
                "the_reverse_complement_is_what_revcom_gives_for_every_length",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Assembly graph inspection (GFA)",
        standard: Standard::Known,
        against: "Graphs with counts worked out by hand and a graph written by the HelixLoom assembler, passed to the command as a file.",
        result: "Graph totals and incident link counts match the expected values. The segment table preserves declared order, recorded depths and k-mer counts. A missing segment gives an error before either report is printed.",
        limits: "Covers header, segment and link records in GFA 1. The overlap check uses the lengths consumed at each end. Sequence identity and assembly accuracy are outside its scope.",
        tests: &[
            ("tests/gfa.rs", "inspects_the_graph_and_reports_segment_tags_written_by_dbg"),
            ("tests/gfa.rs", "lists_segments_in_declaration_order_with_incident_records_and_unknown_fields"),
            ("tests/gfa.rs", "resolves_forward_links_and_distinguishes_declared_and_unknown_lengths_on_stdin"),
            ("tests/gfa.rs", "an_unresolved_link_fails_without_a_partial_report"),
            ("tests/gfa.rs", "a_pipeline_folder_writes_the_same_tsv_as_inspect_and_reuses_unchanged_files"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Multi-locus sequence typing (after mlst)",
        standard: Standard::Known,
        against: "Made-up schemes of random alleles of 450 bases that differ from each other by a few bases, with five sequence types, and genomes of three contigs of random bases with alleles put in them on either strand: all the alleles of a type, exact alleles that are in no profile, an allele with three bases changed, an allele cut short by the end of a contig, an allele that is absent, two alleles at one locus, an allele 10 % unlike, one unknown base, an allele split over two contigs; the scores worked out by hand from the README's points (90, 63, 18 over the loci, 10 for a known type); the MD5 against the RFC 1321 test suite.",
        result: "The calls are those of the README's notation (`n`, `~n`, `n?`, `-`, `n,m`) for every case, the closest allele is named for a novel one and its bases written under an MD5 name, the sequence type and the score of 100, 90 and the fractions are as worked out, the best of two schemes is chosen and a tie goes to the first, and the MD5 equals the RFC's.",
        limits: "Not compared with mlst: neither it nor a scheme was run (a scheme is a download, and PubMLST's data may not be bundled). The README does not state the default identity and coverage (95 and 10 percent here), how schemes tie, or what happens at a contig end or a base N: those are this program's choices. BLAST is not used. An end base that does not match may be left out of the stretch, so such an allele can be partial where mlst may call it novel. Only the first 8 candidates at a place are aligned.",
        tests: &[
            (
                "src/seq/mlst/tests.rs",
                "a_genome_with_the_alleles_of_a_sequence_type_is_typed_as_it_with_all_the_points",
            ),
            (
                "src/seq/mlst/tests.rs",
                "an_allele_cut_short_by_the_end_of_a_contig_is_partial_and_one_that_is_not_there_is_missing",
            ),
            (
                "src/seq/mlst/tests.rs",
                "two_different_alleles_at_one_locus_are_both_called_in_order_and_there_is_no_type",
            ),
            (
                "src/seq/mlst/call/tests.rs",
                "the_limits_of_identity_and_coverage_are_themselves_allowed",
            ),
            (
                "src/seq/mlst/call/tests.rs",
                "the_score_is_ninety_sixty_three_and_eighteen_over_the_loci_and_ten_for_a_known_type",
            ),
            (
                "src/seq/mlst/md5/tests.rs",
                "the_digests_of_the_rfc_test_suite",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Mapping reads and finding overlaps (after minimap2)",
        standard: Standard::Known,
        against: "A plain brute-force minimizer sketch written apart from the program (every window of every run, all k-mers of the smallest hash, for k from 1 to 32 and w from 1 to 400, with breaks, lower case and RNA); the paper's chaining formula and gap cost worked out by hand for lines of anchors, an indel, a gap past the bandwidth, two places and a cross-over; the paper's mapping quality formula; reads simulated from a known sequence (3 % each of substitutions, insertions and deletions) on both strands, inside a repeat of two nearly identical copies, across its edge, made of two distant places, from nowhere, and overlapping each other in known places; a CIGAR walked along the two sequences.",
        result: "The sketch equals the plain one and mirrors under reverse complement; chain scores, gap costs and qualities are those worked out; the simulated reads are placed on the right strand within a window of where they were cut, with the repeat read at a low quality and the edge read at a high one, two primaries for the two-place read, one line for each overlapping pair with the overlap to within 250 bases, and the CIGAR consumes exactly the spans and agrees with its counts.",
        limits: "Not compared with minimap2: it was not run (that needs a download), so no claim of the same output. The simulated genome is random, without repeats or low-complexity regions, so accuracy on a real genome is unknown; 1,500 such reads were all placed right (a test left out of the usual run: `cargo test --release minimap_accuracy -- --ignored --nocapture`). The ends of an alignment are not extended, there is no splice mode, no short-read mode, no SAM, and only the map-ont and ava-ont presets.",
        tests: &[
            (
                "src/seq/minimap/sketch/tests.rs",
                "the_sketch_is_the_plain_one_for_every_k_and_w_with_breaks_and_lower_case",
            ),
            (
                "src/seq/minimap/sketch/tests.rs",
                "the_reverse_complement_has_the_same_minimizers_mirrored_with_the_other_strand",
            ),
            (
                "src/seq/minimap/chain/tests.rs",
                "a_difference_between_the_gaps_costs_what_the_paper_says_and_a_great_one_breaks_the_chain",
            ),
            (
                "src/seq/minimap/map/tests.rs",
                "reads_from_a_known_place_are_mapped_there_on_the_strand_they_came_from",
            ),
            (
                "src/seq/minimap/map/tests.rs",
                "a_read_from_a_repeat_has_a_second_place_and_a_low_quality_while_one_across_its_edge_is_certain",
            ),
            (
                "src/seq/minimap/tests.rs",
                "overlaps_are_found_once_for_each_pair_with_the_earlier_read_as_the_query_and_never_with_itself",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Aligning DNA by its translation (codons kept whole)",
        standard: Standard::Known,
        against: "Sequences written by hand from a protein with one codon for each amino acid (a second codon for alanine in two of them), with two residues missing in one, one changed and two extra in another; translations worked out by hand for three reading frames, for the standard and the vertebrate mitochondrial code (TGA is a stop in one and tryptophan in the other), and with an ambiguous base, lower case, U and gaps; 300 random cases of random sequences with random gaps put in their proteins by a stand-in aligner.",
        result: "The proteins are those worked out; the alignment of the DNA has no base lost or moved (without its gaps every row is the sequence given), every gap is three, the two missing residues are six gaps, heads line up and tails are padded; an aligner that changes, shortens or lengthens a sequence is refused with the sequence named; a protein, a sequence with no whole codon and a frame or code that does not exist are refused with the reason.",
        limits: "Not compared with pal2nal, TranslatorX or MACSE: none was run. One reading frame for all the sequences, no frame shifts or introns, the frame is not found, and a stop codon is aligned as X. The progressive method was run on the proteins of one small family; MAFFT and the workstation path were not run on proteins in the tests (the workstation sends the proteins and the program puts the codons back).",
        tests: &[
            (
                "src/seq/codonalign/tests.rs",
                "the_alignment_of_the_proteins_is_carried_back_as_whole_codons",
            ),
            (
                "src/seq/codonalign/tests.rs",
                "for_random_sequences_no_base_is_lost_or_moved_and_every_gap_is_a_whole_codon",
            ),
            (
                "src/seq/codonalign/tests.rs",
                "what_the_aligner_changes_or_leaves_out_is_refused_with_the_sequence_named",
            ),
            (
                "src/seq/codonalign/tests.rs",
                "the_reading_frame_leaves_a_head_and_a_tail_and_the_genetic_code_changes_the_protein",
            ),
            (
                "src/ui/platform/alignment/tests.rs",
                "aligned_by_translation_the_dna_keeps_its_codons_whole_and_the_record_says_how_they_were_read",
            ),
            (
                "src/ui/platform/alignment/tests.rs",
                "the_translation_is_kept_with_the_page_and_run_again_from_the_record",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Primers and probes picked from an alignment",
        standard: Standard::Known,
        against: "Alignments made by hand from a template of 1,000 bases that primer3's own tests use: rows that agree everywhere (the pairs must be the ones primer3's rules give for the sequence, with the same penalties), one row with one changed base (no oligo may lie on that column, and the longest run of usable columns is counted), a lower share of agreeing rows (the oligo that lies on the variable column is counted as fitting 4 of 5 rows exactly and all 5 with a mismatch), a mismatch placed at each of the last five bases of a primer's 3' end, for the left and the right primer, and in a probe (not tolerated in a primer, tolerated in a probe), gaps counted as mismatches, a majority of gaps that leaves a column out of the consensus, a gap inside the amplicon (the product is 3 bases shorter in that row), positions counted in the first row's own bases, RNA and lower case, a region, and rows that share nothing.",
        result: "The pairs, penalties, counts, sizes, positions and messages are those worked out by hand; every oligo is the consensus or its reverse complement as it is ordered; the table has one line to an oligo.",
        limits: "Not compared with another program that designs primers from an alignment: none was run. The melting temperature and the penalties are primer3's for the consensus oligo, not for the oligo with the mismatches of a row; the number of rows that an oligo fits is a count of mismatches, not a prediction of whether it primes. No degenerate (IUPAC) oligos, and nothing is checked against a genome for other binding sites. The windows are looked at as text and shapes by the tests, not by a person.",
        tests: &[
            (
                "src/seq/alnprimers/tests.rs",
                "rows_that_agree_everywhere_give_the_pairs_primer3_gives_for_the_sequence",
            ),
            (
                "src/seq/alnprimers/tests.rs",
                "a_column_where_the_rows_differ_is_in_no_oligo_when_all_must_agree",
            ),
            (
                "src/seq/alnprimers/tests.rs",
                "a_mismatch_in_the_last_five_bases_of_a_primer_is_not_tolerated_but_one_in_a_probe_is",
            ),
            (
                "src/seq/alnprimers/tests.rs",
                "the_product_is_counted_in_the_bases_of_each_row",
            ),
            (
                "src/seq/alnprimers/tests.rs",
                "a_probe_lies_between_the_primers_and_on_columns_all_the_rows_share",
            ),
            (
                "src/ui/windows/aln_primers_tests.rs",
                "the_consensus_opens_with_the_primers_as_features_in_the_right_places",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "A tree from reads or assemblies by MinHash distances (after mashtree)",
        standard: Standard::Known,
        against: "The distance of the Mash tutorial's example; genomes simulated with a known share of changed bases or a known history; simulated reads with errors; the sketch against counting everything and sorting; one assembly written in four formats.",
        result: "The tutorial's 0.0222766 for 456 of 1000 hashes at k = 21; distances within a fifth of the share of bases changed; the split of the history with full support by bootstrap and jackknife; reads of 30 times depth within 0.001 of their assembly once k-mers seen fewer than 5 times are left out.",
        limits: "Neither mashtree nor Mash was run; the hash is not Mash's and the neighbour-joining is not QuickTree's, so the numbers are close to theirs but not the same. Never run on real reads or genomes; speed on large collections not measured.",
        tests: &[
            (
                "src/seq/mashtree/sketch/tests.rs",
                "the_distance_is_the_one_of_the_mash_tutorial",
            ),
            (
                "src/seq/mashtree/sketch/tests.rs",
                "the_distance_is_near_the_share_of_bases_changed",
            ),
            (
                "src/seq/mashtree/sketch/tests.rs",
                "the_bottom_is_the_same_as_counting_everything_in_any_order",
            ),
            (
                "src/seq/mashtree/tests.rs",
                "a_tree_of_genomes_with_a_known_history_has_its_split_and_support",
            ),
            (
                "src/seq/mashtree/tests.rs",
                "reads_are_filtered_by_how_often_a_k_mer_occurs",
            ),
            (
                "src/seq/mashtree/tests.rs",
                "one_assembly_gives_the_same_sketch_however_it_is_written",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Genes that go with a trait (after Scoary)",
        standard: Standard::Known,
        against: "Fisher's and the binomial test on hand-worked tables and the examples of Scoary's paper; the trees of its figures; the count of pairs against every way of taking them on 3,000 random trees; made-up data with a causal and a lineage gene.",
        result: "The paper's p values and pair counts come out, the fast count equals the slow one on every random tree, and a gene that follows one split of the tree passes Fisher's test and fails the pairwise comparisons while a gene that changes many times passes both.",
        limits: "Never run on real data and never compared with Scoary (GPL: written from its README and paper, none of its source read). The first row of the paper's Table 1 cannot come from the paper's own description of the pairwise p values, so Scoary may differ there. The tree made from gene presence is rough: give one made from sequences.",
        tests: &[
            (
                "src/seq/pangwas/stats/tests.rs",
                "the_fisher_test_gives_the_known_two_sided_values",
            ),
            (
                "src/seq/pangwas/stats/tests.rs",
                "the_binomial_test_is_two_sided_and_exact",
            ),
            (
                "src/seq/pangwas/pairs/tests.rs",
                "on_random_trees_the_count_is_that_of_every_way_of_taking_pairs",
            ),
            (
                "src/seq/pangwas/tests.rs",
                "the_lineage_gene_passes_fishers_test_and_fails_the_pairwise_one",
            ),
            (
                "src/seq/pangwas/cli/tests.rs",
                "results_are_written_for_each_trait_and_a_trait_that_cannot_be_tested_is_passed_over",
            ),
            (
                "src/seq/pangwas/tests.rs",
                "the_chance_of_an_unrelated_gene_passing_the_permutations_is_no_more_than_the_cut_off",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Tree files with annotations (NEXUS, BEAST and FigTree notes)",
        standard: Standard::Known,
        against: "Files written by hand in the way BEAST's TreeAnnotator, MrBayes and FigTree write them: a translate table with quoted names, comments before statements, a semicolon inside a quoted name, case-insensitive block names, `[&posterior=0.98,height_95%_HPD={0.5,1.5},note=\"a, b\"]` after a node, after a tip and after the closing bracket, `[&R]` and NHX comments that are no annotation.",
        result: "Every name, branch length, annotation and range is as written; a tree written with its annotations reads back equal; a file with no trees block or no tree statement is refused with a reason.",
        limits: "Not compared with FigTree or TreeAnnotator on real files: neither was run. Annotations of a taxon block (colours of taxa) and FigTree's own `figtree` block are not read; NHX is read as a comment. Annotations are kept for the session, not in the session's saved results.",
        tests: &[
            (
                "src/seq/newick.rs",
                "annotations_in_square_brackets_belong_to_the_node_before_them",
            ),
            (
                "src/seq/newick.rs",
                "a_tree_written_with_its_annotations_reads_back_the_same",
            ),
            (
                "src/seq/nexus/tests.rs",
                "trees_are_read_with_their_names_translated_tip_names_and_annotations",
            ),
            (
                "src/seq/nexus/tests.rs",
                "case_comments_quotes_and_a_semicolon_in_a_name_do_not_confuse_the_reader",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Editing a tree (root here, rotate, order, collapse weak branches) and support from other trees",
        standard: Standard::Known,
        against: "Trees of six tips whose branches carry lengths and a posterior: after rooting on the branch above every kind of node (tip, inner node, child of a root that has two or three children) the set of branches seen from outside, their lengths added up where the old root joined two, and their values must equal the original's; replicates built by hand for which the share of trees with each branch and with its strongest rival is counted on paper; the value on the same branch of a tree that is rooted elsewhere.",
        result: "The branches, their total lengths and values are equal before and after an edit; the shares are 0.75, 0.5 and 0.75 with rivals at 0.25; the root's place does not change what is counted.",
        limits: "Not compared with TreeGraph 2 or FigTree on the same trees: neither was run, and their documentation does not state every rule (how a rooting inside a branch shares its length, how a missing branch is valued), so these are this program's choices, stated in the code. Branches are matched on the tips that every tree has (at least four). A conflict is searched among the 5,000 branches that most of the other trees have. Rooting at the midpoint keeps node labels but not other annotations.",
        tests: &[
            (
                "src/seq/treeedit/tests.rs",
                "rooting_on_a_branch_keeps_every_branch_with_its_length_and_value",
            ),
            (
                "src/seq/treeedit/tests.rs",
                "branches_below_a_value_are_collapsed_into_their_parent",
            ),
            (
                "src/seq/treeedit/tests.rs",
                "how_often_a_branch_is_among_the_replicates_and_how_often_a_rival_is",
            ),
            (
                "src/seq/treeedit/tests.rs",
                "the_value_on_the_same_branch_of_another_tree_is_found_wherever_it_is_rooted",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Drawing trees: radial layout, collapsed clades, annotation colours, axis",
        standard: Standard::Known,
        against: "Layouts worked out by hand on small trees (a branch is as long on the page as its length in the radial layout; four equal tips sit at 45, 135, 225 and 315 degrees; a clade of three tips takes three times the wedge of one), the rows and the numbers of the nodes after a collapsed clade, the gradient at its ends and middle, the tick numbers of an axis from the root, from the tips and in dates, and the page drawn without a window and read as its text.",
        result: "The numbers are those worked out; every layout draws every tip name; a collapsed clade is one triangle that says its tips; a picked clade still lists the names of all its tips; the legend and the dates are on the page.",
        limits: "Looked at by the tests as text and shapes, not by a person, on a screen. The radial layout is the equal-angle method as the literature describes it, not compared with FigTree's drawing. No fish-eye zoom, no polar root angle, no pie charts or text brackets of TreeGraph 2, and the node bars assume the range is a height before the tips.",
        tests: &[
            (
                "src/seq/treelayout/folded_tests.rs",
                "the_radial_layout_puts_the_root_in_the_middle_and_every_branch_its_own_length_long",
            ),
            (
                "src/seq/treelayout/folded_tests.rs",
                "a_collapsed_clade_is_one_tip_that_stands_for_all_of_its_tips",
            ),
            (
                "src/seq/treestyle/tests.rs",
                "a_number_gets_a_colour_from_the_gradient_by_its_place_between_the_least_and_the_greatest",
            ),
            (
                "src/seq/treestyle/tests.rs",
                "ticks_are_at_round_numbers_in_the_range_of_the_axis_and_written_with_the_decimals_they_need",
            ),
            (
                "src/ui/platform/trees/tests.rs",
                "every_layout_draws_every_tip_name",
            ),
            (
                "src/ui/platform/trees/tests.rs",
                "the_names_of_a_collapsed_clade_are_still_those_of_its_tips",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "PCR (primer sites and products)",
        standard: Standard::Reference,
        against: "The original's own PCR code, cut out of its source and run unchanged under Tcl, on 140 random templates and primers, and its copying of the template's features into a product on 240 random features.",
        result: "Every site, every product and every copied feature is the same.",
        limits: "Not ported: the primer database, the filter for primers that are unique in the template, the features of a product that runs through the origin of a circle, and leaving out a primer feature that the template already has under that name.",
        tests: &[
            (
                "src/seq/pcr/tests.rs",
                "every_scan_finds_the_sites_the_originals_own_code_finds",
            ),
            (
                "src/seq/pcr/tests.rs",
                "every_product_is_what_the_originals_own_code_makes",
            ),
            (
                "src/seq/pcr/tests.rs",
                "the_template_features_a_product_copies_are_those_the_originals_own_code_copies",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "Find, with mismatches",
        standard: Standard::Reference,
        against: "The original's own search on 300 random sequences and patterns: mismatches, either strand, wrapping round a circle, each action of the dialog.",
        result: "The same thing is found and selected in every case.",
        limits: "Short random sequences; a kind of pattern that the generator never made is untried.",
        tests: &[(
            "src/seq/findmm/tests.rs",
            "every_search_does_what_the_originals_own_code_does",
        )],
    },
    Check {
        group: CLONING,
        analysis: "Open reading frames (Find Next ORF)",
        standard: Standard::Reference,
        against: "The original's own ORF code on 240 random sequences: either strand, linear and circular, each start rule and minimum length.",
        result: "The same stretch is selected in every case.",
        limits: "Random sequences, not annotated genomes: it finds what the original finds, which is every frame that is open, not which of them are genes.",
        tests: &[(
            "src/seq/nextorf/tests.rs",
            "find_next_selects_what_the_originals_own_code_selects",
        )],
    },
    Check {
        group: CLONING,
        analysis: "Translate",
        standard: Standard::Reference,
        against: "The text the original's Translate window builds, from its own code run under Tcl, for 22 cases of letters, spacing, numbering, strand and width.",
        result: "The same text, character for character.",
        limits: "22 cases, all with the standard genetic code.",
        tests: &[(
            "src/seq/translation/tests.rs",
            "the_text_equals_what_the_originals_own_code_builds",
        )],
    },
    Check {
        group: CLONING,
        analysis: "Copy Special",
        standard: Standard::Reference,
        against: "What the original's own Copy Special code puts on the clipboard, for 46 cases of its six conversions.",
        result: "The same text in every case.",
        limits: "46 cases, all with the standard genetic code.",
        tests: &[(
            "src/seq/copyspecial/tests.rs",
            "every_conversion_equals_what_the_originals_own_code_copies",
        )],
    },
    Check {
        group: CLONING,
        analysis: "Restriction sites and List Enzymes",
        standard: Standard::Reference,
        against: "The original's own site finder and List Enzymes window on 120 random sequences, 48 of them dense with sites that overlap, and the enzyme file it reads.",
        result: "The same sites in the same order, the same text of the window, and the same 116 enzyme names and patterns.",
        limits: "The default set of 116 enzymes; another enzyme file is not compared. A wider comparison, on a larger file that the driver makes with other seeds, is left out of the usual run and is run by hand (HELIXLOOM_ENZLIST_GOLDEN).",
        tests: &[
            (
                "src/seq/enzlist/tests.rs",
                "lists_equal_the_originals_on_every_case",
            ),
            (
                "src/seq/enzlist/tests.rs",
                "the_sites_behind_the_lists_equal_the_originals_in_number_and_order",
            ),
            (
                "src/seq/enzlist/tests.rs",
                "lists_and_sites_equal_the_originals_on_the_dense_cases",
            ),
            (
                "src/seq/enzlist/tests.rs",
                "the_enzyme_names_and_patterns_equal_the_enzyme_file_the_original_reads",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "Silent sites and diagnostic sites",
        standard: Standard::Reference,
        against: "The original's own code for each, on 80 and 30 random sequences: the stretch selected, the enzymes chosen, and the text of its window.",
        result: "The same sites and the same report in every case.",
        limits: "Random sequences; a choice of enzymes that the generator never made is untried.",
        tests: &[
            (
                "src/seq/silent/tests.rs",
                "reports_equal_the_originals_on_every_case",
            ),
            (
                "src/seq/diagnostic/tests.rs",
                "reports_equal_the_originals_on_every_case",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "Text Map",
        standard: Standard::Reference,
        against: "The original's own Text Map code, run against real Tk text widgets, on 70 random sequences with features, enzymes and each setting of the dialog: the text of its window and the place and colour of every mark in it.",
        result: "The same page in every case.",
        limits: "70 cases; a selection through the origin of a circle stops with the original's error, as the original does. A wider comparison, on any file the driver makes, is left out of the usual run and is run by hand (HELIXLOOM_TEXTMAP_GOLDEN).",
        tests: &[
            (
                "src/seq/textmap/tests.rs",
                "the_page_is_the_one_the_originals_code_makes_in_every_case",
            ),
            (
                "src/seq/textmap/tests.rs",
                "a_selection_through_the_origin_is_the_error_the_original_stops_with",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "Molecular reaction calculator and the calculator",
        standard: Standard::Reference,
        against: "The original's own procedures, run under Tcl on about 3,800 lines of random inputs: molar ratios, master mixes, unit conversions, stock dilutions and lines of arithmetic.",
        result: "The same numbers, written as the original writes them.",
        limits: "Where the original is wrong (it divides moles per litre by the volume where it should multiply), HelixLoom gives the right number and so differs from the original on purpose. Some lines are not compared: master mixes whose numbers are all typed as whole microlitres (at most a third of the 150), and a few of the 3,000 lines of arithmetic (fewer than 20) whose numbers are too big or come back as they were typed.",
        tests: &[
            (
                "src/seq/molcalc/tests.rs",
                "molar_ratio_reactions_equal_what_the_original_works_out",
            ),
            (
                "src/seq/molcalc/tests.rs",
                "master_mixes_equal_what_the_original_works_out",
            ),
            (
                "src/seq/molcalc/tests.rs",
                "conversions_equal_what_the_original_works_out_except_where_it_is_wrong",
            ),
            (
                "src/seq/molcalc/tests.rs",
                "stock_dilutions_equal_what_the_original_works_out",
            ),
            (
                "src/seq/molcalc/tests.rs",
                "lines_of_arithmetic_equal_what_the_original_gives",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "Digest (fragment lengths)",
        standard: Standard::Known,
        against: "Small cases whose fragments are plain to count: a circle whose fragments must add up to the whole, a line with its two ends, one cut in a circle.",
        result: "The lengths expected.",
        limits: "Lengths only: where a band runs on the drawn gel is not compared with a real gel or with the original's picture.",
        tests: &[
            (
                "src/seq/enzymes.rs",
                "circular_digest_gives_fragments_that_sum_to_the_whole",
            ),
            ("src/seq/enzymes.rs", "linear_digest_adds_start_and_end"),
            (
                "src/seq/enzymes.rs",
                "a_single_cut_in_a_circle_gives_one_full_length_fragment",
            ),
        ],
    },
    Check {
        group: CLONING,
        analysis: "Contig assembly of Sanger reads",
        standard: Standard::Known,
        against: "Made-up reads cut from a known sequence, on both strands, with sequencing errors put in and with reads that lie inside others.",
        result: "The known sequence comes back, and the errors are voted away.",
        limits: "Never compared with an assembler (phrap, CAP3) on real reads; the original has no assembler to compare with.",
        tests: &[
            (
                "src/seq/assemble.rs",
                "assembles_mixed_strand_reads_into_one_contig",
            ),
            ("src/seq/assemble.rs", "votes_away_sequencing_errors"),
            (
                "src/seq/assemble.rs",
                "closes_overlapping_fragments_into_a_circle",
            ),
        ],
    },
    Check {
        group: SIGNALS,
        analysis: "Sanger traces (.ab1)",
        standard: Standard::Known,
        against: "Files made for the tests and laid out as the sequencers write them: the bases, their qualities, the peaks, the four channels, the dates and the signal strengths.",
        result: "Read back exactly; a damaged file is refused in plain words and never makes the reader fail.",
        limits: "The comparisons with Biopython's reader and with the original's own reader on three real files (from 310, 3100 and 3730 sequencers) exist but are left out of the usual run: the files are not in the repository, so they are run by hand with HELIXLOOM_AB1_DIR set.",
        tests: &[
            (
                "src/seq/abif/tests.rs",
                "a_trace_is_read_with_its_bases_qualities_peaks_and_channels",
            ),
            (
                "src/seq/abif/tests.rs",
                "run_dates_times_and_signal_strengths_are_read_as_the_original_reads_them",
            ),
            (
                "src/seq/abif/tests.rs",
                "damaged_pointers_do_not_make_the_reader_fail",
            ),
        ],
    },
    Check {
        group: SIGNALS,
        analysis: "Sanger traces (.scf), read and written",
        standard: Standard::Reference,
        against: "The original's own writer and reader, run under Tcl on a made-up trace of forty bases, and two files of version 2.",
        result: "The file written is the original's byte for byte, and each file reads as the original reads it.",
        limits: "One made-up trace and two small files, none from a sequencer.",
        tests: &[
            (
                "src/seq/scf/tests.rs",
                "the_export_is_byte_for_byte_what_the_originals_writer_makes",
            ),
            (
                "src/seq/scf/tests.rs",
                "the_originals_own_export_reads_as_its_own_reader_reads_it",
            ),
            (
                "src/seq/scf/tests.rs",
                "version_two_files_with_one_and_two_byte_samples_read_as_the_original_reads_them",
            ),
        ],
    },
    Check {
        group: SIGNALS,
        analysis: "Trimming a trace by quality",
        standard: Standard::Known,
        against: "Made-up qualities whose best stretch is plain to see.",
        result: "The stretch expected, and the share of good bases counted in percent.",
        limits: "Not compared with another program's trimming of the same trace.",
        tests: &[
            (
                "src/seq/abif/tests.rs",
                "the_good_stretch_is_the_run_of_bases_most_likely_right",
            ),
            (
                "src/seq/abif/tests.rs",
                "the_share_of_good_bases_is_counted_in_percent",
            ),
        ],
    },
    Check {
        group: SIGNALS,
        analysis: "Sequencing reads (FASTQ): statistics and cleaning",
        standard: Standard::Known,
        against: "Small reads made for the tests, cut and filtered by the rules read from fastp's source: its defaults, its adapter match and its sliding window.",
        result: "As the rules say.",
        limits: "Never run side by side with fastp or FastQC on the same file. Not ported: paired reads, finding the adapter (one is given), fastp's fallback for an adapter with one gap, poly-G and poly-X trimming, the low-complexity filter, removing duplicates.",
        tests: &[
            ("src/seq/fastq.rs", "the_default_filters_are_fastps"),
            ("src/seq/fastq.rs", "the_sliding_window_cuts_follow_fastp"),
            ("src/seq/fastq.rs", "statistics_count_bases_quality_and_gc"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Alignment (built in)",
        standard: Standard::Independent,
        against: "The plain aligner that the fast one replaced, kept as its oracle, on hundreds of pairs (DNA and protein letters, changes and gaps, repeats, free ends or not), and a whole alignment of many sequences made both ways.",
        result: "The same alignment and the same score to the last bit.",
        limits: "This shows that the fast code is the plain method, not how good the method is: a centre-star alignment was never scored on a benchmark set (BAliBASE) nor against MAFFT on distant sequences. One test compares with MAFFT where it is installed, on sequences with no gaps to place.",
        tests: &[
            (
                "src/seq/align.rs",
                "the_aligner_equals_the_reference_on_every_pair_whole",
            ),
            (
                "src/seq/align.rs",
                "eight_at_a_time_equals_the_reference_on_every_pair_whole",
            ),
            (
                "src/seq/msa.rs",
                "the_alignments_eight_at_a_time_give_the_same_msa_as_one_pair_at_a_time",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Alignment (progressive, after ClustalW)",
        standard: Standard::Known,
        against: "Sequences evolved on a computer along a balanced tree of 8 leaves from one ancestor of 110 residues, with substitutions and insertions and deletions, so that the true alignment is known (proteins change in the way BLOSUM62 favours). Per branch 2 % (nucleotides) or 4 % (proteins) of the residues change, so two leaves are 2, 4 or 6 branches apart, about 5 on average. The share of the truly homologous pairs of residues that the alignment finds, and the share of the pairs it finds that are true, on four seeds. Also: every alignment, made with either guide tree, with end gaps free or costly, from lower case, RNA, ambiguity codes, stops and one-letter sequences, is its sequences with gaps in rows of one length and no empty column; refining never lowers the score and does raise it for some of 24 simulated sets; the score of an alignment worked out by hand; the distance of two proteins and of RNA, and that two sequences with one letter in common at their ends are far apart; BLOSUM62 against its published entries.",
        result: "The tests demand that the plain method finds 0.88 (nucleotides, 0.02 per branch) and 0.82 (proteins, 0.04) of the true pairs, and that refining loses no more than 0.02. A printout of the ignored comparison test, on 8 other seeds (the ones the gap costs were chosen on, so it is not a fresh test), gives for nucleotides at 0.02 per branch 0.93 plain, 0.95 refined (3 passes) and 0.95 for the centre-star method; at 0.04: 0.82, 0.84 and 0.81; at 0.07: 0.51, 0.49 and 0.53. For proteins at 0.04: 0.88, 0.91 and 0.92; at 0.06: 0.77, 0.81 and 0.82; at 0.1: 0.62, 0.64 and 0.61. So the method is about as accurate as the centre-star method on these: a little behind at low divergence, a little ahead at some higher ones, and refining raises the score and mostly the accuracy but at 0.07 it lowered it.",
        limits: "Not compared with ClustalW, ClustalX, MAFFT or MUSCLE themselves (none is run here for this), and not on a benchmark of real alignments (BAliBASE): the method follows ClustalW's published description and is not a port of its code, so its alignments are not ClustalW's. The gap costs were chosen on simulated sequences (the same 8 seeds as the printout), which have more insertions and deletions than most real data. Not done from ClustalW: several matrices by divergence (BLOSUM62 only), residue-specific gap penalties, the hydrophobic-stretch rule and delaying the divergent sequences. Not tested: groups of more than 60 sequences (they are not refined), 2,000 sequences, and the automatic change to word distances beyond its rule. Ambiguity codes score -1 against themselves. Two ignored tests print the numbers.",
        tests: &[
            (
                "src/seq/clustal/tests.rs",
                "the_alignment_is_close_to_the_true_one_for_sequences_that_evolved_with_substitutions_and_indels",
            ),
            (
                "src/seq/clustal/tests.rs",
                "every_alignment_is_its_sequences_with_gaps_in_rows_of_one_length_with_no_empty_column",
            ),
            (
                "src/seq/clustal/tests.rs",
                "lower_case_rna_ambiguity_codes_stops_and_one_letter_sequences_are_aligned_without_harm",
            ),
            (
                "src/seq/clustal/tests.rs",
                "refinement_never_lowers_the_score_and_never_changes_what_a_row_is",
            ),
            (
                "src/seq/clustal/tests.rs",
                "refinement_improves_the_score_of_some_alignments_and_not_only_leaves_it_alone",
            ),
            (
                "src/seq/clustal/tests.rs",
                "the_score_of_an_alignment_is_what_the_costs_say_worked_out_by_hand",
            ),
            (
                "src/seq/clustal/tests.rs",
                "unrelated_sequences_that_share_a_letter_at_their_ends_are_far_apart_not_identical",
            ),
            (
                "src/seq/clustal/tests.rs",
                "the_distance_of_proteins_is_kimuras_correction_of_the_share_that_differs",
            ),
            ("src/seq/clustal/tests.rs", "blosum62_is_the_published_matrix"),
            (
                "src/seq/clustal/tests.rs",
                "the_fast_distances_come_from_shared_words_and_still_give_an_alignment",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Clustal format (.aln) and its conservation marks",
        standard: Standard::Known,
        against: "The groups of residues that ClustalW documents for its marks (nine strong and eleven weak, as the UCSF Chimera pages give them), written again in a test apart from the program's own lists, and columns made by hand; a write then a read of an alignment of three blocks (nucleotides, with gaps) and of one block (a protein); text laid out as ClustalW writes it (with its version, counts and marks), and the headers of MAFFT, Clustal Omega, MUSCLE, Kalign and ProbCons over a plain body; and refusals: text that is not a Clustal alignment, rows of different lengths, blocks out of order, and a count that shows that a block is missing.",
        result: "Every group gives its mark, every count at the end of a line is the residues so far, and every refusal names its line, as each test says by hand.",
        limits: "Not compared with a file that ClustalW or any of the other programs wrote, nor read by them: the layouts are written from their documentation and from memory, so a program that lays the format out in another way may be refused or misread. A name that holds a space gets an underscore on writing. Nucleotides get the star only. The count at the end of a line is checked against the residues or the columns so far, so a program that counts in another way would be refused.",
        tests: &[
            (
                "src/seq/clustal/aln/tests.rs",
                "proteins_get_clustalws_strong_and_weak_groups_and_a_gap_blanks_the_column",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "every_group_that_clustalw_documents_gives_its_mark_and_a_letter_outside_it_takes_it_away",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "nucleotides_get_stars_where_every_row_agrees_and_blanks_otherwise",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "a_text_is_written_in_blocks_of_sixty_with_counts_and_marks_under_each",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "what_is_written_is_read_back_whole",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "a_file_of_clustalw_with_its_version_marks_counts_and_blank_lines_is_read",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "files_of_other_programs_are_read_with_no_counts_with_no_marks_and_with_their_own_headers",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "a_text_that_is_not_a_clustal_alignment_is_refused_in_words",
            ),
            (
                "src/seq/clustal/aln/tests.rs",
                "the_counts_at_the_ends_of_lines_catch_a_block_that_is_missing_and_a_count_of_columns_is_taken_too",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Conservation scores",
        standard: Standard::Independent,
        against: "A separate, plain implementation of the same published formulas (Capra and Singh 2007, with the sequence weights of Henikoff and Henikoff 1994), written for the purpose, on eight proteins of 22 columns; and cases worked by hand.",
        result: "Every column within 0.0001.",
        limits: "The accuracy that the paper reports for finding functional residues was not reproduced: no benchmark data, and the authors' program was not run. Treat a score as a guide to where to look. A second implementation checks the arithmetic, not the data: it once passed a table with three background frequencies swapped, which a test of its own now catches.",
        tests: &[
            (
                "src/seq/conservation/tests.rs",
                "the_jensen_shannon_divergence_of_the_protein_example_matches_the_reference",
            ),
            (
                "src/seq/conservation/tests.rs",
                "the_entropy_of_the_protein_example_matches_the_reference",
            ),
            (
                "src/seq/conservation/tests.rs",
                "sequence_weights_follow_henikoff_and_henikoff_by_hand",
            ),
            (
                "src/seq/conservation/tests.rs",
                "a_column_of_one_residue_scores_what_its_background_frequency_says_whatever_order_the_table_is_kept_in",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Distance trees (neighbour-joining, UPGMA)",
        standard: Standard::Known,
        against: "The distance formulas worked by hand, a matrix that fits one tree exactly (neighbour-joining must give that tree back), and the plain neighbour-joining that the fast one replaced.",
        result: "The formulas and the tree come out as expected; the fast joins equal the plain ones to the last bit.",
        limits: "Not compared with MEGA, PHYLIP or another tree program on a real alignment.",
        tests: &[
            ("src/seq/tree.rs", "distance_models_follow_their_formulas"),
            (
                "src/seq/tree.rs",
                "neighbour_joining_reproduces_an_additive_matrix",
            ),
            (
                "src/seq/tree.rs",
                "upgma_joins_the_closest_pairs_and_ends_every_leaf_at_the_same_height",
            ),
            (
                "src/seq/tree/joins.rs",
                "the_joins_equal_the_plain_way_to_the_last_bit_on_every_kind_of_matrix",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Maximum-likelihood trees",
        standard: Standard::Independent,
        against: "The likelihood of a small tree worked out separately, in Python, by a sum over every state of its inner nodes (the number is kept in the test); trees whose answer is known (the search must find the true split, and put right a tree that is one swap off); and, for the search, every tree there is: the 15 trees of five tips and the 105 of six, each set to its best branch lengths, against where the search ends from a chain of tips and two other starts, with three seeds each. The score of an interchange from the four subtrees around it was set against the whole tree's likelihood with the same five branches set, on random trees with gaps and ambiguity codes.",
        result: "The likelihood agrees with the separate sum to 1e-8. The local score of every interchange (70, in random trees of 5, 8, 13 and 21 tips, with gaps and ambiguity codes) agrees with the whole tree's likelihood with the same five branches set, to 1e-8. In six alignments of 5 and 6 tips the search ended on the best of all the trees, to 1e-6 in log-likelihood, from a chain of tips and two other starts and three seeds each, where the older climb of one swap at a time, from the chain, ended on a worse tree in four of the six. On 20 random cases of 8 to 16 tips, started from a chain, it was never worse than the older search (better on 19; the older climb is stopped by its limit of 20 interchanges in 17 of them, and let to finish it is beaten on 6 and equalled on 14). For 7 tips (945 trees, 44 alignments) it was within 0.001 of the best of all trees every time, where the older search missed in 4; for 8 tips (10,395 trees, 3 alignments) it found the best. The same seed gives the same tree and likelihood. On 20 simulated alignments of 20 to 58 tips its log-likelihood was higher than the older search's on 6, the same on 14 and lower on none, in 8.0 times the time (measured by an `#[ignore]` test, not run with the others); the largest gain, 39.0, is 12.5 when the older climb is allowed past its limit of 20 interchanges, and none of the gain comes from branch lengths.",
        limits: "Neither the likelihoods nor the trees were compared with IQ-TREE, RAxML or PhyML on the same alignment, or run on a real alignment; the search is written from IQ-TREE's paper (its source was not read) and differs from it in places (docs/TREES.md). Four DNA models (JC69, K80, F81, HKY85) with no rate variation between sites, fitted on the neighbour-joining tree and not again after the search. It is a hill climb over nearest-neighbour interchanges, restarted from perturbed trees: for nine tips or more nothing shows that it finds the best tree. The number of climbs is capped by the size of the tree and the alignment (200 tips with 5,000 patterns: 40); 40 climbs cost 0 to 0.2 in log-likelihood on three alignments of 48 to 58 tips, and at 200 tips the cap was not compared with a longer search. Where the likelihood is on GPUs, or the search would not fit in 1.5 GB (counted as 2.5 times the partial likelihoods, measured on one size), the older search is used (the GPU path was not run, nor a search that reaches the limit). The analysis takes 8 to 40 times as long as the older search for tens of tips, runs on a worker thread in Tools ▸ Phylogenetic Tree and the Phylogeny page (the window was drawn in tests without a screen, with a held build and with the work seen on another thread; it was not looked at in a real window), has no cancel, and on the browser build, which has one thread, is meant to take the page about its processor time (read from the code, not run). The timings were taken on a Mac that other programs were also using. The three checks that keep a node of one child or many out of an interchange cover one another, so no single one can be shown by a test.",
        tests: &[
            (
                "src/seq/likelihood.rs",
                "the_likelihood_matches_a_brute_force_sum",
            ),
            (
                "src/seq/likelihood.rs",
                "the_full_search_returns_the_right_tree_and_a_model_by_bic",
            ),
            (
                "src/seq/likelihood.rs",
                "a_swap_across_an_inner_edge_changes_the_topology_and_the_search_undoes_a_wrong_one",
            ),
            (
                "src/seq/likelihood.rs",
                "from_a_tree_one_swap_off_the_search_with_the_scan_puts_it_right_as_the_search_without_it_does",
            ),
            (
                "src/seq/likelihood.rs",
                "the_scan_of_one_branch_gives_the_likelihood_of_the_whole_tree_for_every_length",
            ),
            (
                "src/seq/likelihood/search/tests.rs",
                "the_local_score_of_every_interchange_is_the_likelihood_of_the_whole_tree_with_those_five_branches_set",
            ),
            (
                "src/seq/likelihood/search/tests.rs",
                "from_a_chain_of_tips_and_from_several_seeds_the_search_ends_on_the_best_of_all_trees_where_the_older_climb_can_stop_short",
            ),
            (
                "src/seq/likelihood/search/tests.rs",
                "the_same_seed_gives_the_same_tree_and_the_same_likelihood_twice",
            ),
            (
                "src/seq/likelihood/search/tests.rs",
                "the_search_is_never_worse_than_the_older_one_on_twenty_random_cases",
            ),
            (
                "src/seq/likelihood/search/tests.rs",
                "two_interchanges_that_touch_are_not_both_made_from_the_same_scores",
            ),
            (
                "src/seq/likelihood/search/tests.rs",
                "a_branch_of_no_length_a_saturated_one_and_columns_that_repeat_are_no_trouble",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Ancestral sequences by maximum likelihood",
        standard: Standard::Independent,
        against: "The probability of each base at each inner node of a four-tip tree worked out separately as a sum over every state of both inner nodes (JC69, F81 and HKY85, with gaps and a column of gaps); the same tree drawn from another inner node; the columns worked one, seven and a thousand at a time.",
        result: "The probabilities agree with the separate sum to 1e-5 and add to 1; the other root gives the same probabilities at the same nodes; the chunk size changes nothing.",
        limits: "The transition probabilities in the separate sum are the program's own (checked on their own under the likelihood). Not compared with PAML, IQ-TREE or RAxML on the same alignment, and never run on real data. Only each node's most probable base is given, not the most probable set of states (joint reconstruction); no insertions or deletions, no rate variation between sites, DNA only.",
        tests: &[
            (
                "src/seq/likelihood/ancestral/tests.rs",
                "the_probabilities_are_those_of_a_sum_over_every_state_of_the_other_inner_node",
            ),
            (
                "src/seq/likelihood/ancestral/tests.rs",
                "a_tree_drawn_from_another_inner_node_gives_the_same_probabilities_at_the_same_places",
            ),
            (
                "src/seq/likelihood/ancestral/tests.rs",
                "the_columns_may_be_worked_a_few_at_a_time_and_give_the_same_answer",
            ),
            (
                "src/seq/likelihood/ancestral/tests.rs",
                "the_state_of_each_node_is_the_one_its_tips_agree_on_and_a_column_without_a_base_is_a_gap",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Alignment trimming by gaps, conservation and coverage",
        standard: Standard::Known,
        against: "Small alignments whose columns and sequences to keep were worked out by hand: gap shares at and either side of the threshold, DNA and protein columns of one residue against an even mix, the best dropped columns coming back, a sequence that covers too little of the columns kept, and the columns only that sequence had.",
        result: "Every kept column and removed sequence is the one worked out by hand; rules that ask for nothing change nothing.",
        limits: "Not compared with trimAl or any other program, and never run on a real alignment. The rules are this program's own (trimAl is GPL and was not read) and none of trimAl's automated thresholds is reproduced; whether trimmed alignments give better trees is not measured.",
        tests: &[
            (
                "src/seq/trim/tests.rs",
                "a_column_with_more_gaps_than_the_share_is_dropped_and_the_share_itself_stays",
            ),
            (
                "src/seq/trim/tests.rs",
                "a_column_less_conserved_than_asked_is_dropped_by_residues_not_by_gaps",
            ),
            (
                "src/seq/trim/tests.rs",
                "at_least_a_share_of_the_columns_is_kept_the_best_dropped_ones_coming_back",
            ),
            (
                "src/seq/trim/tests.rs",
                "a_sequence_that_covers_too_little_goes_and_then_the_columns_only_it_had",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Genome completeness by a BUSCO lineage (compleasm)",
        standard: Standard::Known,
        against: "Hand-worked cases for each rule of the calls (the length a hit needs for each release of the lineage, single, duplicated, fragmented, interspaced, retrocopy, missing); the table of hmmsearch read against the HMMER 3.4 User's Guide; the spliced aligner on genes made up for the test, with introns of three phases on both strands, a frameshift and a second copy; and a whole run on a made-up genome with a gene of each kind, also with HMMER 3.4's own hmmbuild and hmmsearch.",
        result: "Every rule gives the answer worked out by hand. The aligner found every intron of 42 of 42 made-up genes with an identical reference, and when last measured 41 of 42 at 20 % of residues changed and 34 of 42 at 35 % (the test guards at least 38 and 28), with 95 % or more of the boundaries to the base at 20 %; the whole run called the six genes S, S, F, D, M and R as they were made, with the real HMMER as with a stand-in.",
        limits: "Never run on a real genome or a real BUSCO lineage (the columns of its cutoff files are from compleasm's source), and never compared with compleasm, miniprot or BUSCO, so its percentages may differ from theirs. The aligner is the program's own (miniprot was not read): it misses exons of under about twelve residues and proteins that share no word of five residues with their gene. The two-protein rules of compleasm are left out. Speed and memory were measured once, on a 30 Mb random genome with one protein (289 MB, about 2 seconds), and not on a real genome or a whole lineage.",
        tests: &[
            (
                "src/seq/compleasm/classify/tests.rs",
                "a_hit_is_complete_by_the_rule_of_its_release",
            ),
            (
                "src/seq/compleasm/classify/tests.rs",
                "several_complete_hits_are_single_on_one_run_and_duplicated_apart",
            ),
            (
                "src/seq/compleasm/hmm/tests.rs",
                "only_the_alignments_of_the_best_protein_that_reach_the_cutoff_stay_with_the_profiles_numbers",
            ),
            (
                "src/seq/spliced/tests.rs",
                "a_gene_with_three_introns_in_three_phases_is_found_with_every_boundary_to_the_base",
            ),
            (
                "src/seq/spliced/tests.rs",
                "made_up_genes_are_found_with_every_intron_as_far_as_their_references_allow",
            ),
            (
                "src/seq/compleasm/run/tests.rs",
                "every_kind_of_gene_in_a_made_up_genome_is_called_as_it_was_made",
            ),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Forward pass: log-likelihood of short window series under a hand-chosen model, and the Gaussian density of a window under each state with the ties.",
        standard: Standard::Known,
        against: "Values computed outside the program by a short Python script written for this check from the same model definition: -13.154979855404068, -20.105905908343342, -28.55665122415953; densities worked out per state.",
        result: "The program's forward pass and densities agree with these values to the tests' tolerance. Mutation: dropping the End factor from the final log-likelihood fails the forward-pass test.",
        limits: "The script is the program author's own and uses the same model definition, so this checks the arithmetic and the log-space implementation, not that the model is HMM-Flagger's.",
        tests: &[
            ("src/seq/flagger/tests/model.rs", "the_forward_pass_gives_the_log_likelihood_worked_out_by_hand"),
            ("src/seq/flagger/tests/model.rs", "the_density_of_a_window_under_each_state_is_the_gaussian_of_the_ties"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Update step (ECM): from the exact moments of tied components the update must return the parameters that made them; a wrong variance is put right by repeating the update; Err cannot take Dup's place (mean capped at a quarter of the Hap mean, 7.5 in the test); empty states keep their parameters; transitions are normalised to 1 minus End.",
        standard: Standard::Known,
        against: "Moments and parameters constructed by hand; the fixed point of the update; the cap worked out as 0.25 x 30.",
        result: "All pass. Mutations: changing the quadratic's discriminant (4ab to 2ab) fails 10 tests; doubling the Err cap fails the Err-cap test; Dup's multiple 0.5 to 0.6 fails 7 tests.",
        limits: "That the log-likelihood never falls is checked only on the 27,500-base recovery run (to 1e-7 relative); it is not proven under the floors and the cap.",
        tests: &[
            ("src/seq/flagger/tests/model.rs", "the_update_recovers_the_parameters_from_the_exact_moments_of_the_tied_components"),
            ("src/seq/flagger/tests/model.rs", "a_wrong_dispersion_is_put_right_by_repeating_the_update_on_the_same_moments"),
            ("src/seq/flagger/tests/model.rs", "a_state_with_no_windows_keeps_its_parameters_and_err_cannot_take_the_place_of_dup"),
            ("src/seq/flagger/tests/model.rs", "the_transitions_are_the_expected_counts_made_to_sum_to_one_less_end_and_a_row_never_seen_stays"),
            ("src/seq/flagger/tests/model.rs", "the_largest_change_of_a_parameter_is_the_measure_of_convergence"),
            ("src/seq/flagger/tests/model.rs", "the_expected_coverage_is_the_mode_of_the_window_means_and_not_the_mean"),
            ("src/seq/flagger/tests/model.rs", "the_first_parameters_come_from_the_expected_coverage_and_the_spread_of_the_windows_near_it"),
            ("src/seq/flagger/tests/recovery.rs", "the_log_likelihood_never_falls_and_the_fit_stops_when_the_parameters_stand_still"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Calls: Viterbi path, minimum block length rule (shorter than the limit becomes Hap, a block as long as the limit stays), blocks, and the exact text of the BED, summary, emission, transition and log-likelihood files; the presets.",
        standard: Standard::Known,
        against: "A path and blocks worked out by hand; expected file text written out letter by letter (colours 0,170,0 / 255,165,0 / 128,0,128; the documents' column heads; numbers like 2.0000e+00); preset window lengths 16000/16000/8000 from the documents' table.",
        result: "All pass. Mutation: '<' to '<=' in the minimum-block test fails the minimum-block test. A tie between two equal paths goes to the lower state (a test).",
        limits: "The BED RGB numbers, the number format and the log-likelihood file's two columns are this program's choice; the documents give only colour names and the table shapes.",
        tests: &[
            ("src/seq/flagger/tests/calls.rs", "the_most_probable_path_is_the_one_worked_out_by_hand"),
            ("src/seq/flagger/tests/calls.rs", "a_short_block_becomes_hap_and_a_block_as_long_as_the_minimum_stays"),
            ("src/seq/flagger/tests/calls.rs", "one_odd_window_in_a_long_stretch_does_not_make_a_block"),
            ("src/seq/flagger/tests/calls.rs", "blocks_join_windows_of_one_label_and_end_at_the_end_of_the_contig"),
            ("src/seq/flagger/tests/calls.rs", "the_calls_of_a_series_use_the_model_and_the_minimum_block_lengths"),
            ("src/seq/flagger/tests/calls.rs", "the_bed_has_a_track_line_a_row_for_each_block_and_the_label_names_that_were_asked_for"),
            ("src/seq/flagger/tests/calls.rs", "the_summary_counts_bases_and_windows_with_their_percentages"),
            ("src/seq/flagger/tests/calls.rs", "the_parameter_files_have_the_shape_of_the_documents"),
            ("src/seq/flagger/tests/calls.rs", "the_presets_have_the_window_lengths_of_the_documents"),
            ("src/seq/flagger/tests/calls.rs", "of_two_equal_paths_the_one_of_the_lower_states_is_taken"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Recovery on simulated coverage from a known path (Gaussian, then more spread than the model has, then short low-coverage blocks, then the same with a contig no read touches). One window per base; 27,500 bases for the first two (21,000 + 6,000 + a 500-base empty contig); 11,765 bases for the short-block runs.",
        standard: Standard::Known,
        against: "The planted state of each base. Measured: Gaussian noise 99.99 % called as made (Err 100, Dup 100, Hap 99.99, Col 100 %), fitted Hap mean 30.048 (30), v 1.202 (1.2), estimated start 30.32. Variance m + m^2/12: 99.97 % (Dup 99.94, Hap 99.98, Col 99.89), Hap mean 29.902, v 3.467. Starts 24 and 36: 99.99 %, Hap mean 30.048 and 30.049. Short blocks (6 to 40 windows) at Hap mean 10: 97.32 % (Err 98.72, Dup 94.33, Hap 98.11, Col 95.00), Hap mean 10.018, v 1.161. The same plus an empty contig: 94.14 % and Err recall 32.31 %.",
        result: "All pass at the asserted bounds (0.995 share and 0.98 recall; 0.99 for the spread case; fitted Hap mean within 3 % or 5 %; v within 0.15; short blocks 0.95 / 0.9; empty-contig case: Err mean under 0.01 and Err recall under 0.5, which asserts the limit). Mutations on the quadratic and the Err cap fail several of these tests. Found in review and fixed: a collapse far above the highest part of Col (more than N + 1 times the haploid coverage) pulled the shared Hap mean to 65.4 and called 99.0 % of the bases Dup; window means are now limited to (N + 2) times the haploid coverage for the fit and the calls, and the Hap mean is 30.28 (v 1.23); a start estimate fooled by 1 to 14 % of windows far above the mode (18.1 and 100,000 for 30) is now narrowed step by step (29.06 and 30.7).",
        limits: "The tracks are made by the model's own Gaussian with long, well-separated blocks, an easy case; real coverage is not Gaussian. Windows were 1 base, not 8,000 or 16,000. The empty-contig result shows a real limit: one Gaussian for Err collapses to a spike at 0 (mean 0.0000, variance at the floor 0.0099) and short Err blocks of mean 1 are then not called Err; the documents' default model uses a truncated exponential for the low states, which is not built.",
        tests: &[
            ("src/seq/flagger/tests/recovery.rs", "coverage_made_by_the_model_is_called_as_it_was_made"),
            ("src/seq/flagger/tests/recovery.rs", "coverage_with_more_spread_than_the_model_has_is_still_called_mostly_as_it_was_made"),
            ("src/seq/flagger/tests/recovery.rs", "the_fit_finds_its_way_from_a_start_that_is_not_exact"),
            ("src/seq/flagger/tests/recovery.rs", "blocks_of_a_few_windows_at_a_low_coverage_are_called_less_well_and_the_shares_are_the_measured_ones"),
            ("src/seq/flagger/tests/recovery.rs", "a_contig_that_no_read_touches_makes_err_a_spike_at_zero_and_short_low_blocks_of_err_are_then_called_haploid_or_dup"),
            ("src/seq/flagger/tests/recovery.rs", "the_ties_hold_in_the_file_of_parameters_dup_is_half_of_hap_and_col_is_whole_multiples"),
            ("src/seq/flagger/tests/recovery.rs", "a_collapse_far_above_the_highest_part_of_col_does_not_make_the_haploid_windows_dup"),
            ("src/seq/flagger/tests/model.rs", "a_few_windows_far_above_the_mode_do_not_make_the_bins_too_wide_to_find_it"),
            ("src/seq/flagger/tests/model.rs", "windows_millions_of_times_the_mode_are_narrowed_away_step_by_step"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: ".cov parser and writer: the documents' example (6 bases, runs 1-1:0, 2-4:1, 5-6:2) gives window means worked out by hand for W=1,2,3,4; remainder window; bases in no run are taken as coverage 0 and said on stderr; tabs, blanks, CRLF, byte order mark, comments, decimals; 14 kinds of malformed line each refused with its line number; huge header; no contig; non-UTF-8; gzip and a cut gzip; writer shape and round trip.",
        standard: Standard::Known,
        against: "Window means computed by hand; the file shape from the documents.",
        result: "All pass.",
        limits: "Only the shape in the documents' example and its own malformed cases; no `.cov` file made by HMM-Flagger's own tools was available. The documents' recipe for leaving regions out gives `.cov` files whose runs omit those bases; here they count as 0 and are likely called Err (a notice says so).",
        tests: &[
            ("src/seq/flagger/tests/cov.rs", "the_example_of_the_documents_gives_the_means_worked_out_by_hand"),
            ("src/seq/flagger/tests/cov.rs", "a_contig_shorter_than_the_window_is_one_window_and_the_last_window_takes_the_rest"),
            ("src/seq/flagger/tests/cov.rs", "a_run_of_many_windows_is_cut_at_each_window"),
            ("src/seq/flagger/tests/cov.rs", "bases_that_no_run_covers_have_no_coverage_and_a_contig_without_runs_is_all_zero"),
            ("src/seq/flagger/tests/cov.rs", "tabs_blanks_comments_carriage_returns_and_decimals_are_taken"),
            ("src/seq/flagger/tests/cov.rs", "every_mistake_in_the_file_is_refused_with_its_line"),
            ("src/seq/flagger/tests/cov.rs", "a_file_with_no_contig_a_blank_file_and_bytes_that_are_not_text_are_refused"),
            ("src/seq/flagger/tests/cov.rs", "a_header_that_claims_a_huge_contig_is_refused_before_a_table_is_made_for_it"),
            ("src/seq/flagger/tests/cov.rs", "gzip_files_are_read_by_their_first_bytes_and_a_cut_one_is_refused"),
            ("src/seq/flagger/tests/cov.rs", "the_writer_gives_the_shape_of_the_documents_and_the_reader_gets_back_what_was_written"),
            ("src/seq/flagger/tests/cov.rs", "series_keep_the_names_in_file_order"),
            ("src/seq/flagger/tests/cov.rs", "bases_that_no_run_covers_are_counted_and_taken_as_zero"),
            ("src/seq/flagger/tests/cli.rs", "bases_in_no_run_of_a_cov_file_are_said_to_be_taken_as_zero"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Coverage from SAM/BAM against a hand-computed example (contigs of 20, 10 and 8 bases): only M, = and X bases count; deletions, insertions, clips do not; unmapped and secondary skipped by default (counted 5, secondary 1, unmapped 1, bases 31); secondary counted on request; BAM equals SAM; header-only file is all zero; unsorted input refused; alignment past the end, missing @SQ, unknown target, cut BAM refused; a header that claims more than 2^31 - 1 bases refused before any table is made.",
        standard: Standard::Known,
        against: "Run lengths written out by hand, e.g. c1 as 1-5:1, 6-8:2, 9-20:1; `--write-cov` text of a SAM and the same as BAM compared with the hand text.",
        result: "All pass. Mutation: inverting the secondary skip fails 5 tests (depth and cli, and the end-to-end test). Duplicate and QC-fail reads are counted, and = and X count while D and N move on without covering (tests).",
        limits: "The BAM files are made by the crate's own test writer, not by samtools; no real BAM or CRAM, and no gzip-packed SAM was tried. From memory, `samtools depth` skips duplicate and QC-fail reads by default, which this program counts; not checked, samtools was not run.",
        tests: &[
            ("src/seq/flagger/tests/depth.rs", "the_coverage_of_a_small_sam_is_the_one_counted_by_hand"),
            ("src/seq/flagger/tests/depth.rs", "a_secondary_alignment_is_counted_only_when_asked"),
            ("src/seq/flagger/tests/depth.rs", "windows_are_made_from_the_same_coverage"),
            ("src/seq/flagger/tests/depth.rs", "a_bam_file_gives_what_the_sam_does_and_reads_come_in_any_order_within_a_target"),
            ("src/seq/flagger/tests/depth.rs", "a_cigar_of_only_inserted_and_clipped_bases_covers_nothing"),
            ("src/seq/flagger/tests/depth.rs", "a_file_with_a_header_and_no_alignments_is_all_zero"),
            ("src/seq/flagger/tests/depth.rs", "alignments_that_are_not_together_by_target_are_refused_not_held_in_memory"),
            ("src/seq/flagger/tests/depth.rs", "an_alignment_past_the_end_of_its_target_a_missing_header_and_an_unknown_target_are_refused"),
            ("src/seq/flagger/tests/depth.rs", "a_bam_file_that_is_cut_short_is_refused"),
            ("src/seq/flagger/tests/cli.rs", "a_sam_or_a_bam_file_gives_the_coverage_file_that_was_counted_by_hand"),
            ("src/seq/flagger/tests/depth.rs", "equal_and_mismatch_bases_count_and_a_skipped_stretch_moves_on_without_covering"),
            ("src/seq/flagger/tests/depth.rs", "duplicates_and_reads_that_failed_the_checks_are_counted_and_every_base_is_covered"),
            ("src/seq/flagger/tests/depth.rs", "a_header_that_claims_more_than_sam_and_bam_allow_is_refused_and_not_allocated_for"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "End to end from a made-up assembly and simulated reads: a truth of 50,000 random bases; assembly of 56,000 in 2 contigs with a collapsed stretch (6 kb present twice in the truth), a falsely duplicated stretch (6 kb once in the truth, twice in the assembly), a wrong region (6 kb not in the truth); 2,000 reads of 1,000 bases (40x), both strands, 0.3 % each of substitutions, insertions and deletions, mapped by the crate's mapper; windows of 250. Shares are of the inner windows (at least one read length from a region's ends). Then the same run with `--count-secondary`.",
        standard: Standard::Known,
        against: "The planted regions. Measured: four unique stretches 100 % Hap; collapsed 100 % Col; wrong region 100 % Err; the two copies of the false duplication 81.2 % and 87.5 % Dup (the rest Hap). Fit: start 39.84 (estimated), 15 iterations, Hap mean 38.88, v 1.121; Err 10.71 / Dup 19.20 / Hap 59.38 / Col 10.71 % of bases. With `--count-secondary`: both copies 0 % Dup and 100 % Hap (Hap mean 40.59). The .cov written by the run, read back, gives a byte-identical BED.",
        result: "Passes at bounds 0.9 (all regions but the copies) and 0.75 (the copies), set under the measured shares; the count-secondary test asserts Dup under 0.25. Mutation: inverting the secondary skip also fails this test; the quadratic mutation fails it too.",
        limits: "The mapper breaks ties by target order, so exactly identical copies give every read to copy 1 (observed once in a scratch run, not kept: copy 1 100 % Hap, copy 2 100 % Err), and random SNP copies give winner-takes-all stretches of 1-3 kb (observed in a scratch run: 12, 3, 7 a base over 3 kb of one copy against 44, 42, 33 on the other). The test therefore uses copies differing at interleaved places (every 80th base from 10 vs from 50). The 81 % and 88 % say nothing about real near-identical copies. Small genome; truth, reads and windows are all simulated here.",
        tests: &[
            ("src/seq/flagger/tests/whole.rs", "planted_collapse_false_duplication_and_wrong_region_are_called_and_the_rest_is_haploid"),
            ("src/seq/flagger/tests/whole.rs", "counting_secondary_alignments_puts_each_read_on_both_copies_and_the_false_duplication_is_called_haploid"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Command line, error paths and the never-overwrite guard: the usage names every option; 30 bad argument lists exit 2 before any file is read; failed work exits 1 and writes nothing; the 7 files are written and the output folder is made; a gzip input equals the plain one; an input equal to any output (including `--write-cov`, a dot-path spelling, or an output that is a folder) is refused before any work or output; a start of 1e200 or 1e-320 is refused with a message (a huge window beside ordinary ones is limited and fitted); an output folder or a `--write-cov` folder that cannot take the answer is found out before any work and nothing is made; nothing to fit and bad options (window 0, expected 0 or NaN, 0 components, 0 iterations, negative tolerance, duplicate or blank label names, a quote in the track name) are errors, not panics.",
        standard: Standard::Known,
        against: "Exit codes and messages written in the tests; the files compared before and after for byte equality.",
        result: "All pass. Mutation: disabling the same-file guard fails the two guard tests.",
        limits: "The guard relies on the shared `same_file`; Windows paths were not tried here. `--threads` is accepted and ignored (said on stderr). The files are written beside their places and then renamed one after another, so a failure at a rename (a file locked in its place) can leave the files before it. A second test of a read-only folder runs on Unix only and is not listed.",
        tests: &[
            ("src/seq/flagger/tests/cli.rs", "bad_arguments_are_refused_before_any_file_is_read_and_exit_with_2"),
            ("src/seq/flagger/tests/cli.rs", "work_that_fails_exits_with_1_and_writes_nothing"),
            ("src/seq/flagger/tests/cli.rs", "an_input_is_never_written_over_and_nothing_is_written_when_one_output_cannot_be"),
            ("src/seq/flagger/tests/cli.rs", "the_coverage_file_is_not_written_over_the_alignments_or_over_an_answer_file"),
            ("src/seq/flagger/tests/cli.rs", "a_run_writes_the_seven_files_in_a_folder_it_makes_and_says_what_it_did"),
            ("src/seq/flagger/tests/cli.rs", "a_gzip_file_gives_the_answer_of_the_plain_one"),
            ("src/seq/flagger/tests/cli.rs", "label_names_the_track_name_the_minimum_blocks_and_the_presets_are_used"),
            ("src/seq/flagger/tests/cli.rs", "alignments_that_are_not_sorted_and_a_file_that_is_not_alignments_exit_with_1"),
            ("src/seq/flagger/tests/cli.rs", "the_usage_names_every_option_and_help_is_not_an_error"),
            ("src/seq/flagger/tests/recovery.rs", "a_run_with_nothing_to_fit_or_options_that_cannot_be_used_is_an_error_and_not_a_panic"),
            ("src/seq/flagger/tests/cli.rs", "an_assembly_and_every_reads_file_are_never_written_over_either"),
            ("src/seq/flagger/tests/cli.rs", "a_folder_that_cannot_take_the_answer_is_found_out_before_the_work_and_nothing_is_made"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Determinism: the same input gives the same answer; the files are the same byte for byte across runs with 40 contigs (contigs run on all cores and their sums are added in contig order).",
        standard: Standard::Known,
        against: "Two runs compared for equal log-likelihood vectors, fitted models, labels and file bytes.",
        result: "Pass on this machine.",
        limits: "Tested at this machine's core count only; not tried with other numbers of cores.",
        tests: &[
            ("src/seq/flagger/tests/recovery.rs", "the_same_input_gives_the_same_answer_every_time"),
            ("src/seq/flagger/tests/cli.rs", "the_same_run_twice_gives_files_that_are_the_same_byte_for_byte"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Agreement of the calls, fitted parameters or output files with HMM-Flagger's own on the same input.",
        standard: Standard::Untested,
        against: "HMM-Flagger itself (and its default trunc_exp_gaussian model, which is not built).",
        result: "Not done: it was not run beside this program, none of its source or paper was read, and no number of its is claimed. Real reads, a real assembly, a real `.cov` from its tools, 8,000 or 16,000-base windows on real data were never used.",
        limits: "Nothing says its calls agree. The documents' default model differs from the Gaussian-only one built here, and its chunking, random start and dependency factors are not built.",
        tests: &[],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Removing HiFi reads that hold the PacBio adapter (after HiFiAdapterFilt)",
        standard: Standard::Known,
        against: "36 reads simulated here from random bases (5 to 20 kb; substitutions 0.06 %, insertions 0.02 %, deletions 0.02 %, about 0.1 % in all), 21 of them with the 45-base SMRTbell adapter planted (3 reads each: at the 5' end, at the 3' end, inside, as reverse complement at the 5' end, as reverse complement inside, inside with one base of 45 changed, and that reversed) and 15 clean. The truth is where each adapter was put.",
        result: "The blocklist is exactly the 21 planted names, in input order. The filtered FASTQ is the 15 clean reads in order, byte for byte. The table has 21 lines; each has the planted start and end in the read and 1 and 45 in the adapter (45 and 1 for the reverse complement). Identity is 100.000 and score 90 for the 15 exact copies, and 97.778 and score 85 for the 6 with one base changed. The stats say 36 reads, 21 removed, 15 kept, 58.3333 percent, 21 hits, and the planted counts of bases. At -l 46 none is removed (45 columns); at -m 100 only the 15 exact copies. Two copies of the adapter in one read (275 reads, five kinds, either strand, 0 to 100 bases apart) are two hits where they were put.",
        limits: "Simulated reads only; nothing real. Only whole copies of the adapter, and copies with one base changed, were planted inside reads. The hits are those of this program's own search (seeds and local alignment, scores of its own choice), not BLAST's, and the output was never compared with HiFiAdapterFilt's. The adapter sequence is as the author knew it, not checked against any database.",
        tests: &[
            ("src/seq/hifiadapt/tests/command.rs", "exactly_the_planted_reads_are_removed_and_the_rest_come_through_in_order"),
            ("src/seq/hifiadapt/tests/command.rs", "the_table_has_the_coordinates_of_what_was_planted_in_blast_columns"),
            ("src/seq/hifiadapt/tests/command.rs", "the_statistics_are_the_planted_counts"),
            ("src/seq/hifiadapt/tests/command.rs", "a_longer_minimum_removes_nothing_and_a_perfect_one_removes_the_exact_copies_only"),
            ("src/seq/hifiadapt/tests/search.rs", "an_adapter_is_found_where_it_was_put_and_with_the_coordinates_of_a_blast_table"),
            ("src/seq/hifiadapt/tests/seeds.rs", "two_copies_near_each_other_are_two_hits_where_they_are"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "The length and identity a hit must have (hifiadapt -l and -m)",
        standard: Standard::Known,
        against: "Reads made by hand: the adapter cut to 43 bases (43 columns, 100 %); an adapter with two bases changed (43 of 45 columns, 95.56 %); a 100-base adapter of our own with four bases changed (96.0 %); one base changed or one base missing in 45 columns (97.78 %); 30 and 44 bases of the adapter; the empty read and repeats such as poly-A, (GGA)n and (ACAAC)n.",
        result: "43 columns: no hit at -l 44, a hit at -l 43. 95.56 %: no hit at -m 97, a hit at -m 95. 96.0 %: no hit at -m 97 and -m 96.5, a hit at -m 96 and -m 95. 97.78 % (one change, or one missing base with one gap): a hit. 44 bases of the adapter: a hit; 30 bases: none. 20,000 random bases, poly-A, poly-N, (GGA)n, (ACAAC)n and the empty read: no hit. The check of whether the seeds can miss a hit that passes says: no at 44/97, 44/95 and 20/100; yes at 44/90, 20/95 and 5/100 (and the run says so on the standard error). Against a plain Smith-Waterman of the adapter over the whole read (a different program, written for the test), a hit is reported if and only if the best alignment passes, with the right coordinates and counts, in 24,000 reads with three to six edits and, in an `#[ignore]` test of half a minute (run in review, not in the usual run), in 521,320 reads with one or two edits at every place of the adapter; no miss and no wrong coordinate was found, and the same at -m 95.",
        limits: "The thresholds are applied to this program's own local alignment, which cuts off end bases that do not pay for themselves (with its scores, a mismatch at the 2nd base of an adapter leaves 43 columns, so no hit at -l 44). It is not BLAST's HSP, and nothing shows how the two differ on real reads. One alignment is made for each stretch of the read, so two copies in one stretch are not both listed. **A hit that passes by the numbers is not always found, by design:** 28 of the 364 single edits of the adapter (the 2nd base from either end changed, some bases missing or added near an end) give no hit at 44 and 97 because the best local alignment stops short of the change; whether BLAST does the same was not checked. The claim of no miss is for the built-in adapter at the defaults and at -m 95: other adapters and two overlapping copies were not tried.",
        tests: &[
            ("src/seq/hifiadapt/tests/search.rs", "a_hit_of_43_columns_is_not_reported_at_44_and_is_at_43"),
            ("src/seq/hifiadapt/tests/search.rs", "a_hit_of_95_6_percent_is_not_reported_at_97_and_is_at_95"),
            ("src/seq/hifiadapt/tests/search.rs", "a_hit_of_exactly_96_percent_is_reported_at_96_and_not_above"),
            ("src/seq/hifiadapt/tests/search.rs", "one_mismatch_or_one_missing_base_in_45_columns_is_97_8_percent_and_passes"),
            ("src/seq/hifiadapt/tests/search.rs", "reads_with_no_adapter_in_them_have_no_hits_whatever_they_are"),
            ("src/seq/hifiadapt/tests/search.rs", "the_seeds_find_every_place_that_can_pass_at_the_defaults_and_not_at_lower_identities"),
            ("src/seq/hifiadapt/tests/command.rs", "a_setting_at_which_the_seeds_could_miss_a_hit_is_said_and_the_defaults_say_nothing_of_it"),
            ("src/seq/hifiadapt/tests/seeds.rs", "one_or_two_edits_at_the_worst_places_are_found_exactly_when_the_best_alignment_passes"),
            ("src/seq/hifiadapt/tests/seeds.rs", "at_95_percent_two_changes_or_gaps_are_found_too"),
            ("src/seq/hifiadapt/tests/seeds.rs", "three_to_six_edits_at_random_are_found_exactly_when_the_best_alignment_passes"),
            ("src/seq/hifiadapt/tests/seeds.rs", "the_single_edits_that_are_no_hit_at_the_defaults_are_those_within_a_few_bases_of_an_end"),
            ("src/seq/hifiadapt/tests/search.rs", "a_percent_typed_as_a_decimal_counts_exactly_where_it_is_met"),
            ("src/seq/hifiadapt/tests/search.rs", "a_read_of_the_matches_that_are_needed_and_no_more_is_searched"),
            ("src/seq/hifiadapt/tests/search.rs", "a_read_and_an_adapter_of_one_letter_do_not_hold_a_place_for_every_pair_of_positions"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Local alignment of an adapter in a stretch of a read (hifiadapt)",
        standard: Standard::Known,
        against: "Cases whose score and counts were worked out by hand with +2 for a match, -3 for a mismatch and -(5 + 2g) for a gap of g columns: an exact 45-base copy, one mismatch, one base missing, one base too many, three bases missing, a mismatch at the 1st, 2nd and 3rd base from either end, N in the read, nothing in common, empty sequences.",
        result: "Scores 90, 85, 81, 83 and 73 as worked out; columns, matches, mismatches and gap openings as counted by hand; a mismatch at the 1st base leaves 44 columns, at the 2nd 43, at the 3rd is kept (45); the same at the other end; N never matches; empty or unrelated sequences give no alignment and no panic.",
        limits: "Hand-worked cases of one adapter; no comparison with another aligner (crate::seq::align is global and gives no coordinates, so it could not be used). The scores are this program's own choice.",
        tests: &[
            ("src/seq/hifiadapt/tests/local.rs", "an_exact_copy_is_aligned_end_to_end_and_the_flanks_are_left_out"),
            ("src/seq/hifiadapt/tests/local.rs", "a_base_missing_from_the_read_is_one_gap_column"),
            ("src/seq/hifiadapt/tests/local.rs", "a_gap_of_three_is_one_gap_open_and_costs_five_and_two_a_column"),
            ("src/seq/hifiadapt/tests/local.rs", "a_mismatch_at_the_first_base_is_cut_off_and_one_at_the_second_cuts_two"),
            ("src/seq/hifiadapt/tests/local.rs", "an_empty_side_gives_none_and_no_panic"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Reading BAM, FASTQ and FASTA for hifiadapt, and the reads it writes",
        standard: Standard::Known,
        against: "The same 6 simulated reads (3 with an adapter) written as FASTQ, FASTA (also wrapped at 60 bases), PacBio BAM (BGZF, built with the BAM test writer) with and without qualities; FASTQ and FASTA each plain and packed with gzip, in two gzip members, with CR LF line ends, a header comment, lower case, N and IUPAC letters, qualities over the whole range; and BAMs with no records, a read of no bases, qualities of 94 and 200.",
        result: "Every form gives the same blocklist (the 3 planted names) and the clean reads as they were (FASTQ: header, bases and qualities byte for byte, the + line alone; FASTA and BAM without qualities: the quality I at every base; BAM qualities in the file's orientation, cut to ~ above 93). A BAM with no records and a read of no bases are no trouble. A header that is not UTF-8 comes out byte for byte as it went in.",
        limits: "BAM files are the unaligned records of a test writer, not files from a PacBio instrument; aligned BAMs (secondary and supplementary records, reverse-strand flags) are not treated specially. SAM text is not read. No large file was read, so the batching is shown only by identical output at tiny batch sizes. A BAM that is not BGZF (a raw BAM) is refused, as a BAM cut short is.",
        tests: &[
            ("src/seq/hifiadapt/tests/formats.rs", "fastq_plain_or_packed_gives_the_same_blocklist_and_the_clean_reads_as_they_were"),
            ("src/seq/hifiadapt/tests/formats.rs", "fasta_plain_or_packed_comes_out_as_fastq_with_one_quality_at_every_base"),
            ("src/seq/hifiadapt/tests/formats.rs", "what_a_fastq_record_holds_goes_through_as_it_was"),
            ("src/seq/hifiadapt/tests/formats.rs", "a_pacbio_bam_is_read_with_its_qualities_in_the_orientation_it_has"),
            ("src/seq/hifiadapt/tests/formats.rs", "a_bam_without_qualities_is_written_with_the_quality_i_and_one_above_93_is_cut_to_the_tilde"),
            ("src/seq/hifiadapt/tests/formats.rs", "a_bam_with_no_records_or_with_a_read_of_no_bases_is_no_trouble"),
            ("src/seq/hifiadapt/tests/formats.rs", "a_header_that_is_not_utf8_comes_out_as_it_went_in_and_so_does_a_name_on_the_blocklist"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "hifiadapt never writes over an input, puts its four files only after the work has ended well, and refuses bad input",
        standard: Standard::Known,
        against: "Inputs named as each of the four outputs, another name of the same file (./), the --adapters file named as an output, a folder in the place of an output, two inputs of one prefix, -p with two inputs; a second input cut short after a good first one with an old output file in place; gzip files cut at half, 4 bytes before the end and after 1 byte; BAMs cut short or not BAM; eight wrong FASTQ files; empty files and a .bam of nothing; bad adapters files; names with blanks, repeated names, reads of no bases.",
        result: "Each output that is an input is refused with exit 2 and the input and the folder are as they were. A failed run leaves no file and keeps an old output as it was; a good run replaces it. Damaged or wrong input is exit 1 naming the file (and the record) with nothing written. Empty input gives four files of zeros (percent NA). Of two records with one name only the one with an adapter is removed; the blocklist holds the first word of the header; a read of no bases is kept.",
        limits: "Tried on this Mac only; the rename over a file that is there and the same-file test were not tried on Windows. A run that is killed leaves its .tmp files. A folder made for the files stays, empty, when the run fails later. The blocklist, being names, cannot tell two records of one name apart if another program uses it. The four files are moved into place by renames made one after another, so a failure at one rename (a file locked in its place) would leave the files before it.",
        tests: &[
            ("src/seq/hifiadapt/tests/guard.rs", "an_output_that_is_an_input_is_refused_before_anything_is_read_or_written"),
            ("src/seq/hifiadapt/tests/guard.rs", "another_name_of_the_same_file_is_the_same_file"),
            ("src/seq/hifiadapt/tests/guard.rs", "the_adapters_file_is_not_written_over_either"),
            ("src/seq/hifiadapt/tests/guard.rs", "files_that_are_there_are_replaced_by_a_run_that_ends_well_and_kept_by_one_that_does_not"),
            ("src/seq/hifiadapt/tests/guard.rs", "a_gzip_file_cut_short_is_an_error_and_nothing_is_written"),
            ("src/seq/hifiadapt/tests/guard.rs", "input_that_is_not_what_it_says_is_an_error_and_names_the_file_and_the_record"),
            ("src/seq/hifiadapt/tests/guard.rs", "empty_input_is_no_reads_and_four_files_of_zeros"),
            ("src/seq/hifiadapt/tests/guard.rs", "names_with_blanks_repeat_and_reads_of_no_bases_are_handled_one_read_at_a_time"),
            ("src/seq/hifiadapt/tests/command.rs", "a_prefix_with_several_inputs_and_two_inputs_with_one_stem_are_refused_and_nothing_is_written"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "hifiadapt gives the same files whatever the threads and the batches, with --adapters and prefixes",
        standard: Standard::Known,
        against: "24 of the simulated reads, run with no -t and with -t 0, 1, 3 and 64, and with batches that end at (reads, bases) of (1, 1), (3, 1,000), (5, 200,000) and (1,000,000, 1); and runs with a custom adapter (both strands, gzip, two files), prefixes, an output folder and several inputs.",
        result: "All nine runs give the four files byte for byte the same, the gzip file too. A custom --adapters FASTA replaces the built-in adapter: reads with the built-in one are then kept and reads with the custom one, or its reverse complement, are removed (subject name from the FASTA header, 1 to 60 and 60 to 1). Prefix, output folder and the prefix from the file name (.gz and .bam/.fastq/.fq/.fasta/.fa/.fna taken off) are as documented.",
        limits: "Thread independence is shown on a few thousand reads and 9 runs, not on a large file or on other machines. Speed and memory were not measured (the machine was heavily loaded).",
        tests: &[
            ("src/seq/hifiadapt/tests/command.rs", "the_answer_does_not_depend_on_the_threads_nor_on_the_size_of_a_batch"),
            ("src/seq/hifiadapt/tests/command.rs", "adapters_given_replace_the_built_in_one_and_both_strands_of_each_are_searched"),
            ("src/seq/hifiadapt/tests/command.rs", "adapters_in_several_files_or_packed_are_all_searched"),
            ("src/seq/hifiadapt/tests/command.rs", "bad_adapters_are_work_that_failed_and_leave_nothing"),
            ("src/seq/hifiadapt/tests/command.rs", "a_prefix_and_an_output_folder_name_the_files_and_the_folder_is_made"),
            ("src/seq/hifiadapt/tests/command.rs", "without_a_prefix_each_input_gives_its_own_from_its_name"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Which reads hifiadapt removes from real HiFi data, against HiFiAdapterFilt",
        standard: Standard::Untested,
        against: "Nothing here: no real HiFi reads, no run of HiFiAdapterFilt or BLAST, and the adapter database of HiFiAdapterFilt was not read.",
        result: "Not measured. The program removes the reads that its own search finds an adapter in.",
        limits: "How many reads it removes more or fewer than HiFiAdapterFilt, on real or simulated data, is unknown. The built-in adapter sequence is as the author knew it and is not checked against UniVec NGB00972.1 or a real SMRTbell prep. The alignment scores (+2, -3, gap 5 + 2g) are the program's own and are not known to be BLAST's. The FCS-adaptor mode is not built.",
        tests: &[],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Polishing a draft assembly with the reads that overlap it (after Racon)",
        standard: Standard::Known,
        against: "Made-up genomes of random bases whose truth is known: a 6,000-base genome with a draft at 3 % errors (183 edits from the truth) and 148 reads of up to 1,000 to 2,000 bases from both strands at 30 times depth with 9 % errors, overlapped by this program's own mapper (PAF with CIGAR); a 4,000-base genome (draft 127 edits) at 25 times, polished from PAF with the CIGAR, from PAF without it (aligned here), from SAM and from MHAP made from the same PAF; and a 1,203-base target with six errors planted at bases 0, 499, 500, 999, 1000 and 1202 (the edges of 500-base windows) and four exact reads, two on each strand.",
        result: "The 6,000-base draft went from 183 edits to 3 (12 of 13 windows polished). The 4,000-base draft went from 127 edits to 0 with the CIGAR and to 0 without it; the SAM answer is byte for byte the PAF answer and the MHAP answer the bare-PAF answer. All six planted errors at window edges are put right (the output equals the truth, 3 of 3 windows, 4 reads). The same output comes out with 1, 4 and all threads.",
        limits: "Racon was not run (only its README was read), so nothing says the bases equal Racon's. Made-up data: errors independent and uniform (substitutions, deletions and insertions a third each), none of the runs of one base of real nanopore or PacBio reads; no real reads, genome or overlaps from another program. Each number is one run with fixed seeds, not an average. The SAM and MHAP were written by the tests from the PAF, so they show the readers on the shapes the tests write, not on files another program wrote. Nothing above a 6,000-base genome; time (0.22 s and 0.42 s in two runs on a busy Mac for the first case) and memory were not measured at scale. Which window of the 13 was left unpolished was not looked at.",
        tests: &[
            ("src/seq/polish/tests/whole.rs", "polishing_a_draft_with_the_mappers_overlaps_brings_it_close_to_the_truth"),
            ("src/seq/polish/tests/whole.rs", "the_same_overlaps_as_sam_or_as_mhap_give_what_the_paf_gives"),
            ("src/seq/polish/tests/whole.rs", "errors_on_the_edges_of_windows_are_put_right_by_exact_reads_from_both_strands"),
            ("src/seq/polish/tests/whole.rs", "the_output_is_the_same_for_any_number_of_threads"),
            ("src/seq/polish/tests/command.rs", "a_run_writes_the_polished_sequence_with_its_tags_to_the_file_asked_for"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Polishing a draft assembly with short reads aligned to every place (after Polypolish)",
        standard: Standard::Known,
        against: "Twenty rows of the debug table of Polypolish's wiki (depth, votes, the two thresholds and what is done, as the wiki shows them) through the decision; and a made-up genome of random bases whose truth is known: 2,100 bases with a 300-base repeat twice, 420 pairs of reads of 100 bases from both strands (40 times), the draft with one error in a unique stretch and one in the middle of the second copy of the repeat, polished by `run` with this program's own all-places aligner and by `map`, `filter` and `polish` apart.",
        result: "All twenty rows give the thresholds, status and base of the wiki. The draft comes out equal to the truth in both ways, two bases changed; the filter adds only a `ZP:Z:fail` tag to lines of reads that have several places; a read in a repeat has a line for each copy; an error in one copy of a repeat is put right by reads of the other.",
        limits: "Polypolish was not run (only its wiki and first paper were read; its second paper could not be opened), so nothing says the bases equal Polypolish's: the rounding of the thresholds (ties to even), trimming at the right end only, the order of the statuses, how mates are found and the percentile method are this program's reading of an example. Made-up reads without errors, one genome of 2,100 bases; no real reads, no draft from a real assembler, no alignments from `bwa mem -a`; the aligner's accuracy against BWA's, the speed and the memory of a genome of megabases were not measured; --careful and --max_errors follow the wiki alone.",
        tests: &[
            ("src/seq/polypolish/tests/decide.rs", "the_rows_of_the_published_example_come_out_the_same"),
            ("src/seq/polypolish/tests/command.rs", "run_puts_right_two_errors_one_of_them_in_a_repeat"),
            ("src/seq/polypolish/tests/command.rs", "map_filter_and_polish_apart_give_the_same_and_the_filter_only_adds_a_tag"),
            ("src/seq/polypolish/tests/pileup.rs", "a_repeat_with_an_error_in_one_copy_is_put_right_by_reads_of_the_other"),
            ("src/seq/polypolish/tests/map.rs", "a_read_of_a_repeat_has_a_line_for_each_copy_and_only_the_first_has_the_bases"),
            ("src/seq/polypolish/tests/filter.rs", "the_usual_range_is_from_the_nearest_rank_percentiles_of_the_pairs_with_one_alignment_each"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Genotyping HLA and KIR genes from reads (after T1K)",
        standard: Standard::Known,
        against: "Genes made up of a random sequence of 600 bases with one to three alleles that differ at sites 60 bases apart, named as KIR alleles are; reads of 100 bases and pairs from fragments of 300, cut from a chosen genotype on either strand with 0.5 % substitutions, about 150 reads for each allele; the weights, the upper tail of the normal distribution and the alignment worked out by hand.",
        result: "A heterozygous gene is called with both alleles and quality 60, a homozygous gene with one allele and an empty second, genes of one reference each from their own reads and a gene without reads as 0, six reads of a third series among 400 are left out, pairs give the same genotype as single reads, alleles the reads cannot tell apart are reported together, and a difference inside an intron counts against an allele unless it is relaxed. Four changes made on purpose to the program (a rare allele not dropped, mates facing the wrong way, the relaxed count unused, the overhang of a read not credited) each made a test fail.",
        limits: "T1K was not run and nothing says the calls equal T1K's: its source was read from web pages (MIT licence) but not all of it (the analyzer, the barcode corrector and the BAM extractor were not), and some constants (the k of the genotyper, the k that compares genes) are guesses. Never run on real reads or on real IPD-IMGT/HLA or IPD-KIR alleles, which are far longer and far more alike than made-up ones; the accuracy of the paper is not reproduced. No BAM input, barcodes, new variants, copy number or t1k-build.",
        tests: &[
            ("src/seq/t1k/tests.rs", "a_heterozygous_gene_is_called_with_both_alleles"),
            ("src/seq/t1k/tests.rs", "a_homozygous_gene_is_called_with_one_allele_and_an_empty_second"),
            ("src/seq/t1k/tests.rs", "the_genes_of_a_reference_are_called_each_from_its_own_reads"),
            ("src/seq/t1k/tests.rs", "reads_in_pairs_give_the_same_genotype"),
            ("src/seq/t1k/tests.rs", "a_few_reads_of_a_third_series_are_left_out"),
            ("src/seq/t1k/tests.rs", "a_difference_in_an_intron_counts_against_an_allele_unless_it_is_relaxed"),
            ("src/seq/t1k/tests.rs", "the_command_writes_the_files_of_a_genotype"),
            ("src/seq/t1k/tests.rs", "the_upper_tail_of_the_normal_distribution"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Correcting reads with the reads that overlap them (polish -f)",
        standard: Standard::Known,
        against: "A made-up 3,000-base genome, 60 reads of 1,000 to 1,500 bases from both strands at 10 % errors (each wholly inside the genome, so the ends are thinly covered), overlapped against themselves by this program's mapper with the ava-ont preset (1,580 overlaps, 60 of them of a read with itself); each read's truth is the piece of the genome it was taken from.",
        result: "All 60 reads were written. The edit distance to the truth fell from 7,065 in 75,510 bases (9.36 %) to 770 (1.02 %). The overlaps of a read with itself are left out only with -f and are used without it. With --map and -f the reads are corrected by each other in one command.",
        limits: "One run with fixed seeds; made-up uniform errors only; no real reads; the mapper's own overlaps only (4 of the 1,580 lines had a CIGAR shorter than their columns and were believed from their start); Racon was never run, so the corrected reads are not claimed to equal Racon's; reads of one 3 kb genome, nothing larger.",
        tests: &[
            ("src/seq/polish/tests/whole.rs", "reads_corrected_with_the_reads_that_overlap_them_come_out_nearer_their_truth"),
            ("src/seq/polish/tests/command.rs", "fragment_correction_with_map_corrects_the_reads_by_each_other"),
            ("src/seq/polish/tests/select.rs", "an_overlap_of_a_read_with_one_of_its_own_name_is_left_out_only_in_fragment_correction"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "The partial-order graph and its consensus (Lee et al.)",
        standard: Standard::Known,
        against: "Small graphs whose answer can be counted by hand (identical layers, one odd base in the backbone or in a layer, a deletion or insertion held by the minority or the majority, a tie decided by quality, a layer with a span, the two trimming bars), and many graphs of noisy layers made from a random sequence.",
        result: "The consensus is what the count by hand gives in every small case. A base that a layer has before its first or after its last aligned base is not put in (a first version let a lone inserted base become the start of the consensus). Many graphs of noisy layers never make a cycle and give a consensus close to the truth. An empty layer or one whose table would be over 8,000,000 cells is refused and changes nothing.",
        limits: "Written from the descriptions of the papers, whose text was not open; where the papers' rules differ, this program is wrong. The consensus is the simple heaviest bundle with this program's own tie-breaks and no branch completion. No graph was compared with another program's.",
        tests: &[
            ("src/seq/polish/tests/poa.rs", "one_odd_base_is_outvoted_whether_it_sits_in_the_backbone_or_in_a_layer"),
            ("src/seq/polish/tests/poa.rs", "a_deletion_in_the_majority_wins_and_so_does_a_majority_insertion"),
            ("src/seq/polish/tests/poa.rs", "qualities_decide_a_tie"),
            ("src/seq/polish/tests/poa.rs", "bases_a_layer_has_before_its_first_and_after_its_last_aligned_base_are_not_put_in"),
            ("src/seq/polish/tests/poa.rs", "a_graph_that_has_taken_many_noisy_layers_stays_in_order_and_gives_a_close_consensus"),
            ("src/seq/polish/tests/poa.rs", "many_graphs_of_noisy_layers_never_make_a_cycle"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Cutting overlaps at window edges and choosing layers (breaking points, windows, quality, trimming)",
        standard: Standard::Known,
        against: "CIGARs laid out by hand over windows of known size (matches that cross an edge, deletions and insertions at an edge, leading and trailing deletions), and exact reads on both strands with and without Phred scores over targets of several window sizes.",
        result: "Each window gets the piece of the read that lies in it, and a deletion across an edge starts no piece. A window with two layers is polished and with one keeps the target's bases; a layer under a fiftieth of the window is not used; a layer of low mean quality is not used and a read with no qualities always is; a read on the other strand is turned back with its qualities; the ends of a target are trimmed where fewer than half the layers pass and the middle never.",
        limits: "The rules at an edge, the least layer, the two-layer rule and the trimming rule are this program's own and nothing says they are Racon's. Hand-made and exact-read cases only, apart from the whole runs.",
        tests: &[
            ("src/seq/polish/tests/pieces.rs", "a_match_run_is_cut_at_every_window_edge"),
            ("src/seq/polish/tests/pieces.rs", "a_deletion_over_a_window_edge_is_in_neither_piece_beyond_its_bases"),
            ("src/seq/polish/tests/pieces.rs", "an_insertion_goes_to_the_window_of_the_next_target_base"),
            ("src/seq/polish/tests/window.rs", "every_window_that_has_two_layers_is_polished_and_the_windows_are_joined_in_order"),
            ("src/seq/polish/tests/window.rs", "a_window_that_has_one_layer_only_is_not_polished_and_keeps_the_targets_bases"),
            ("src/seq/polish/tests/window.rs", "a_layer_of_a_low_mean_quality_is_not_used_and_a_read_with_no_qualities_always_is"),
            ("src/seq/polish/tests/window.rs", "a_read_that_lies_on_the_other_strand_is_turned_back_with_its_qualities"),
            ("src/seq/polish/tests/window.rs", "the_ends_of_a_target_are_trimmed_where_fewer_than_half_the_layers_pass_and_the_middle_never"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Reading the files: reads and targets, PAF, SAM and MHAP overlaps, and the choice of overlaps",
        standard: Standard::Known,
        against: "Lines and files written by hand for each format and each refusal (PAF with and without cg, a CIGAR that is longer or shorter than its columns, SAM with clips on either strand, MHAP with numbers for names, gzip, blank lines, Windows line ends, empty or cut files, repeated names), and overlaps whose error rate is exactly at the threshold, repeats on one read, and circles.",
        result: "Each format gives the places, the strand and the runs that were written; each bad line is refused with its line number; a CIGAR longer than its columns is refused and a shorter one is believed from its start on either strand; an overlap exactly at -e stays and one over it is left out; of two overlaps of one read on the same part of it the longer on the target stays, and two on different parts both stay.",
        limits: "No file written by another program was read: the SAM and MHAP are hand-made or made by the tests from a PAF, and the MHAP reading (numbers as places in the file, the strand from the two flags, the error column unused) is this program's own guess at a format the README only names. The error rate and the repeat rule are this program's own.",
        tests: &[
            ("src/seq/polish/tests/overlap.rs", "a_paf_line_with_its_cigar_gives_the_places_the_strand_and_the_runs"),
            ("src/seq/polish/tests/overlap.rs", "a_cigar_that_stops_short_of_the_columns_is_believed_from_its_start_on_either_strand"),
            ("src/seq/polish/tests/overlap.rs", "a_sam_line_on_the_reverse_strand_has_its_part_counted_from_the_other_end_and_hard_clips_count_to_the_length"),
            ("src/seq/polish/tests/overlap.rs", "an_mhap_line_gives_numbers_for_names_and_a_strand_from_the_two_flags"),
            ("src/seq/polish/tests/seqs.rs", "nothing_there_or_not_a_sequence_file_is_refused_in_words"),
            ("src/seq/polish/tests/select.rs", "an_overlap_whose_error_rate_is_over_the_threshold_is_left_out_and_one_at_it_is_kept"),
            ("src/seq/polish/tests/select.rs", "of_two_overlaps_of_a_read_with_a_target_that_lie_on_the_same_part_of_the_read_the_longer_stays"),
            ("src/seq/polish/tests/select.rs", "an_overlap_with_no_cigar_is_aligned_end_to_end_and_the_runs_are_found"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "The command line of polish: options, exit codes, and never writing over an input",
        standard: Standard::Known,
        against: "Runs of the command on small made-up files in a folder of their own: every flag by its short, long and equals-sign form, gzip files, - and --map for the overlaps, an output that is one of the inputs (by name and by another path to the same file), an output that cannot be put, bad arguments, empty or wrong files.",
        result: "An output that is one of the three inputs is refused before any file is read and nothing is changed; an output that cannot be put is found out first and nothing is left behind; bad arguments give exit 2 and failed work exit 1 with a message in words; the report says how many overlaps were used and why the others were not, and how many windows were polished.",
        limits: "Not run on Windows (the file-identity test is the shared one of gfastats and was not run there for this command); a very large input, a full disk and an output on a slow or network file system were not tried.",
        tests: &[
            ("src/seq/polish/tests/command.rs", "a_file_that_is_to_be_written_is_never_one_that_is_read_and_nothing_is_done_first"),
            ("src/seq/polish/tests/command.rs", "an_output_that_cannot_be_put_is_found_out_and_nothing_is_left_behind"),
            ("src/seq/polish/tests/command.rs", "bad_arguments_are_exit_2_and_work_that_fails_is_exit_1"),
            ("src/seq/polish/tests/command.rs", "files_that_are_empty_cut_short_or_the_wrong_ones_are_errors_with_words_and_no_output"),
            ("src/seq/polish/tests/command.rs", "the_flags_are_those_of_the_readme_by_their_short_and_long_names_and_with_an_equals_sign"),
            ("src/seq/polish/tests/command.rs", "dash_or_map_makes_the_overlaps_with_the_programs_own_mapper_and_the_two_ways_agree"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "Agreement of polish with Racon's output",
        standard: Standard::Untested,
        against: "Nothing here: Racon was not run and none of its output was seen; only its README was read.",
        result: "No comparison was made. The defaults of -w, -q, -e, -m, -x and -g are those the README gives, and every other rule is this program's own (listed in docs/POLISH.md).",
        limits: "The bases, the windows polished, the trimming, the header tags and the speed may all differ from Racon's. Do not expect the same output; do not treat accuracy numbers from Racon's paper as this program's.",
        tests: &[],
    },
    Check {
        group: ALIGNMENT,
        analysis: "SQUINT in HelixLoom: the letters it gives back, its groups and its files",
        standard: Standard::Known,
        against: "Made-up sequences with what must hold written down: proteins with lower case, a stop, letters that are no amino acid and gaps; DNA of 34 bases with RNA and ambiguity codes; two made-up protein families with nothing in common; a sequence with no letters; command lines that name an input as an output.",
        result: "On the Alignment page every row holds its own letters as they came in, and all rows are one length; no column holds letters of both unrelated families, and the engine's name says there are 2 groups. The command refuses an output that is an input or another name of it, and two outputs in one file, before squint runs, also for archives that a manifest lists. More sequences or letters than the page is given are refused before work starts, as is a character of more than one byte (a non-breaking space), which would otherwise be cut in two by gaps; 12,000 alike sequences on the command line run through without filling the stack. Without --mode, squint's codon mode left out the last of 34 bases, and the command says which sequences changed; with --mode dna none did.",
        limits: "Small made-up cases only. The codon mode's changes are squint's own and are only reported, and only for a FASTA answer written with -o. Upstream's search, index, fingerprint and ancestor commands are run by upstream's tests alone.",
        tests: &[
            ("src/seq/squint/tests.rs", "every_row_holds_its_own_letters_as_they_were_and_all_rows_are_one_length"),
            ("src/seq/squint/tests.rs", "nucleotides_lose_no_base_at_the_end_and_rna_and_ambiguity_codes_stay"),
            ("src/seq/squint/tests.rs", "sequences_with_nothing_in_common_are_put_in_columns_of_their_own_and_it_is_said"),
            ("src/seq/squint/tests.rs", "a_sequence_with_no_letters_gets_a_row_of_gaps"),
            ("src/seq/squint/tests.rs", "the_command_writes_an_alignment_and_never_over_a_file_it_reads"),
            ("src/seq/squint/tests.rs", "the_command_says_which_sequences_squint_changed"),
            ("src/seq/squint/tests.rs", "a_nexus_name_with_a_blank_is_not_said_to_have_changed"),
            ("src/seq/squint/tests.rs", "the_files_a_manifest_lists_are_not_written_over"),
            ("src/seq/squint/tests.rs", "more_than_squint_can_hold_is_refused_before_it_starts"),
            ("src/seq/squint/tests.rs", "a_long_row_of_alike_sequences_does_not_end_the_program"),
            ("src/seq/squint/tests.rs", "a_character_of_more_than_one_byte_is_refused_not_cut_in_two"),
        ],
    },
    Check {
        group: ALIGNMENT,
        analysis: "How good SQUINT's alignments are",
        standard: Standard::Untested,
        against: "Nothing here: not compared with MAFFT, MUSCLE or a reference alignment, and the preprint's benchmarks were not run.",
        result: "Not measured.",
        limits: "What the preprint and the README of squint say about accuracy, speed and repaired frameshifts is theirs; none of it was checked here.",
        tests: &[],
    },
    Check {
        group: TREES,
        analysis: "Bayesian trees",
        standard: Standard::Known,
        against: "Two cases whose answer is known: with no data the sampler must give back its priors, and with clear data it must find the true split in every run.",
        result: "Both hold.",
        limits: "Not compared with MrBayes or BEAST on the same alignment; whether the chains have run long enough is judged only by the runs agreeing.",
        tests: &[
            (
                "src/seq/likelihood/bayes.rs",
                "with_no_data_the_sampler_returns_its_priors",
            ),
            (
                "src/seq/likelihood/bayes.rs",
                "the_sampler_finds_the_true_split_and_the_runs_agree",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Bootstrap support",
        standard: Standard::Known,
        against: "An alignment of four sequences with one clear split: the split must be supported in most of 40 resamples, and the same seed must give the same numbers.",
        result: "The split gets more than 60 %, and the numbers repeat.",
        limits: "A weak check of the numbers themselves: it asks for a support above 60 %, not for a value worked out another way. Not compared with another program's bootstrap of the same alignment.",
        tests: &[(
            "src/seq/tree.rs",
            "bootstrap_supports_a_clear_split_and_repeats_with_the_same_seed",
        )],
    },
    Check {
        group: TREES,
        analysis: "Trees on the GPUs (distances, likelihood)",
        standard: Standard::Independent,
        against: "The processor's own result for the same alignment and tree, on pools of one, two and three devices.",
        result: "The distances are the processor's to the last digit; the likelihood agrees to two parts in a million.",
        limits: "Run on the processor standing in for a card and on a Mac's GPU, never on a CUDA card. These tests are in the build with GPU support, which is the usual one. The same comparisons through PyTorch (the tests under src/accel/torch and src/seq/likelihood/torch) need a Python with PyTorch (HELIXLOOM_TORCH_PYTHON): without one they pass without checking, so they are not listed here.",
        tests: &[
            (
                "src/accel/distance/tests.rs",
                "the_gpu_distances_are_those_of_the_processor_to_the_last_digit",
            ),
            (
                "src/seq/likelihood/gpu/tests.rs",
                "a_tree_has_the_same_likelihood_on_the_cards_as_on_the_processor_for_every_model",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "PhyloCNN (epidemic parameters from a tree)",
        standard: Standard::Reference,
        against: "The authors' own encoder, their Keras layers with their trained weights, and their pipeline from tree to estimate, on the Zurich HIV tree.",
        result: "The encoding is theirs; every network's output agrees to one part in ten thousand, and the estimates within 0.3 %.",
        limits: "One tree. The trained weights are a local add-on that is not in the repository: on a computer without them these tests pass without checking. How well the networks estimate is the authors' claim and was not measured here.",
        tests: &[
            (
                "src/seq/phylocnn/tests.rs",
                "the_encoding_matches_the_authors_encoder",
            ),
            (
                "src/seq/phylocnn/tests.rs",
                "every_network_matches_keras_on_the_same_input",
            ),
            (
                "src/seq/phylocnn/tests.rs",
                "the_estimate_agrees_with_the_authors_pipeline_within_three_parts_in_a_thousand",
            ),
        ],
    },
    Check {
        group: TREES,
        analysis: "Tree tools (rooting, ladderizing, distances, Robinson-Foulds)",
        standard: Standard::Reference,
        against: "ETE 3 (ladderizing, the Robinson-Foulds distance, distances between tips) and DendroPy (midpoint rooting), on five random trees of ten tips.",
        result: "The same trees and the same distances.",
        limits: "Five small trees.",
        tests: &[
            ("src/seq/treetools.rs", "ladderizing_matches_ete"),
            ("src/seq/treetools.rs", "midpoint_rooting_matches_dendropy"),
            ("src/seq/treetools.rs", "patristic_distances_match_ete"),
            ("src/seq/treetools.rs", "robinson_foulds_matches_ete"),
        ],
    },
    Check {
        group: SPECIES,
        analysis: "Species tree from gene trees",
        standard: Standard::Reference,
        against: "ASTRAL 5.7.8, run on twelve simulated data sets of 6 to 80 species with polytomies and missing species: its scores of given trees, what it writes on each branch, and the best scores its searches found.",
        result: "Quartet scores are equal; branch lengths and quartet supports agree to 1e-9 and posterior probabilities to 1e-6, which is as close as ASTRAL's own are to the formula; the search reaches ASTRAL's score.",
        limits: "Simulated data of up to 80 species: no real data set and none of hundreds of species was compared. ASTRAL's exact search was compared on the six data sets that are small enough for it.",
        tests: &[
            (
                "src/seq/astral/golden_tests.rs",
                "scores_and_annotations_equal_astrals_on_every_species_tree_it_scored",
            ),
            (
                "src/seq/astral/golden_tests.rs",
                "the_exact_search_finds_the_optimum_that_astrals_exact_search_found",
            ),
            (
                "src/seq/astral/golden_tests.rs",
                "the_search_reaches_astrals_scores_with_and_without_the_extra_clusters",
            ),
        ],
    },
    Check {
        group: SPECIES,
        analysis: "Weighted species trees (by support and branch length)",
        standard: Standard::Independent,
        against: "The definition: the weight of every quartet, found by walking small random trees one quartet at a time; and with every weight at one, the plain score and tree.",
        result: "The fast counts are the sums of the quartets' weights; weights of one give the plain result.",
        limits: "Not compared with wastral (ASTER), and its weighted branch support is not built.",
        tests: &[
            (
                "src/seq/astral/wtests.rs",
                "the_fast_weighted_counts_are_the_weights_of_the_quartets_one_by_one",
            ),
            (
                "src/seq/astral/wtests.rs",
                "weights_of_one_give_the_tree_and_the_score_of_astral",
            ),
        ],
    },
    Check {
        group: SPECIES,
        analysis: "Gene families (duplications and losses)",
        standard: Standard::Independent,
        against: "The definition: the quartet classes of small random family trees, counted one at a time; and without duplications, the plain score and tree.",
        result: "The score is the number of classes a species tree agrees with; families without duplications give the plain result.",
        limits: "Not compared with ASTRAL-Pro, and there are no branch supports with families.",
        tests: &[
            (
                "src/seq/astral/ftests.rs",
                "the_score_of_a_species_tree_is_the_number_of_classes_it_agrees_with",
            ),
            (
                "src/seq/astral/ftests.rs",
                "without_duplications_the_families_give_astrals_score_and_tree",
            ),
            (
                "src/seq/astral/ftests.rs",
                "the_species_tree_is_found_from_families_that_have_duplications_and_losses",
            ),
        ],
    },
    Check {
        group: SPECIES,
        analysis: "Bootstrap of species trees, with the replicate trees and their consensus",
        standard: Standard::Known,
        against: "Genes whose answer is known (all alike must give full support; split 40 against 35, a support between none and full; the same seed the same numbers), and a greedy consensus made the plain way on random trees.",
        result: "Full support where the genes agree, a support between 20 % and 95 % where they are split, and the same consensus as the plain way.",
        limits: "The support of split genes is checked to lie in a range, not against a value worked out another way. Not compared with ASTRAL's own bootstrap over genes and sites, nor with its consensus.",
        tests: &[
            (
                "src/seq/astral/btests.rs",
                "genes_that_all_say_the_same_give_every_branch_full_support",
            ),
            (
                "src/seq/astral/btests.rs",
                "genes_that_are_split_give_a_support_between_none_and_full_that_is_the_same_for_the_same_seed",
            ),
            (
                "src/seq/astral/ctests.rs",
                "the_choice_is_the_same_as_the_plain_one_and_follows_the_rules_of_a_greedy_consensus_on_random_trees",
            ),
        ],
    },
    Check {
        group: SPECIES,
        analysis: "Polytomy test",
        standard: Standard::Known,
        against: "The chi-squared statistic and its tail worked by hand for given quartet frequencies (Sayyari and Mirarab 2018).",
        result: "The statistic and the p-value expected.",
        limits: "Not compared with ASTRAL's own test (its option -t 10) on the same trees.",
        tests: &[
            (
                "src/seq/astral/polytomy.rs",
                "the_statistic_and_its_tail_are_the_ones_of_a_chi_squared_on_two_degrees",
            ),
            (
                "tests/astral.rs",
                "the_polytomy_test_labels_each_branch_with_the_p_value_the_chi_squared_of_its_frequencies_gives",
            ),
        ],
    },
    Check {
        group: STRUCTURE,
        analysis: "Reading a structure (PDB)",
        standard: Standard::Known,
        against: "Ubiquitin (PDB 1UBQ): its residues, its chain, its sequence and the helices and strands the file lists.",
        result: "Read as the file says.",
        limits: "The first model and the first conformer only are read, and water is left out.",
        tests: &[
            (
                "src/seq/pdb/tests.rs",
                "ubiquitin_is_read_with_its_residues_chain_sequence_and_annotated_elements",
            ),
            (
                "src/seq/pdb/tests.rs",
                "only_the_first_model_and_the_first_conformer_are_read_and_water_is_left_out",
            ),
        ],
    },
    Check {
        group: STRUCTURE,
        analysis: "Secondary structure",
        standard: Standard::Reference,
        against: "PyDSSP 0.9.1 on ubiquitin (PDB 1UBQ), and the helices and strands the file itself lists.",
        result: "At most 2 of the 76 residues differ from PyDSSP.",
        limits: "One protein, and three states only: helix, strand and coil.",
        tests: &[
            (
                "src/seq/secstruct/tests.rs",
                "ubiquitin_comes_out_as_pydssp_has_it",
            ),
            (
                "src/seq/secstruct/tests.rs",
                "ubiquitin_matches_the_helices_and_strands_the_file_lists",
            ),
        ],
    },
    Check {
        group: STRUCTURE,
        analysis: "Interface between chains (buried surface, contacts, hydrogen bonds)",
        standard: Standard::Independent,
        against: "A separate implementation (its own reader, the same points and radii) on ubiquitin whole and cut in two; the exact areas of one atom and of two that meet; and a real antibody with its antigen (PDB 1VFB).",
        result: "Surface areas agree within 0.05 % and the buried area within 0.2 %; in 1VFB the interface falls on the antibody's CDRs and on the two stretches of lysozyme that are known for this complex.",
        limits: "Not compared with NACCESS, FreeSASA or PISA. A hydrogen bond is a candidate by distance, with no angle; an ion is given the radius of carbon; the area that the literature gives for 1VFB was not looked up.",
        tests: &[
            (
                "src/seq/interface/tests.rs",
                "the_total_surface_of_ubiquitin_is_what_an_independent_program_gives",
            ),
            (
                "src/seq/interface/tests.rs",
                "ubiquitin_cut_in_two_gives_the_interface_an_independent_program_finds",
            ),
            (
                "src/seq/interface/tests.rs",
                "two_atoms_that_meet_bury_the_cap_that_geometry_says",
            ),
            (
                "src/seq/interface/tests.rs",
                "an_antibody_and_its_antigen_from_the_pdb",
            ),
        ],
    },
    Check {
        group: STRUCTURE,
        analysis: "Structure prediction (a folding program)",
        standard: Standard::Untested,
        against: "Nothing here: a predicted structure is the folding program's own.",
        result: "HelixLoom shows the confidence the program reports and adds no check of its own.",
        limits: "No comparison of predicted with known structures has been run here. Treat a prediction as a hypothesis, the more so where the confidence is low.",
        tests: &[],
    },
    Check {
        group: STRUCTURE,
        analysis: "Folding with colabfold-cuda on the workstation (the adapter script)",
        standard: Standard::Untested,
        against: "Stand-ins for colabfold-cuda's `cf-ef2`, `cf-af2` and `cf-af3` that record the arguments they are given and write a known structure. The real programs are not here: they need an NVIDIA GPU and downloaded weights.",
        result: "The script hands the residues of the FASTA file (records as chains, capitals, nothing but letters) and the output path to the chosen program, adds `--search` only when the owner set it and the model takes one, takes the program's place so that stopping the job stops it, and refuses a missing folder, an unknown model, an unbuilt program and a sequence with anything but letters before running anything; through `--fold-command` the server gets the structure the program wrote.",
        limits: "Never run against colabfold-cuda: whether its options are as its README says on the version someone builds, whether a fold works, and how good it is, are not shown. HelixLoom contains none of colabfold-cuda's code or any weights, and does no reimplementation of AlphaFold or ESMFold. AlphaFold 3's terms are for non-commercial use and each model's weights keep their own licence.",
        tests: &[
            (
                "src/remote/run/tests/colabfold.rs",
                "the_server_folds_through_the_script_with_the_default_program_and_gets_its_structure",
            ),
            (
                "src/remote/run/tests/colabfold.rs",
                "the_model_the_search_and_the_weights_folder_are_the_owners_to_choose",
            ),
            (
                "src/remote/run/tests/colabfold.rs",
                "nothing_but_letters_and_chain_marks_ever_reaches_the_program",
            ),
            (
                "src/remote/run/tests/colabfold.rs",
                "the_program_takes_the_place_of_the_script_so_that_stopping_the_job_stops_it",
            ),
        ],
    },
    Check {
        group: MOTIFS,
        analysis: "Motif Finder (scan, discovery, comparison)",
        standard: Standard::Known,
        against: "Motifs planted in random sequences (a word with one base in ten changed, on either strand), and the p-value of a score against scoring every word of a short motif one by one.",
        result: "The planted motif is found where it was put, and the p-value is the share of words that score as much.",
        limits: "Never compared with MEME on real promoter sets, so it has no claim to MEME's accuracy. The MEME text it writes was read back by HelixLoom, not by FIMO or Tomtom. A big set is searched less thoroughly, to bound the time.",
        tests: &[
            (
                "src/seq/motif/tests.rs",
                "a_motif_planted_in_random_sequences_on_either_strand_is_found_where_it_was_put",
            ),
            (
                "src/seq/motif/tests.rs",
                "the_p_value_of_a_score_is_the_share_of_all_words_that_score_so_much_and_the_threshold_for_a_p_value_is_the_lowest_that_fits",
            ),
            (
                "tests/motif.rs",
                "a_planted_motif_comes_out_as_meme_text_and_a_table_of_the_places",
            ),
        ],
    },
    Check {
        group: MOTIFS,
        analysis: "Protein domains (HMMER, Pfam)",
        standard: Standard::Known,
        against: "In every run, tables made to the format in the HMMER 3.4 User's Guide. By hand, with HMMER 3.4 and Pfam 39.0 (November 2026): the protein of HMMER's own tutorial against its two tutorial families, compared with the table that hmmscan writes when it is run directly; and the four proteins of the structures that come with the program (ubiquitin, the two variable domains of an antibody, lysozyme) against the whole of Pfam.",
        result: "The ten domains of the tutorial protein with the places and scores hmmscan gives, and the seven of them that pass Pfam's own thresholds. The four proteins are found in the families they are known for (PF00240, PF07686 twice, PF00062), each over more than 85 % of its length; the search took about two seconds on the Mac it was run on.",
        limits: "The two runs with a real HMMER are left out of the usual run, because HMMER and Pfam are not in the repository: `HELIXLOOM_HMMER_TUTORIAL=<the tutorial folder of HMMER> cargo test --bin helixloom -- real_hmmer real_pfam --ignored` on a computer that has them (src/remote/domains/real.rs). Five proteins in all, none of them large. Pfam's clan rule is not built, so every family of a clan that matches is listed: in that run ubiquitin showed three that overlap, which no test asks for. The tests that run a stand-in script are compiled on Unix only, so they are not listed here.",
        tests: &[
            (
                "src/seq/hmmer/tests.rs",
                "the_domains_of_a_table_are_read_with_their_places_scores_and_descriptions",
            ),
            (
                "src/pipeline/domains/tests.rs",
                "a_cutoff_is_checked_and_a_pressed_database_has_its_four_files",
            ),
        ],
    },
    Check {
        group: PIPELINES,
        analysis: "Pipeline files (run, cache, export)",
        standard: Standard::Known,
        against: "A pipeline run as a job, twice: the second run must find the answers the first kept. The Snakemake and Nextflow files it exports are compared with the text expected.",
        result: "As expected. The Nextflow file was also run once by hand, on three loci, and gave the species tree that HelixLoom's own run gives.",
        limits: "The Snakefile has never been run or read by Snakemake, which is not on the computer it was built on.",
        tests: &[
            (
                "tests/remote.rs",
                "a_pipeline_file_runs_in_a_job_and_a_second_run_finds_the_answers_the_first_kept",
            ),
            (
                "src/pipeline/flow/export/tests.rs",
                "a_pipeline_of_other_programs_is_a_snakefile_that_calls_them_as_the_engine_does",
            ),
            (
                "src/pipeline/flow/export/tests.rs",
                "the_same_pipeline_is_a_nextflow_script",
            ),
        ],
    },
    Check {
        group: PIPELINES,
        analysis: "Jobs on the workstation",
        standard: Standard::Known,
        against: "A real server started for the test: a job runs in a process of its own, its result waits for the person, and results survive a restart.",
        result: "The result comes back and is kept until it is fetched, across a restart too. The function that computes a job there is the one that computes it here.",
        limits: "Tried on a Mac with the server on the same computer: never on Linux or Windows, and never with CUDA cards.",
        tests: &[
            (
                "tests/remote.rs",
                "a_job_runs_in_its_own_process_and_its_result_waits_for_the_person",
            ),
            (
                "tests/remote.rs",
                "results_and_waiting_jobs_survive_a_restart_of_the_server",
            ),
        ],
    },
    Check {
        group: PIPELINES,
        analysis: "MAFFT, IQ-TREE and the other programs HelixLoom runs",
        standard: Standard::Untested,
        against: "Nothing here: an alignment by MAFFT or a tree by IQ-TREE is that program's own answer.",
        result: "HelixLoom hands over the input and reads the output; `helixloom tools` says which version it found.",
        limits: "Their accuracy is theirs to state: read their papers. HelixLoom does not check again what they return.",
        tests: &[],
    },
];
