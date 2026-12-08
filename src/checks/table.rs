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
        limits: "The model is this program's own (the paper's formulas could not be read); one copy of the sequence only; base alignment quality is not done and the errors of reads are taken as independent, so qualities are too sure at high depth; insertions are found by the exact bases that reads write; neither samtools nor bcftools was run and nothing was run on real reads (the simulated errors are at random places, which real nanopore errors are not); no BAM, no genotype likelihoods, no pipeline step yet.",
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
        result: "With reads without errors the scaffold comes back as the genome it was cut from. In a sweep on 5 December 2026 (not in the suite) all 20 gaps of 500 to 1,500 bases were closed at 5, 10 and 20 times depth; without correction the filled bases were about 97, 92 and 87 % identical to the truth with about 3, 9 and 15 % errors in the reads.",
        limits: "Never run on real data and never compared with TGS-GapCloser (GPL: only its paper and README were read; which alignments make a candidate, the rule for a fill that shortens a gap, --max_nread and --g_check are this program's own). Random sequences have no repeats, and gaps are mostly repeats: nothing here says what happens at one. No polishing; correction is off unless asked.",
        tests: &[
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
        analysis: "Pipeline steps for reads, mapping, checking and gap closing",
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
                "a_folder_gives_each_input_the_file_of_its_own_name",
            ),
            (
                "src/pipeline/seqsteps/tests.rs",
                "an_answer_is_kept_until_the_reference_file_changes",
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
        limits: "featureCounts was not run, so no count has been compared with it; written from its users' guide and paper (Subread is under the GPL; none of its source was read). Pairs are not counted as fragments (they are refused unless each read is asked to be counted), no BAM, no junction counts, no read shifting or extension; never run on real data.",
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
        against: "The likelihood of a small tree worked out separately, in Python, by a sum over every state of its inner nodes (the number is kept in the test); and trees whose answer is known: the search must find the true split, and put right a tree that is one swap off.",
        result: "The likelihood agrees with the separate sum to 1e-8; the known trees are found.",
        limits: "Neither the likelihoods nor the trees were compared with IQ-TREE, RAxML or PhyML on the same alignment. Four DNA models (JC69, K80, F81, HKY85) with no rate variation between sites, and a search that takes the first swap that helps, so it can stop at a tree that is not the best.",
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
