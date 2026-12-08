use super::*;

fn hit(contig: &str, start: usize, end: usize, strand: char) -> Hit {
    Hit {
        protein: "1at1_9_0:000001".into(),
        p_start: 0,
        p_end: 300,
        contig: contig.into(),
        start,
        end,
        strand,
        score: 812,
        identity: 0.9123,
        introns: 2,
        frameshifts: 1,
        mapped: 280,
        model_len: 400,
        translated_len: 299,
        exons: vec![(start, start + 100), (end - 200, end)],
    }
}

fn gene(id: &str, label: Label, hits: Vec<Hit>) -> Gene {
    Gene {
        id: id.into(),
        call: Call { label, hits },
    }
}

fn genes() -> Vec<Gene> {
    vec![
        gene("1at1", Label::Single, vec![hit("c1", 99, 900, '+')]),
        gene(
            "2at1",
            Label::Duplicated,
            vec![hit("c1", 0, 500, '-'), hit("c2", 10, 600, '+')],
        ),
        gene("3at1", Label::Interspaced, vec![hit("c3", 5, 300, '+')]),
        gene("4at1", Label::Missing, vec![]),
        gene(
            "5at1",
            Label::Retrocopy,
            vec![hit("c1", 0, 500, '+'), hit("c2", 0, 300, '+')],
        ),
    ]
}

#[test]
fn the_summary_says_the_lineage_and_the_counts() {
    let text = summary("fungi_odb12", Odb::Odb12, &genes(), false);
    assert!(text.starts_with("# helixloom compleasm "));
    assert!(text.contains("# The lineage dataset is: fungi_odb12 (Odb12, 5 genes)\n"));
    assert!(text.ends_with(
        "## lineage: fungi_odb12\nS:20.00%, 1\nD:40.00%, 2\nF:0.00%, 0\nI:20.00%, 1\nM:20.00%, 1\nN:5\n"
    ));
    assert!(summary("x", Odb::Odb10, &genes(), true).contains("D:20.00%, 1\nR:20.00%, 1\n"));
}

#[test]
fn the_full_table_has_a_line_for_each_copy_and_one_for_a_gene_that_is_missing() {
    let lines: Vec<String> = full_table(&genes()).lines().map(String::from).collect();
    assert!(lines[0].starts_with(
        "Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tIdentity\tFraction"
    ));
    assert_eq!(lines.len(), 1 + 1 + 2 + 1 + 1 + 2);
    assert_eq!(
        lines[1],
        "1at1\tSingle\tc1\t100\t900\t+\t812\t280\t0.912\t0.700\t1\t1at1_9_0:000001\t100_199_+|701_900_+"
    );
    assert_eq!(lines[2].split('\t').nth(5), Some("-"));
    assert_eq!(lines[5], "4at1\tMissing");
}

#[test]
fn the_busco_table_calls_a_single_gene_complete_and_an_interspaced_one_fragmented() {
    let text = busco_table("fungi_odb12", &genes());
    let rows: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows[0], "1at1\tComplete\tc1\t100\t900\t+\t812\t280");
    assert!(rows.contains(&"3at1\tFragmented\tc3\t6\t300\t+\t812\t280"));
    assert!(rows.contains(&"4at1\tMissing"));
    assert!(rows.iter().any(|r| r.starts_with("5at1\tRetrocopy")));
    assert!(text
        .contains("# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\n"));
}

#[test]
fn the_gff_has_an_mrna_and_a_cds_for_each_exon_and_numbers_the_copies() {
    let text = gff(&genes());
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines[0], "##gff-version 3");
    assert_eq!(
        lines[1],
        "c1\t.\tmRNA\t100\t900\t.\t+\t.\tID=1at1;Gene=1at1;Status=Single;"
    );
    assert_eq!(lines[2], "c1\t.\tCDS\t100\t199\t.\t+\t0\tParent=1at1;");
    assert_eq!(lines[3], "c1\t.\tCDS\t701\t900\t.\t+\t2\tParent=1at1;");
    assert!(text.contains("ID=2at1;") && text.contains("ID=2at1_2;Gene=2at1;Status=Duplicated;"));
    assert!(!text.contains("4at1"));
}

#[test]
fn the_phase_of_a_cds_counts_along_the_gene_the_other_way_on_the_reverse_strand() {
    // exons of 100 and 200 bases: along a '+' gene the second begins 2 bases short of a codon; along a '-' gene the 200 come first
    let plus = gff(&[gene("a", Label::Single, vec![hit("c", 0, 500, '+')])]);
    assert!(plus.contains("CDS\t1\t100\t.\t+\t0\t") && plus.contains("CDS\t301\t500\t.\t+\t2\t"));
    let minus = gff(&[gene("a", Label::Single, vec![hit("c", 0, 500, '-')])]);
    assert!(minus.contains("CDS\t301\t500\t.\t-\t0\t") && minus.contains("CDS\t1\t100\t.\t-\t1\t"));
    // the lines stay in the order of the contig
    assert!(minus.find("CDS\t1\t").unwrap() < minus.find("CDS\t301\t").unwrap());
}
