use super::*;

fn strings(a: &[&str]) -> Vec<String> {
    a.iter().map(|s| s.to_string()).collect()
}

fn fields(text: &str, delimiter: char) -> Vec<Vec<String>> {
    rows(text, delimiter)
        .unwrap()
        .into_iter()
        .map(|(_, r)| r)
        .collect()
}

#[test]
fn quoted_fields_hold_delimiters_quotes_and_ends_of_lines() {
    let text = "\u{feff}a,\"b,c\",\"say \"\"x\"\"\",\"two\nlines\"\r\n\nd,,e,\"\"\r\n";
    assert_eq!(
        fields(text, ','),
        vec![
            strings(&["a", "b,c", "say \"x\"", "two\nlines"]),
            strings(&["d", "", "e", ""]),
        ]
    );
    // each row knows the line it starts on
    let lines: Vec<usize> = rows(text, ',').unwrap().iter().map(|r| r.0).collect();
    assert_eq!(lines, [1, 4]);
}

#[test]
fn other_delimiters_and_a_last_line_without_an_end_are_read() {
    assert_eq!(
        fields("a\tb,c\nd\te", '\t'),
        vec![strings(&["a", "b,c"]), strings(&["d", "e"])]
    );
    assert_eq!(fields("a;b;", ';'), vec![strings(&["a", "b", ""])]);
    assert!(fields("\n\r\n", ',').is_empty());
    // a quote inside a field that did not open with one is a letter of it
    assert_eq!(fields("5\" end,b\n", ','), vec![strings(&["5\" end", "b"])]);
}

#[test]
fn a_quote_that_is_never_closed_is_refused() {
    let err = rows("a,b\n\"c,d\ne", ',').unwrap_err();
    assert!(err.contains("line 2"), "{err}");
    // the line is that of the quote, not of the row it is in
    let err = rows("a,\"x\ny\",\"z", ',').unwrap_err();
    assert!(err.contains("line 2"), "{err}");
}

#[test]
fn a_carriage_return_alone_ends_a_line_and_one_in_quotes_stays() {
    let text = ",t\rs1,1\r\n\"two\rlines\",0\r";
    assert_eq!(
        fields(text, ','),
        vec![
            strings(&["", "t"]),
            strings(&["s1", "1"]),
            strings(&["two\rlines", "0"]),
        ]
    );
    let lines: Vec<usize> = rows(text, ',').unwrap().iter().map(|r| r.0).collect();
    assert_eq!(lines, [1, 2, 3]);
}

const ROARY: &str = "\
\"Gene\",\"Non-unique Gene name\",\"Annotation\",\"No. isolates\",\"No. sequences\",\"a\",\"b\",\"c\",\"d\",\"e\",\"f\",\"g\",\"h\",\"i\",\"s1\",\"s2\",\"s3\"
\"tetA\",\"group_1\",\"efflux pump, class A\",\"2\",\"2\",,,,,,,,,,\"s1_0001\",\"\",\"s3_0044\"
\"geneB\",\"\",\"hypothetical\",\"1\",\"1\",,,,,,,,,,\"0\",\"s2_1\\ts2_2\",\"-\"
";

#[test]
fn a_gene_table_of_roary_is_read_from_its_fifteenth_column() {
    let m = matrix(ROARY, ',', 15).unwrap();
    assert_eq!(m.isolates, strings(&["s1", "s2", "s3"]));
    assert_eq!(m.genes.len(), 2);
    let a = &m.genes[0];
    assert_eq!(
        (a.name.as_str(), a.other.as_str(), a.annotation.as_str()),
        ("tetA", "group_1", "efflux pump, class A")
    );
    assert_eq!(a.present, [true, false, true]);
    // spaces around a name are not part of it
    let spaced = matrix("Gene, x ,y \n g ,1,0\n", ',', 2).unwrap();
    assert_eq!(spaced.isolates, strings(&["x", "y"]));
    assert_eq!(spaced.genes[0].name, "g");
    // "0", "-" and nothing are absence, anything else presence
    assert_eq!(m.genes[1].present, [false, true, false]);
}

#[test]
fn the_first_column_of_isolates_can_be_any_and_the_names_before_it_are_optional() {
    let panaroo = "Gene,Non-unique Gene name,Annotation,x,y\ng1,n1,note,id,\n";
    let m = matrix(panaroo, ',', 4).unwrap();
    assert_eq!(m.isolates, strings(&["x", "y"]));
    assert_eq!(m.genes[0].annotation, "note");
    let rtab = "Gene\tx\ty\tz\ng1\t1\t0\t1\n";
    let m = matrix(rtab, '\t', 2).unwrap();
    assert_eq!(m.isolates, strings(&["x", "y", "z"]));
    assert_eq!(
        (m.genes[0].other.as_str(), m.genes[0].annotation.as_str()),
        ("", "")
    );
    assert_eq!(m.genes[0].present, [true, false, true]);
    // with isolates from the third column, the second is a name and there is no annotation
    let m = matrix("Gene,other,x,y\ng,o,1,\n", ',', 3).unwrap();
    assert_eq!(
        (m.genes[0].other.as_str(), m.genes[0].annotation.as_str()),
        ("o", "")
    );
}

#[test]
fn a_gene_table_that_does_not_fit_is_refused_with_the_reason() {
    let check = |text: &str, start: usize, needle: &str| {
        let err = matrix(text, ',', start).unwrap_err();
        assert!(err.contains(needle), "{start}: {err}");
    };
    check("", 15, "empty");
    check("Gene,x,y\ng,1\n", 2, "line 2");
    check("Gene,x,y\ng,1,0,1\n", 2, "line 2");
    check("Gene,x,y\ng,1,0\n", 15, "-s");
    check("Gene,x,y\ng,1,0\n", 3, "two isolates");
    check("Gene,x,y\ng,1,0\n", 1, "-s");
    check("Gene,x,x\ng,1,0\n", 2, "twice");
    check("Gene,x,\ng,1,0\n", 2, "name");
    check("Gene,x,y\n", 2, "no genes");
}

#[test]
fn a_trait_table_is_read_by_the_names_of_the_isolates() {
    let iso = strings(&["s1", "s2", "s3", "s4"]);
    let text = ",resistant,other\ns3,1,NA\ns1,0,.\n s2 , 1 ,-\n";
    let t = traits(text, ',', &iso).unwrap();
    assert_eq!(t.len(), 2);
    assert_eq!(t[0].name, "resistant");
    // s4 has no row: its values are missing
    assert_eq!(t[0].values, [Some(false), Some(true), Some(true), None]);
    assert_eq!(t[1].values, [None, None, None, None]);
}

#[test]
fn a_trait_table_that_does_not_fit_is_refused_with_the_reason() {
    let iso = strings(&["s1", "s2"]);
    let check = |text: &str, needles: &[&str]| {
        let err = traits(text, ',', &iso).unwrap_err();
        needles
            .iter()
            .for_each(|n| assert!(err.contains(n), "{n}: {err}"));
    };
    check("", &["empty"]);
    check(",t\n", &["no isolates"]);
    check("x\ns1\n", &["no traits"]);
    check(",t\ns1,1\nzz,0\n", &["zz", "gene table"]);
    check(",t\ns1,2\n", &["s1", "'t'", "2"]);
    check(",t\ns1,\n", &["s1", "NA"]);
    check(",t\ns1,1\ns1,0\n", &["s1", "twice"]);
    check(",t,t\ns1,1,0\n", &["'t'", "twice"]);
    check(",t,\ns1,1,0\n", &["name"]);
    check(",t\ns1,1,0\n", &["line 2"]);
}

#[test]
fn a_list_of_isolates_is_split_at_commas_and_ends_of_lines() {
    assert_eq!(
        isolate_list("\u{feff}s1, s2 ,\ns3\r\n,\n"),
        strings(&["s1", "s2", "s3"])
    );
    assert!(isolate_list(" \n").is_empty());
}

#[test]
fn keeping_some_isolates_keeps_their_genes_and_values_in_the_order_asked() {
    let m = matrix("Gene,x,y,z\ng,1,0,1\n", ',', 2).unwrap();
    let k = m.keep(&[2, 1]);
    assert_eq!(k.isolates, strings(&["z", "y"]));
    assert_eq!(k.genes[0].present, [true, false]);
    let t = Trait {
        name: "t".into(),
        values: vec![Some(true), None, Some(false)],
    };
    assert_eq!(t.keep(&[2, 1]).values, [Some(false), None]);
}
