//! A record of a VCF file as Jasmine reads it: its columns, edited the same way for the merging and for what is written, and what is
//! worked out from them (type, strands, sequence, length, end).

use super::Settings;
use std::cmp::Ordering;

/// The largest position or length taken, either way: no chromosome comes near it, and no sum made here can overflow below it.
const MOST: i64 = 100_000_000_000;

/// A whole number of a record or a file, or what is wrong with it.
pub fn number(what: &str, text: &str) -> Result<i64, String> {
    text.parse::<i64>()
        .ok()
        .filter(|v| (-MOST..=MOST).contains(v))
        .ok_or_else(|| format!("{what} is not a whole number from -{MOST} to {MOST}: {text}"))
}

/// A number with a fraction of a record, such as the AVG_START of an earlier merge.
pub fn decimal(what: &str, text: &str) -> Result<f64, String> {
    text.parse::<f64>()
        .ok()
        .filter(|v| v.abs() <= MOST as f64)
        .ok_or_else(|| format!("{what} is not a number from -{MOST} to {MOST}: {text}"))
}

/// The name a chromosome is given.
fn name<'a>(s: &'a Settings, chromosome: &'a str) -> &'a str {
    s.names.get(chromosome).map_or(chromosome, String::as_str)
}

pub struct Entry {
    /// the columns of the line, at least eight
    pub cols: Vec<String>,
    pub pos: i64,
    /// the bracket notation of one end of a break (or SVTYPE=BND): a translocation whose other end ALT names
    pub breakend: bool,
    /// the type as the file had it, when `--normalize-type` has written another
    pub was: Option<String>,
}

impl Entry {
    pub fn parse(line: &str, s: &Settings) -> Result<Entry, String> {
        let cols: Vec<String> = line
            .trim_end_matches('\t')
            .split('\t')
            .map(str::to_string)
            .collect();
        if cols.len() < 8 {
            return Err(format!(
                "a record has at least 8 columns with tabs between them, this one has {}",
                cols.len()
            ));
        }
        let pos = number("POS", &cols[1])?;
        let mut e = Entry {
            cols,
            pos,
            breakend: false,
            was: None,
        };
        e.cols[0] = name(s, &e.cols[0]).to_string();
        let bracket = e.alt().contains(['[', ']']);
        if e.raw_kind() == "BND" || (bracket && e.filled("SVTYPE").is_none()) {
            e.breakend = true;
        } else if bracket {
            e.make_symbolic(s)?;
        }
        if s.normalize_type {
            e.normalize_type(s)?;
        }
        if let Some(v) = e.info("IN_SPECIFIC").map(str::to_string) {
            e.set_info("IS_SPECIFIC", &v);
        }
        if s.mark_specific {
            e.mark_specific(s)?;
        }
        Ok(e)
    }

    pub fn chrom(&self) -> &str {
        &self.cols[0]
    }

    fn alt(&self) -> &str {
        &self.cols[4]
    }

    /// The `key=value` pairs of INFO. Flags are not among them.
    fn pairs(&self) -> impl Iterator<Item = (&str, &str)> {
        self.cols[7].split(';').filter_map(|t| t.split_once('='))
    }

    pub fn info(&self, key: &str) -> Option<&str> {
        self.pairs().find(|(k, _)| *k == key).map(|(_, v)| v)
    }

    /// An INFO value that says something.
    pub fn filled(&self, key: &str) -> Option<&str> {
        self.info(key).filter(|v| !v.is_empty())
    }

    /// Replaces the value where the key stands, or puts the pair at the end.
    pub fn set_info(&mut self, key: &str, value: &str) {
        let pair = format!("{key}={value}");
        let info = &self.cols[7];
        if info.is_empty() || info == "." {
            self.cols[7] = pair;
            return;
        }
        let mut tokens: Vec<&str> = info.split(';').collect();
        let at = tokens
            .iter()
            .position(|t| t.split_once('=').is_some_and(|(k, _)| k == key));
        match at {
            Some(i) => tokens[i] = &pair,
            None => tokens.push(&pair),
        }
        self.cols[7] = tokens.join(";");
    }

    pub fn imprecise(&self) -> bool {
        self.cols[7].split(';').any(|t| t == "IMPRECISE")
    }

    pub fn make_precise(&mut self) {
        let tokens: Vec<&str> = self.cols[7]
            .split(';')
            .map(|t| if t == "IMPRECISE" { "PRECISE" } else { t })
            .collect();
        self.cols[7] = tokens.join(";");
    }

    /// SVTYPE, else the symbol of ALT, else what the lengths of REF and ALT say.
    pub fn raw_kind(&self) -> &str {
        if let Some(kind) = self.filled("SVTYPE") {
            return kind;
        }
        let alt = self.alt();
        if let Some(symbol) = alt.strip_prefix('<').and_then(|a| a.strip_suffix('>')) {
            return symbol;
        }
        if alt.contains(['[', ']']) {
            return "BND";
        }
        match self.cols[3].len().cmp(&alt.len()) {
            Ordering::Greater => "DEL",
            Ordering::Less => "INS",
            Ordering::Equal => "",
        }
    }

    /// The type as merging sees it: every breakend is a translocation.
    pub fn kind(&self) -> &str {
        if self.breakend {
            "TRA"
        } else {
            self.raw_kind()
        }
    }

    /// STRANDS, else for a breakend what the brackets of ALT are read as (Jasmine's reading, which is not that of the VCF standard;
    /// it only says which records are looked at together).
    pub fn strands(&self) -> &str {
        let said = self.info("STRANDS").unwrap_or("");
        if !said.is_empty() || !self.breakend {
            return said;
        }
        let alt = self.alt();
        if alt.starts_with('[') {
            "+-"
        } else if alt.starts_with(']') {
            "--"
        } else if alt.contains('[') {
            "++"
        } else if alt.contains(']') {
            "-+"
        } else {
            ""
        }
    }

    /// The other end that a bracket ALT names as `chromosome:position`; none for an ALT without brackets.
    fn mate(&self) -> Result<Option<(&str, i64)>, String> {
        let Some(inner) = self.alt().split(['[', ']']).nth(1) else {
            return Ok(None);
        };
        let (chromosome, pos) = inner
            .rsplit_once(':')
            .ok_or_else(|| format!("{inner} in ALT is not chromosome:position"))?;
        Ok(Some((chromosome, number("the position in ALT", pos)?)))
    }

    /// The chromosome of the other end of a translocation: CHR2, else what ALT names. A breakend that names none has its own.
    pub fn chr2<'a>(&'a self, s: &'a Settings) -> Result<&'a str, String> {
        if let Some(said) = self.info("CHR2") {
            return Ok(name(s, said));
        }
        Ok(match self.mate()? {
            Some((chromosome, _)) => name(s, chromosome),
            None if self.breakend => self.chrom(),
            None => "",
        })
    }

    /// Brackets on a record typed as something else are replaced by the symbol of the type. What they say of the other end is kept
    /// in INFO first, where nothing says it already.
    fn make_symbolic(&mut self, s: &Settings) -> Result<(), String> {
        let kind = self.raw_kind().to_string();
        let mate = self.mate()?.map(|(c, p)| (name(s, c).to_string(), p));
        if let Some((chromosome, pos)) = mate {
            if kind == "TRA" && self.info("CHR2").is_none() {
                self.set_info("CHR2", &chromosome);
            }
            if self.info("END").is_none() && (kind == "TRA" || chromosome == self.chrom()) {
                self.set_info("END", &pos.to_string());
            }
        }
        self.cols[3] = ".".into();
        self.cols[4] = format!("<{kind}>");
        Ok(())
    }

    /// The sequence that is put in or taken out, or "" when the record does not give it.
    pub fn seq(&self) -> &str {
        if let Some(seq) = self.info("SEQ") {
            return seq;
        }
        if let Some(seq) = self.info("CONSENSUS") {
            if seq.bytes().all(|b| b"ACGTNacgtn".contains(&b)) {
                return seq;
            }
        }
        let (mut reference, mut alt) = (self.cols[3].as_str(), self.alt());
        let mut kind = self.kind();
        if alt.starts_with('<') || kind == "BND" || kind == "TRA" {
            return "";
        }
        if kind == "DEL" {
            std::mem::swap(&mut reference, &mut alt);
            kind = "INS";
        }
        let missing = |x: &str| matches!(x, "." | "X" | "N");
        match (missing(reference), missing(alt)) {
            (true, true) => "",
            (true, false) => alt,
            (false, true) => reference,
            _ if kind == "INS" => without_shared_ends(reference, alt),
            _ => alt,
        }
    }

    /// SVLEN rounded, else what the sequence or the end says. A deletion is negative.
    pub fn length(&self) -> Result<i64, String> {
        let said = self.info("SVLEN");
        if self.breakend {
            return Ok(said.and_then(|v| number("SVLEN", v).ok()).unwrap_or(0));
        }
        if let Some(v) = said.filter(|v| v.parse::<f64>().is_ok()) {
            return Ok(decimal("SVLEN", v)?.round() as i64);
        }
        let (seq, kind) = (self.seq(), self.kind());
        if seq.is_empty() && matches!(kind, "DEL" | "DUP" | "INV") {
            let end = self
                .info("END")
                .ok_or_else(|| format!("a {kind} with no sequence needs SVLEN or END"))?;
            let span = number("END", end)? - self.pos;
            return Ok(if kind == "DEL" { -span } else { span });
        }
        let n = seq.len() as i64;
        Ok(if kind == "INS" { n } else { -n })
    }

    /// END, else the other end of a breakend, else the position for an insertion and the position plus the length for the rest.
    pub fn end(&self) -> Result<i64, String> {
        if let Some(v) = self.info("END") {
            return number("END", v);
        }
        if self.breakend {
            return Ok(self.mate()?.map_or(self.pos, |(_, p)| p));
        }
        if self.kind() == "INS" {
            return Ok(self.pos);
        }
        Ok(self.pos + self.length()?.abs())
    }

    /// One of INS, DEL, DUP, INV and TRA, or "" when none of them fits.
    pub fn normalized_type(&self, s: &Settings) -> Result<&'static str, String> {
        Ok(match self.kind() {
            "TRA" | "BND" => "TRA",
            "INS" => "INS",
            "DEL" => "DEL",
            "DUP" => "DUP",
            "INV" => "INV",
            _ if self
                .info("CHR2")
                .is_some_and(|c| name(s, c) != self.chrom()) =>
            {
                "TRA"
            }
            _ => match self.info("STRANDS") {
                Some("++" | "--") => "INV",
                Some("-+") => "DUP",
                Some("+-") => match self.length()?.signum() {
                    1 => "INS",
                    -1 => "DEL",
                    _ => "",
                },
                _ => "",
            },
        })
    }

    /// `--normalize-type`: SVTYPE (and a symbolic ALT) become one of the five. A record that is none of them is left as it is.
    fn normalize_type(&mut self, s: &Settings) -> Result<(), String> {
        if self.alt().contains(['[', ']']) {
            let chr2 = self.chr2(s)?.to_string();
            let (end, strands) = (self.end()?, self.strands().to_string());
            self.set_info("CHR2", &chr2);
            self.set_info("END", &end.to_string());
            self.set_info("STRANDS", &strands);
        }
        let kind = self.normalized_type(s)?;
        if !kind.is_empty() {
            self.was = Some(self.raw_kind().to_string());
            self.set_info("SVTYPE", kind);
            if self.alt().starts_with('<') {
                self.cols[4] = format!("<{kind}>");
            }
        }
        Ok(())
    }

    /// The reads that support the record: RE, else how many names RNAMES (or a key like it) lists.
    pub fn read_support(&self) -> Result<i64, String> {
        if let Some(v) = self.info("RE") {
            return number("RE", v);
        }
        let names = self.info("RNAMES").or_else(|| {
            self.pairs()
                .find(|(k, _)| k.to_ascii_uppercase().contains("RNAMES"))
                .map(|(_, v)| v)
        });
        Ok(names.map_or(0, |v| v.split(',').filter(|n| !n.is_empty()).count() as i64))
    }

    /// `--mark-specific`: IS_SPECIFIC=1 for a record with enough reads that is long enough.
    fn mark_specific(&mut self, s: &Settings) -> Result<(), String> {
        let (support, length, kind) = (self.read_support()?, self.length()?, self.kind());
        let long = kind == "TRA" || kind == "BND" || length.abs() >= s.spec_len || length == 0;
        let specific = support >= s.spec_reads && long;
        self.set_info("IS_SPECIFIC", if specific { "1" } else { "0" });
        Ok(())
    }

    /// The length and the end of a merged record made to agree with its type (as `normalized_type` gives it) and its alleles.
    pub fn fix_imprecision(&mut self, kind: &str) -> Result<(), String> {
        if kind != "TRA" && !self.alt().contains('<') && !self.seq().is_empty() {
            let length = self.alt().len() as i64 - self.cols[3].len() as i64;
            self.set_info("SVLEN", &length.to_string());
        }
        if kind == "INS" {
            self.set_info("END", &self.pos.to_string());
        } else if matches!(kind, "DEL" | "INV" | "DUP") {
            let end = self.pos + self.length()?.abs();
            self.set_info("END", &end.to_string());
        }
        Ok(())
    }
}

/// ALT without the letters it shares with the two ends of REF, when REF is shared whole; else ALT.
fn without_shared_ends<'a>(reference: &str, alt: &'a str) -> &'a str {
    let (r, a) = (reference.as_bytes(), alt.as_bytes());
    let (mut start, mut end) = (0, 0);
    while start + end < r.len() && start + end < a.len() {
        if r[start] == a[start] {
            start += 1;
        } else if r[r.len() - 1 - end] == a[a.len() - 1 - end] {
            end += 1;
        } else {
            break;
        }
    }
    if start + end == r.len() {
        // `get`, so that letters that are not one byte each cannot stop the program
        alt.get(start..alt.len() - end).unwrap_or(alt)
    } else {
        alt
    }
}
