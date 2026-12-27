//! A panel of normals: structural variants seen in people without the disease, as Severus takes them, comma-separated lines
//! `chr1,pos1,chr2,pos2,ci1,ci2,SVTYPE[,fraction]` (for `INS` the fourth number is the length). The file may be gzipped; lines that
//! start with `#` and lines of contigs that the alignments do not have are passed over.

use super::Event;
use crate::seq::gzip;
use std::collections::BTreeMap;

#[derive(Debug)]
struct Known {
    pos1: i64,
    pos2: i64,
    ci: i64,
}

/// By the contigs of the two ends, each list by the first place.
#[derive(Debug, Default)]
pub(super) struct Panel(BTreeMap<(u32, u32), Vec<Known>>);

fn number(text: &str) -> Result<i64, String> {
    let most = i64::from(i32::MAX);
    let value = text.trim().parse().ok();
    value
        .filter(|v| (-most..=most).contains(v))
        .ok_or_else(|| format!("{text:?} is not a whole number of a size that a place can have."))
}

impl Panel {
    fn add(&mut self, line: &str, names: &BTreeMap<&str, u32>) -> Result<(), String> {
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 7 {
            return Err(format!(
                "it has {} comma-separated values, not chr1,pos1,chr2,pos2,ci1,ci2,SVTYPE.",
                f.len()
            ));
        }
        let (Some(&a), Some(&b)) = (names.get(f[0]), names.get(f[2])) else {
            return Ok(());
        };
        let (pos1, mut pos2) = (number(f[1])?, number(f[3])?);
        if f[6].trim() == "INS" {
            pos2 += pos1;
        }
        let ci = number(f[4])?.max(number(f[5])?);
        let known = Known { pos1, pos2, ci };
        self.0.entry((a, b)).or_default().push(known);
        if a != b {
            let back = Known {
                pos1: pos2,
                pos2: pos1,
                ci,
            };
            self.0.entry((b, a)).or_default().push(back);
        }
        Ok(())
    }

    /// Is a variant of nearly these ends and this length in the panel?
    pub fn knows(&self, e: &Event) -> bool {
        let [a, b] = e.ends;
        let Some(list) = self.0.get(&(a.contig, b.contig)) else {
            return false;
        };
        let pos1 = i64::from(a.pos);
        let near = i64::from(e.spread[0]) + 2000;
        let from = list.partition_point(|k| k.pos1 < pos1 - near);
        let spread = i64::from(e.spread[0].max(e.spread[1]));
        let candidates = list[from..].iter().take_while(|k| k.pos1 <= pos1 + near);
        candidates.into_iter().any(|k| {
            let differs = match a.contig == b.contig {
                true => (k.pos2 - k.pos1 - i64::from(e.length())).abs(),
                false => (k.pos2 - i64::from(b.pos)).abs(),
            };
            let sum = (k.pos1 - pos1).abs() + differs;
            (differs <= 50 && sum <= 1000) || sum <= k.ci + spread + 250
        })
    }
}

pub(super) fn read(path: &str, targets: &[(String, usize)]) -> Result<Panel, String> {
    let text = gzip::read_to_string(path).map_err(|e| format!("Could not read {path}: {e}"))?;
    let names: BTreeMap<&str, u32> = targets.iter().map(|t| t.0.as_str()).zip(0..).collect();
    let mut panel = Panel::default();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        panel
            .add(line, &names)
            .map_err(|e| format!("{path}: line {}: {e}", i + 1))?;
    }
    panel
        .0
        .values_mut()
        .for_each(|l| l.sort_by_key(|k| (k.pos1, k.pos2)));
    Ok(panel)
}
