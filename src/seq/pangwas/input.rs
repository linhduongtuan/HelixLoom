//! The tables that go in: genes by isolates (as Roary writes `gene_presence_absence.csv`), traits by isolates, and a list of isolates.

use std::collections::HashMap;

/// A gene (or any variant that an isolate has or has not): its names and which isolates have it.
#[derive(Clone, Debug, PartialEq)]
pub struct Gene {
    pub name: String,
    /// Roary's "Non-unique gene name" (empty where the table has no such column).
    pub other: String,
    pub annotation: String,
    /// For each isolate of the matrix.
    pub present: Vec<bool>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub isolates: Vec<String>,
    pub genes: Vec<Gene>,
}

/// A trait: for each isolate of the matrix, whether it has it; `None` where it was not measured.
#[derive(Clone, Debug, PartialEq)]
pub struct Trait {
    pub name: String,
    pub values: Vec<Option<bool>>,
}

impl Matrix {
    /// The matrix of some of the isolates, in the order asked.
    pub fn keep(&self, isolates: &[usize]) -> Matrix {
        Matrix {
            isolates: isolates.iter().map(|&i| self.isolates[i].clone()).collect(),
            genes: self
                .genes
                .iter()
                .map(|g| Gene {
                    present: isolates.iter().map(|&i| g.present[i]).collect(),
                    ..g.clone()
                })
                .collect(),
        }
    }
}

impl Trait {
    pub fn keep(&self, isolates: &[usize]) -> Trait {
        Trait {
            name: self.name.clone(),
            values: isolates.iter().map(|&i| self.values[i]).collect(),
        }
    }
}

type Row = (usize, Vec<String>);

/// The rows of a delimited text with the line each starts on; empty lines are left out. A field in double quotes holds the delimiter, ends of
/// lines and doubled quotes (RFC 4180). A line ends with a line feed, a carriage return or both.
pub fn rows(text: &str, delimiter: char) -> Result<Vec<Row>, String> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let (mut out, mut row, mut field) = (Vec::new(), Vec::new(), String::new());
    let (mut line, mut began, mut quoted, mut opened) = (1, 1, false, 1);
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        // a carriage return with no line feed after it ends a line too, as old Mac files do
        let c = match c {
            '\r' if !quoted && chars.peek() != Some(&'\n') => '\n',
            other => other,
        };
        line += usize::from(c == '\n');
        if quoted {
            if c != '"' {
                field.push(c);
            } else if chars.next_if_eq(&'"').is_some() {
                field.push('"');
            } else {
                quoted = false;
            }
        } else if c == '"' && field.is_empty() {
            (quoted, opened) = (true, line);
        } else if c == delimiter {
            row.push(std::mem::take(&mut field));
        } else if c == '\n' {
            row.push(std::mem::take(&mut field));
            // a line with nothing on it is not a row
            if row.len() > 1 || !row[0].is_empty() {
                out.push((began, std::mem::take(&mut row)));
            }
            row.clear();
            began = line;
        } else if c != '\r' {
            field.push(c);
        }
    }
    if quoted {
        return Err(format!(
            "The quote opened on line {opened} is never closed."
        ));
    }
    if !row.is_empty() || !field.is_empty() {
        row.push(field);
        out.push((began, row));
    }
    Ok(out)
}

/// The names trimmed, each checked to be there and to be named once.
fn names(of: &str, cells: &[String]) -> Result<Vec<String>, String> {
    let mut seen = HashMap::new();
    cells
        .iter()
        .map(|c| {
            let name = c.trim().to_string();
            if name.is_empty() {
                return Err(format!("One {of} has no name."));
            }
            if seen.insert(name.clone(), ()).is_some() {
                return Err(format!("The {of} '{name}' is named twice."));
            }
            Ok(name)
        })
        .collect()
}

fn check_width(row: &Row, width: usize) -> Result<(), String> {
    if row.1.len() == width {
        Ok(())
    } else {
        Err(format!(
            "The row on line {} has {} fields, not {width} as the first line has.",
            row.0,
            row.1.len()
        ))
    }
}

/// Genes by isolates. `start` is the first column that holds an isolate, from 1: 15 for Roary, 4 for Panaroo, 2 for an `Rtab` file. The first
/// column names the gene; the second and third, when they come before the isolates, are the other name and the annotation. An isolate lacks a
/// gene where its cell is empty, "0" or "-".
pub fn matrix(text: &str, delimiter: char, start: usize) -> Result<Matrix, String> {
    let rows = rows(text, delimiter)?;
    let (head, body) = rows.split_first().ok_or("The gene table is empty.")?;
    let width = head.1.len();
    if start < 2 || start > width {
        return Err(format!(
            "The isolates cannot start at column {start} of a gene table of {width} columns: give the first column that names an isolate \
             with -s (at least 2)."
        ));
    }
    let isolates = names("isolate", &head.1[start - 1..])?;
    if isolates.len() < 2 {
        return Err("The gene table needs at least two isolates.".into());
    }
    let genes = body
        .iter()
        .map(|row| {
            check_width(row, width)?;
            let before = |column: usize| {
                let cell = (column < start - 1).then(|| row.1[column].trim().to_string());
                cell.unwrap_or_default()
            };
            Ok(Gene {
                name: row.1[0].trim().to_string(),
                other: before(1),
                annotation: before(2),
                present: row.1[start - 1..]
                    .iter()
                    .map(|c| !matches!(c.trim(), "" | "0" | "-"))
                    .collect(),
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    if genes.is_empty() {
        return Err("The gene table has no genes.".into());
    }
    Ok(Matrix { isolates, genes })
}

/// Traits (columns) by isolates (rows), the values 1 and 0, and "NA", "." or "-" where one was not measured. The values come in the order of
/// `isolates`; an isolate with no row has no values.
pub fn traits(text: &str, delimiter: char, isolates: &[String]) -> Result<Vec<Trait>, String> {
    let rows = rows(text, delimiter)?;
    let (head, body) = rows.split_first().ok_or("The trait table is empty.")?;
    let width = head.1.len();
    if width < 2 {
        return Err("The trait table has no traits: the first line names them, after one cell for the isolates' column.".into());
    }
    if body.is_empty() {
        return Err("The trait table has no isolates.".into());
    }
    let mut found: Vec<Trait> = names("trait", &head.1[1..])?
        .into_iter()
        .map(|name| Trait {
            name,
            values: vec![None; isolates.len()],
        })
        .collect();
    let place: HashMap<&str, usize> = isolates
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    let mut seen = vec![false; isolates.len()];
    for row in body {
        check_width(row, width)?;
        let isolate = row.1[0].trim();
        let &i = place.get(isolate).ok_or_else(|| {
            format!("The isolate '{isolate}' of the trait table is not in the gene table.")
        })?;
        if std::mem::replace(&mut seen[i], true) {
            return Err(format!(
                "The isolate '{isolate}' is in the trait table twice."
            ));
        }
        for (t, cell) in found.iter_mut().zip(&row.1[1..]) {
            t.values[i] = match cell.trim() {
                "1" => Some(true),
                "0" => Some(false),
                "NA" | "." | "-" => None,
                other => {
                    return Err(format!(
                        "The value of the trait '{}' for '{isolate}' is '{other}': use 1, 0, or NA where it was not measured.",
                        t.name
                    ))
                }
            };
        }
    }
    Ok(found)
}

/// The names in a list of isolates, separated by commas or ends of lines.
pub fn isolate_list(text: &str) -> Vec<String> {
    text.trim_start_matches('\u{feff}')
        .split([',', '\n', '\r'])
        .map(str::trim)
        .filter(|n| !n.is_empty())
        .map(String::from)
        .collect()
}

#[cfg(test)]
mod tests;
