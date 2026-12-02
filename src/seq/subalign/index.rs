//! The index of the reference (the paper's): every stretch of 16 bases that starts at every third base, two bits a base. A stretch that
//! occurs more often in the whole reference than allowed says too little about where a read lies and is left out.

/// The length of a subread, and the step at which the reference is indexed.
pub const K: usize = 16;
pub const STEP: usize = 3;

/// The number of the first `K` bases of `window`; none for a shorter window or a letter other than A, C, G and T.
pub fn encode(window: &[u8]) -> Option<u32> {
    window.get(..K)?.iter().try_fold(0u32, |number, &b| {
        let code = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => return None,
        };
        Some((number << 2) | code)
    })
}

/// Every stretch of `K` bases of `seq` with where it starts (rolled along, a letter other than A, C, G, T breaking it).
fn stretches(seq: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    let (mut number, mut run) = (0u32, 0usize);
    seq.iter().enumerate().filter_map(move |(at, &b)| {
        let code = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                run = 0;
                return None;
            }
        };
        number = (number << 2) | code;
        run += 1;
        (run >= K).then(|| (at + 1 - K, number))
    })
}

pub struct Index {
    targets: Vec<(String, Vec<u8>)>,
    /// Where each target begins in all of them put end to end.
    starts: Vec<usize>,
    /// The indexed stretches (number, place in the whole), in order.
    entries: Vec<(u32, u32)>,
}

impl Index {
    /// Index `targets` (name and bases); a stretch that occurs more than `most` times in them is left out. `Err` when there is no target,
    /// they are too long to number, or `most` is none.
    pub fn build(targets: Vec<(String, Vec<u8>)>, most: usize) -> Result<Index, String> {
        if targets.is_empty() {
            return Err("There is no reference sequence to align to.".into());
        }
        if most == 0 {
            return Err("-f must be at least 1.".into());
        }
        let mut names = std::collections::HashSet::new();
        for (name, seq) in &targets {
            if seq.is_empty() {
                return Err(format!("The reference sequence '{name}' has no bases."));
            }
            if !names.insert(name.as_str()) {
                return Err(format!(
                    "The reference sequence name '{name}' is used twice: SAM names each sequence once."
                ));
            }
        }
        let total: usize = targets.iter().map(|t| t.1.len()).sum();
        if total >= u32::MAX as usize {
            return Err(
                "The reference is longer than 4 billion bases, which the index cannot hold.".into(),
            );
        }
        let targets: Vec<(String, Vec<u8>)> = targets
            .into_iter()
            .map(|(name, mut seq)| {
                seq.make_ascii_uppercase();
                (name, seq)
            })
            .collect();
        // ponytail: every stretch of the reference is held while they are counted (4 bytes a base); a sketch would not need them
        let mut all: Vec<u32> = targets
            .iter()
            .flat_map(|t| stretches(&t.1).map(|s| s.1))
            .collect();
        all.sort_unstable();
        let often = |number: u32| {
            all.partition_point(|&x| x <= number) - all.partition_point(|&x| x < number)
        };
        let mut starts = Vec::with_capacity(targets.len());
        let mut entries = Vec::new();
        let mut start = 0;
        for (_, seq) in &targets {
            starts.push(start);
            entries.extend(
                stretches(seq)
                    .filter(|&(at, number)| at % STEP == 0 && often(number) <= most)
                    .map(|(at, number)| (number, (start + at) as u32)),
            );
            start += seq.len();
        }
        entries.sort_unstable();
        Ok(Index {
            targets,
            starts,
            entries,
        })
    }

    /// The places (in the whole) where the stretch of this number is indexed, in order.
    pub fn hits(&self, number: u32) -> impl Iterator<Item = usize> + '_ {
        let from = self.entries.partition_point(|e| e.0 < number);
        self.entries[from..]
            .iter()
            .take_while(move |e| e.0 == number)
            .map(|e| e.1 as usize)
    }

    /// The target of a place in the whole, and the place in it.
    pub fn locate(&self, place: usize) -> (usize, usize) {
        let target = self.starts.partition_point(|&s| s <= place) - 1;
        (target, place - self.starts[target])
    }

    pub fn sequence(&self, target: usize) -> &[u8] {
        &self.targets[target].1
    }

    pub fn name(&self, target: usize) -> &str {
        &self.targets[target].0
    }

    /// The name and length of each target.
    pub fn targets(&self) -> Vec<(String, usize)> {
        self.targets
            .iter()
            .map(|(name, seq)| (name.clone(), seq.len()))
            .collect()
    }
}

#[cfg(test)]
mod tests;
