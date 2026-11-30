//! The paths of the string graph as contigs: a path goes on while there is one way on and no other way in; where the ways part or meet it
//! ends. A path that comes back to its beginning is a circle.

use super::graph::Graph;
use crate::seq::dna::revcom;
use crate::seq::variants::reads::Read;

#[derive(Clone, Debug, PartialEq)]
pub struct Contig {
    pub seq: Vec<u8>,
    pub circular: bool,
    /// The reads it is made of, those that lie inside them counted.
    pub reads: usize,
}

/// A read as the node has it.
pub fn oriented(reads: &[Read], v: usize) -> Vec<u8> {
    let seq = &reads[v / 2].seq;
    if v % 2 == 1 {
        revcom(seq)
    } else {
        seq.clone()
    }
}

/// The bases of a path: each node up to where the next begins, and in a line the last one whole.
fn bases(graph: &Graph, reads: &[Read], path: &[usize], circular: bool) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, &v) in path.iter().enumerate() {
        let seq = oriented(reads, v);
        let next = path
            .get(i + 1)
            .copied()
            .or_else(|| circular.then(|| path[0]));
        let ext = next.and_then(|w| graph.out(v).iter().find(|e| e.to == w).map(|e| e.ext));
        out.extend_from_slice(&seq[..ext.unwrap_or(seq.len()).min(seq.len())]);
    }
    out
}

/// The contigs of the graph, longest first. `inside` says which read each read lies inside, for those that count with it.
pub fn contigs(graph: &Graph, reads: &[Read], inside: &[Option<usize>]) -> Vec<Contig> {
    // how many reads each read stands for: itself and those inside it, however deep
    let mut stands = vec![0usize; reads.len()];
    for read in 0..reads.len() {
        let mut outer = read;
        // an order by length makes this end; the bound keeps a broken one from going round
        for _ in 0..reads.len() {
            match inside[outer] {
                Some(next) => outer = next,
                None => break,
            }
        }
        stands[outer] += 1;
    }
    let mut used = vec![false; reads.len()];
    let mut out = Vec::new();
    // first the paths that begin somewhere, then what is left, which goes round
    for begins in [true, false] {
        for v in 0..graph.nodes() {
            if used[v / 2] || graph.removed(v / 2) || inside[v / 2].is_some() {
                continue;
            }
            // one way in, from a node with one way out
            let continues = graph.indegree(v) == 1 && {
                let before = graph.out(v ^ 1)[0].to ^ 1;
                graph.out(before).len() == 1
            };
            if begins && continues {
                continue;
            }
            let mut path = vec![v];
            used[v / 2] = true;
            let mut circular = false;
            let mut at = v;
            while let [edge] = graph.out(at) {
                let next = edge.to;
                if graph.indegree(next) != 1 {
                    break;
                }
                if next == v {
                    circular = true;
                    break;
                }
                if used[next / 2] {
                    break;
                }
                used[next / 2] = true;
                path.push(next);
                at = next;
            }
            out.push(Contig {
                seq: bases(graph, reads, &path, circular),
                circular,
                reads: path.iter().map(|&v| stands[v / 2]).sum(),
            });
        }
    }
    out.sort_by_key(|c| std::cmp::Reverse(c.seq.len()));
    out
}

#[cfg(test)]
mod tests;
