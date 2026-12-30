//! Joining neighbouring allelic alignments over the gap between them.
//!
//! A local alignment ends where one haplotype has a long stretch the other
//! lacks, so a transposon in one haplotype lies between two alignments, not
//! in one. Two alignments that follow each other on both haplotypes, on the
//! same strand and with nothing else kept between them, are joined if the
//! gap can be explained: the gap's bases are aligned inwards from both ends,
//! and what is left in the middle must be one insertion or deletion. If it
//! is not, a gap that is not too large is aligned in full, with any number
//! of insertions and deletions. No more than [`Options::untidy`] bases of
//! both haplotypes may stay unaligned with each other at one place.

use crate::call::is_acgt;
use crate::compare::{Fetch, revcomp};
use anyhow::{Context, Result};
use mmat::{Alignment, Cigar, Op, Span};
use mmft::Indexed;
use rayon::prelude::*;

/// An alignment kept as allelic.
#[derive(Clone, Debug)]
pub struct Allelic {
    /// the alignment, haplotype 1 its target
    pub aln: Alignment,
    /// the rank of its chain, best first, from 0
    pub chain: usize,
}

/// Which gaps [`join`] closes.
#[derive(Clone, Debug)]
pub struct Options {
    /// the longest gap joined, on either haplotype
    pub max_gap: u64,
    /// the most bases both haplotypes may have in the gap's middle
    pub untidy: usize,
}

impl Default for Options {
    fn default() -> Options {
        Options { max_gap: 100_000, untidy: 50 }
    }
}

/// Bases aligned at most inwards from each end of a gap, and how far off the
/// diagonal.
const REACH: usize = 2000;
const BAND: usize = 32;

/// The best alignment of prefixes of `t` and `q` (match 1, mismatch -2, gap
/// -3 a base): its columns, and after each the bases of both used and the
/// score.
fn extend(t: &[u8], q: &[u8]) -> (Vec<Op>, Vec<(usize, usize, i32)>) {
    let (n, m) = (t.len().min(REACH), q.len().min(REACH));
    let width = 2 * BAND + 1;
    let none = i32::MIN / 2;
    // the cell of row i, column j is at j + BAND - i
    let mut from = vec![0u8; (n + 1) * width];
    let mut prev = vec![none; width];
    let mut best = (0, 0, 0);
    for i in 0..=n {
        let mut row = vec![none; width];
        for w in 0..width {
            let Some(j) = (i + w).checked_sub(BAND).filter(|&j| j <= m) else { continue };
            if (i, j) == (0, 0) {
                row[w] = 0;
                continue;
            }
            let mut cell = (none, 0);
            if i > 0 && j > 0 {
                cell = (prev[w] + if t[i - 1] == q[j - 1] { 1 } else { -2 }, 1);
            }
            if i > 0 && w + 1 < width && prev[w + 1] - 3 > cell.0 {
                cell = (prev[w + 1] - 3, 2);
            }
            if j > 0 && w > 0 && row[w - 1] - 3 > cell.0 {
                cell = (row[w - 1] - 3, 3);
            }
            row[w] = cell.0;
            from[i * width + w] = cell.1;
            if cell.0 > best.0 {
                best = (cell.0, i, j);
            }
        }
        // far below the best: nothing more to find
        if row.iter().all(|&s| s < best.0 - 100) {
            break;
        }
        prev = row;
    }
    let (_, mut i, mut j) = best;
    let mut ops = Vec::new();
    while (i, j) != (0, 0) {
        let op = match from[i * width + j + BAND - i] {
            1 if t[i - 1] == q[j - 1] => Op::Match,
            1 => Op::Mismatch,
            2 => Op::Deletion,
            _ => Op::Insertion,
        };
        i -= usize::from(op != Op::Insertion);
        j -= usize::from(op != Op::Deletion);
        ops.push(op);
    }
    ops.reverse();
    let mut at = vec![(0, 0, 0)];
    for &op in &ops {
        let (i, j, s) = at[at.len() - 1];
        at.push(match op {
            Op::Match => (i + 1, j + 1, s + 1),
            Op::Mismatch => (i + 1, j + 1, s - 2),
            Op::Deletion => (i + 1, j, s - 3),
            Op::Insertion => (i, j + 1, s - 3),
        });
    }
    (ops, at)
}

/// Gaps of at most this many bases of one haplotype times bases of the other
/// are aligned in full if they are not one clean insertion or deletion.
const CELLS: usize = 4 << 20;
/// What a gap costs there, however long. Two unrelated stretches have a run
/// of this many matches by chance once in 4^16 places.
const OPEN: i32 = 16;

/// The best end-to-end alignment of `t` and `q`, with any number of gaps:
/// match 1, mismatch -2, a gap -16 whatever its length.
fn whole(t: &[u8], q: &[u8]) -> Cigar {
    let (n, m) = (t.len(), q.len());
    let none = i32::MIN / 2;
    // bits 0-1: how the cell's best is reached (0 diagonal, 1 deletion, 2
    // insertion); 4: the deletion goes on; 8: the insertion does
    let mut from = vec![0u8; (n + 1) * (m + 1)];
    let mut row: Vec<i32> = (0..=m).map(|j| if j == 0 { 0 } else { -OPEN }).collect();
    let mut del = vec![none; m + 1];
    (1..=m).for_each(|j| from[j] = 2 | if j > 1 { 8 } else { 0 });
    for i in 1..=n {
        let f = &mut from[i * (m + 1)..][..m + 1];
        let mut diagonal = row[0];
        row[0] = -OPEN;
        del[0] = -OPEN;
        f[0] = 1 | if i > 1 { 4 } else { 0 };
        let mut ins = none;
        for j in 1..=m {
            let mut how = 0;
            if del[j] >= row[j] - OPEN { how |= 4 } else { del[j] = row[j] - OPEN }
            if ins >= row[j - 1] - OPEN { how |= 8 } else { ins = row[j - 1] - OPEN }
            let mut best = diagonal + if t[i - 1] == q[j - 1] { 1 } else { -2 };
            if del[j] > best {
                (best, how) = (del[j], how | 1);
            }
            if ins > best {
                (best, how) = (ins, how & !1 | 2);
            }
            diagonal = std::mem::replace(&mut row[j], best);
            f[j] = how;
        }
    }
    let mut path = Cigar::new();
    let (mut i, mut j) = (n, m);
    while (i, j) != (0, 0) {
        let at = |i: usize, j: usize| from[i * (m + 1) + j];
        match at(i, j) & 3 {
            0 => {
                path.push(if t[i - 1] == q[j - 1] { Op::Match } else { Op::Mismatch }, 1);
                (i, j) = (i - 1, j - 1);
            }
            1 => loop {
                let on = at(i, j) & 4 != 0;
                path.push(Op::Deletion, 1);
                i -= 1;
                if !on || i == 0 {
                    break;
                }
            },
            _ => loop {
                let on = at(i, j) & 8 != 0;
                path.push(Op::Insertion, 1);
                j -= 1;
                if !on || j == 0 {
                    break;
                }
            },
        }
    }
    path.reverse();
    path
}

/// Whether the path has bases of both haplotypes side by side unaligned, more
/// than `untidy` of each.
fn unexplained(path: &Cigar, untidy: usize) -> bool {
    let (mut d, mut i) = (0, 0);
    path.iter().any(|(op, n)| {
        match op {
            Op::Deletion => d += n,
            Op::Insertion => i += n,
            _ => (d, i) = (0, 0),
        }
        d.min(i) > untidy as u64
    })
}

/// The path across a gap, `t` in haplotype 1 and `q` in haplotype 2, if it
/// can be explained.
pub fn across(t: &[u8], q: &[u8], untidy: usize) -> Option<Cigar> {
    let mut path = Cigar::new();
    if t.is_empty() || q.is_empty() {
        path.push(Op::Deletion, t.len() as u64);
        path.push(Op::Insertion, q.len() as u64);
        return Some(path);
    }
    let back = |s: &[u8]| s.iter().rev().take(REACH).copied().collect::<Vec<u8>>();
    let (left, l) = extend(t, q);
    let (right, r) = extend(&back(t), &back(q));
    // the best score of the right's first 0..=m columns, and where
    let mut top = vec![0; r.len()];
    for m in 1..r.len() {
        top[m] = if r[m].2 > r[top[m - 1]].2 { m } else { top[m - 1] };
    }
    let (mut m, mut best) = (r.len() - 1, None);
    for (k, a) in l.iter().enumerate() {
        while a.0 + r[m].0 > t.len() || a.1 + r[m].1 > q.len() {
            // (the left alone always fits, so this ends)
            m -= 1;
        }
        let s = a.2 + r[top[m]].2;
        if best.is_none_or(|(b, _, _)| s > b) {
            best = Some((s, k, top[m]));
        }
    }
    let (_, k, m) = best?;
    let (dt, dq) = (t.len() - l[k].0 - r[m].0, q.len() - l[k].1 - r[m].1);
    if dt.min(dq) > 0 && (t.len() + 1) * (q.len() + 1) <= CELLS {
        let w = whole(t, q);
        return (!unexplained(&w, untidy)).then_some(w);
    }
    if dt.min(dq) > untidy {
        return None;
    }
    left[..k].iter().for_each(|&op| path.push(op, 1));
    path.push(Op::Deletion, dt as u64);
    path.push(Op::Insertion, dq as u64);
    right[..m].iter().rev().for_each(|&op| path.push(op, 1));
    Some(path)
}

/// Joins neighbouring alignments of `kept`, which must be in order along
/// haplotype 1, on `pool`'s threads. The result is in the same order, and does
/// not depend on the number of threads.
///
/// # Errors
///
/// If a gap's bases cannot be read from the FASTA files.
pub fn join(kept: Vec<Allelic>, hap1: &Indexed, hap2: &Indexed, pool: &rayon::ThreadPool, opts: &Options) -> Result<Vec<Allelic>> {
    // each one's place along haplotype 2
    let mut order: Vec<usize> = (0..kept.len()).collect();
    order.sort_by_key(|&i| (kept[i].aln.query.seq, kept[i].aln.query.start));
    let mut rank = vec![0; kept.len()];
    order.iter().enumerate().for_each(|(r, &i)| rank[i] = r);

    let gap = |i: usize| -> Option<(Span, Span)> {
        let (a, b) = (&kept[i].aln, &kept.get(i + 1)?.aln);
        let next = if a.reverse { rank[i + 1] + 1 == rank[i] } else { rank[i] + 1 == rank[i + 1] };
        if !next || a.reverse != b.reverse || a.target.seq != b.target.seq || a.query.seq != b.query.seq {
            return None;
        }
        let (x, y) = if a.reverse { (b, a) } else { (a, b) };
        if a.target.end > b.target.start || x.query.end > y.query.start {
            return None;
        }
        let (t, q) = (Span::new(a.target.seq, a.target.end, b.target.start), Span::new(a.query.seq, x.query.end, y.query.start));
        (t.len().max(q.len()) <= opts.max_gap).then_some((t, q))
    };
    let paths: Vec<Option<Cigar>> = pool.install(|| {
        (0..kept.len())
            .into_par_iter()
            .map_init(
                || Fetch::new(hap1, hap2),
                |f, i| {
                    let Some((t, q)) = gap(i) else { return Ok(None) };
                    let f = f.as_mut().map_err(|e| anyhow::anyhow!("{e:#}"))?;
                    let (mut ts, mut qs) = (Vec::new(), Vec::new());
                    f.hap1.fetch(&hap1.fai.entries[t.seq], t.start, t.end, &mut ts).context("haplotype 1")?;
                    f.hap2.fetch(&hap2.fai.entries[q.seq], q.start, q.end, &mut qs).context("haplotype 2")?;
                    ts.make_ascii_uppercase();
                    qs.make_ascii_uppercase();
                    // the length of a run of Ns is not known
                    if !ts.iter().chain(&qs).all(|&b| is_acgt(b)) {
                        return Ok(None);
                    }
                    if kept[i].aln.reverse {
                        revcomp(&mut qs);
                    }
                    Ok(across(&ts, &qs, opts.untidy))
                },
            )
            .collect::<Result<_>>()
    })?;

    let mut out: Vec<Allelic> = Vec::with_capacity(kept.len());
    let mut run: Option<(Allelic, Cigar)> = None;
    for (a, path) in kept.into_iter().zip(paths) {
        let c = a.aln.path().context("an alignment has no path")?;
        let (first, mut cigar) = match run.take() {
            None => (a.clone(), c.clone()),
            Some((mut first, mut cigar)) => {
                c.iter().for_each(|(op, n)| cigar.push(op, n));
                first.chain = first.chain.min(a.chain);
                let (x, y) = (&mut first.aln, &a.aln);
                x.target.end = y.target.end;
                x.query.start = x.query.start.min(y.query.start);
                x.query.end = x.query.end.max(y.query.end);
                (first, cigar)
            }
        };
        match path {
            Some(p) => {
                p.iter().for_each(|(op, n)| cigar.push(op, n));
                run = Some((first, cigar));
            }
            None => {
                let x = &first.aln;
                out.push(Allelic { aln: Alignment::new(x.query, x.target, x.reverse, cigar)?, chain: first.chain });
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn path(t: &str, q: &str) -> Option<String> {
        across(t.as_bytes(), q.as_bytes(), 3).map(|c| c.to_string())
    }

    #[test]
    fn a_gap_is_one_insertion_and_its_flanks() {
        assert_eq!(path("", "ACGT").unwrap(), "4I");
        assert_eq!(path("ACGT", "").unwrap(), "4D");
        assert_eq!(path("", "").unwrap(), "");
        // flanks of 6 with a SNP between them, and 12 bases in the middle
        assert_eq!(path("ACGTTGCACCATG", "ACGTTGTTTTTTTTTTTTCACCATG").unwrap(), "6=12I7=");
        assert_eq!(path("ACGTTGTTTTTTTTTTTTCACCATG", "ACGTTGCACCATG").unwrap(), "6=12D7=");
        // two stretches with nothing in common are not explained
        assert_eq!(path("AAAAAAAAAAAA", "CCCCCCCCCCCCCCCCCCCC"), None);
        assert_eq!(path("AA", "CCCCCCCCCCCCCCCCCCCC").unwrap(), "18I2X");
    }

    #[test]
    fn two_insertions_near_each_other() {
        let (a, b, c) = ("ACGTTGCACCATGACCATTAGACA", "TTTTTTTTTTCTTTTTTTTTT", "GGGGGGGGGGAGGGGGGGG");
        assert_eq!(path(a, &format!("{b}{a}{c}")).unwrap(), "21I24=19I");
        assert_eq!(path(&format!("{b}{a}"), &format!("{a}{c}")).unwrap(), "21D24=19I");
    }

    #[test]
    fn every_path_covers_its_gap() {
        let mut x = 7u64;
        let mut rnd = |n: usize| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (x >> 33) as usize % n
        };
        for _ in 0..20_000 {
            let mut t: Vec<u8> = (0..rnd(60)).map(|_| b"ACGT"[rnd(4)]).collect();
            let mut q = t.clone();
            for _ in 0..rnd(4) {
                let at = rnd(q.len() + 1);
                let new: Vec<u8> = (0..rnd(50)).map(|_| b"AC"[rnd(2)]).collect();
                let cut = rnd(4).min(q.len() - at);
                q.splice(at..at + cut, new);
            }
            if rnd(2) == 0 {
                std::mem::swap(&mut t, &mut q);
            }
            if let Some(c) = across(&t, &q, 10) {
                assert_eq!((c.target_len(), c.query_len()), (t.len() as u64, q.len() as u64));
                let e = crate::call::edits(&[b"A", &t[..], b"A"].concat(), &[b"A", &q[..], b"A"].concat(), &format!("1={c}1=").parse().unwrap()).unwrap();
                assert_eq!(crate::call::apply(&[b"A", &t[..]].concat(), &[b"A", &q[..]].concat(), &e), [b"A", &q[..]].concat());
            }
        }
    }
}
