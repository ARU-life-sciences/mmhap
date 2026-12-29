//! How the two haplotypes lie against each other: which sequences pair up,
//! where one is turned round or joined to another, and the long stretches
//! where they are the same.

use crate::compare::Block;
use mmft::Indexed;
use std::collections::BTreeMap;

/// What two sequences have aligned with each other.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Shared {
    /// bases of haplotype 1's and of haplotype 2's
    pub hap1: u64,
    pub hap2: u64,
    /// haplotype 1's on the same strand
    pub forward: u64,
}

impl Shared {
    pub fn reverse(&self) -> bool {
        self.forward * 2 < self.hap1
    }
}

/// The sequences that pair up: each is the other's best, by aligned bases.
#[derive(Clone, Debug, Default)]
pub struct Pairs {
    pub shared: BTreeMap<(usize, usize), Shared>,
    /// for each sequence of haplotype 1, the one of haplotype 2 it has most
    /// aligned with; and the other way round
    pub best1: Vec<Option<usize>>,
    pub best2: Vec<Option<usize>>,
}

impl Pairs {
    pub fn new(blocks: &[Block], n1: usize, n2: usize) -> Pairs {
        let mut p = Pairs { shared: BTreeMap::new(), best1: vec![None; n1], best2: vec![None; n2] };
        for b in blocks {
            let s = p.shared.entry((b.target.seq, b.query.seq)).or_default();
            s.hap1 += b.target.len();
            s.hap2 += b.query.len();
            s.forward += if b.reverse { 0 } else { b.target.len() };
        }
        for (&(a, b), s) in &p.shared {
            if p.best1[a].is_none_or(|x| p.shared[&(a, x)].hap1 < s.hap1) {
                p.best1[a] = Some(b);
            }
            if p.best2[b].is_none_or(|x| p.shared[&(x, b)].hap2 < s.hap2) {
                p.best2[b] = Some(a);
            }
        }
        p
    }

    /// Haplotype 2's partner of sequence `a` of haplotype 1.
    pub fn of1(&self, a: usize) -> Option<usize> {
        self.best1[a].filter(|&b| self.best2[b] == Some(a))
    }

    /// Haplotype 1's partner of sequence `b` of haplotype 2.
    pub fn of2(&self, b: usize) -> Option<usize> {
        self.best2[b].filter(|&a| self.best1[a] == Some(b))
    }

    /// `pairs.tsv`, without its provenance line.
    pub fn table(&self, hap1: &Indexed, hap2: &Indexed) -> String {
        let mut o = String::from("kind\tsequence\tlength\th2_sequence\th2_length\taligned\th2_aligned\taligned_fraction\th2_aligned_fraction\tstrand\tsame_strand_fraction\n");
        let mut row = |kind: &str, a: Option<usize>, b: Option<usize>| {
            let of = |f: &Indexed, i: Option<usize>| match i {
                Some(i) => (String::from_utf8_lossy(&f.fai.entries[i].name).into_owned(), f.fai.entries[i].len.to_string(), f.fai.entries[i].len),
                None => ("NA".into(), "NA".into(), 0),
            };
            let ((n1, l1, len1), (n2, l2, len2)) = (of(hap1, a), of(hap2, b));
            let s = a.zip(b).and_then(|k| self.shared.get(&k)).copied();
            let frac = |x: u64, n: u64| if n == 0 { "NA".into() } else { format!("{:.4}", x as f64 / n as f64) };
            let f = s.unwrap_or_default();
            let strand = s.map_or("NA", |s| if s.reverse() { "-" } else { "+" });
            o += &format!(
                "{kind}\t{n1}\t{l1}\t{n2}\t{l2}\t{}\t{}\t{}\t{}\t{strand}\t{}\n",
                f.hap1,
                f.hap2,
                frac(f.hap1, len1),
                frac(f.hap2, len2),
                frac(f.forward, f.hap1)
            );
        };
        for a in 0..self.best1.len() {
            match self.of1(a) {
                Some(b) => row("pair", Some(a), Some(b)),
                None => row("hap1_only", Some(a), self.best1[a]),
            }
        }
        for b in (0..self.best2.len()).filter(|&b| self.of2(b).is_none()) {
            row("hap2_only", self.best2[b], Some(b));
        }
        o
    }
}

/// A rearrangement between blocks.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Event {
    /// haplotype 1's `start..end` is turned round in haplotype 2, where it is
    /// `h2.1..h2.2` of sequence `h2.0`
    Inversion { seq: usize, start: u64, end: u64, h2: (usize, u64, u64) },
    /// two places of haplotype 1 that haplotype 2 joins
    Join { a: End, b: End, h2: (usize, u64) },
}

/// One side of a join: haplotype 1's base `pos` (from 0), the last before the
/// break; the sequence kept runs left of it, or right.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct End {
    pub seq: usize,
    pub pos: u64,
    pub left: bool,
}

/// The shortest inversion, in aligned bases, and the shortest stretch of
/// another chromosome that counts as moved.
pub const MIN_INVERSION: u64 = 1000;
pub const MIN_MOVED: u64 = 20_000;

/// Inversions within pairs of sequences, and joins of two sequences of
/// haplotype 1 that both have a partner. `blocks` are in order along
/// haplotype 1.
pub fn events(blocks: &[Block], pairs: &Pairs) -> Vec<Event> {
    let mut out = Vec::new();
    for on in blocks.chunk_by(|a, b| a.target.seq == b.target.seq) {
        let a = on[0].target.seq;
        let Some(b) = pairs.of1(a) else { continue };
        let main = pairs.shared[&(a, b)].reverse();
        let on: Vec<&Block> = on.iter().filter(|x| x.query.seq == b && x.target.len() >= MIN_INVERSION).collect();
        let runs: Vec<&[&Block]> = on.chunk_by(|x, y| x.reverse == y.reverse).collect();
        for w in runs.windows(3) {
            let (before, run, after) = (w[0][w[0].len() - 1], w[1], w[2][0]);
            if run[0].reverse == main {
                continue;
            }
            let (s, e) = (run.iter().map(|x| x.query.start).min().unwrap_or(0), run.iter().map(|x| x.query.end).max().unwrap_or(0));
            let (lo, hi) = if main { (after, before) } else { (before, after) };
            if lo.query.end <= s && e <= hi.query.start {
                out.push(Event::Inversion { seq: a, start: run[0].target.start, end: run[run.len() - 1].target.end, h2: (b, s, e) });
            }
        }
    }
    // along haplotype 2: runs on one sequence of haplotype 1, short ones left out
    let mut by2: Vec<&Block> = blocks.iter().filter(|b| pairs.of1(b.target.seq).is_some() && pairs.of2(b.query.seq).is_some()).collect();
    by2.sort_by_key(|b| (b.query.seq, b.query.start));
    for on in by2.chunk_by(|a, b| a.query.seq == b.query.seq) {
        let long = on.chunk_by(|a, b| a.target.seq == b.target.seq).filter(|r| r.iter().map(|b| b.target.len()).sum::<u64>() >= MIN_MOVED);
        let mut last: Option<&Block> = None;
        for r in long {
            let (x, y) = (last.replace(r[r.len() - 1]), r[0]);
            let Some(x) = x.filter(|x| x.target.seq != y.target.seq) else { continue };
            // haplotype 2 reads x to its end, then y from its start
            let a = End { seq: x.target.seq, pos: if x.reverse { x.target.start } else { x.target.end - 1 }, left: !x.reverse };
            let b = End { seq: y.target.seq, pos: if y.reverse { y.target.end - 1 } else { y.target.start }, left: y.reverse };
            out.push(Event::Join { a, b, h2: (y.query.seq, y.query.start) });
        }
    }
    out
}

/// The VCF ALT of the record at `here` for a join with `there`, whose
/// sequence is `name`; `base` is the reference base at `here`.
pub fn breakend(here: End, there: End, name: &str, base: u8) -> String {
    let (base, at) = (base as char, there.pos + 1);
    let b = if there.left { ']' } else { '[' };
    if here.left { format!("{base}{b}{name}:{at}{b}") } else { format!("{b}{name}:{at}{b}{base}") }
}

/// Settings of [`tracts`].
#[derive(Clone, Debug)]
pub struct TractOptions {
    /// the shortest tract
    pub min_len: u64,
    /// one difference is allowed in this many bases
    pub per_difference: u64,
}

impl Default for TractOptions {
    fn default() -> TractOptions {
        TractOptions { min_len: 1_000_000, per_difference: 50_000 }
    }
}

/// A stretch of haplotype 1 that haplotype 2 has the same.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tract {
    pub seq: usize,
    pub start: u64,
    pub end: u64,
    pub query: usize,
    /// SNPs, complex variants and long indels in it
    pub differences: u64,
    /// its bases not aligned, or not in haplotype 2
    pub missing: u64,
}

/// A difference along haplotype 1: its place, the bases it takes there, and
/// the bases that count against a tract besides the difference itself.
#[derive(Clone, Copy, Debug)]
pub struct Mark {
    pub at: u64,
    pub len: u64,
    pub cost: u64,
}

/// The identical tracts of one sequence. Each base the same scores 1, and
/// each mark costs [`TractOptions::per_difference`] and its own cost; a tract
/// is a stretch whose score never falls more than three differences under
/// its highest, cut where that was.
fn scan(marks: &[Mark], (start, end): (u64, u64), opts: &TractOptions, mut found: impl FnMut(u64, u64, &[Mark])) {
    let per = opts.per_difference as i64;
    let (mut i, mut s) = (0, start);
    loop {
        let first = i;
        let (mut score, mut at) = (0i64, s);
        // the highest score, the place, and the marks before it
        let mut best = (0i64, s, i);
        let mut j = i;
        loop {
            let to = marks.get(j).map_or(end, |m| m.at);
            score += to.saturating_sub(at) as i64;
            if score > best.0 {
                best = (score, to, j);
            }
            let Some(m) = marks.get(j) else { break };
            score -= per + m.cost as i64;
            at = m.at + m.len;
            j += 1;
            if score <= 0 || score < best.0 - 3 * per {
                break;
            }
        }
        if best.1 - s >= opts.min_len {
            found(s, best.1, &marks[first..best.2]);
        }
        // go on after the mark the tract ended at
        i = best.2 + 1;
        match marks.get(best.2) {
            Some(m) => s = (m.at + m.len).max(s),
            None => break,
        }
    }
}

/// The identical tracts of the genome. `marks` are each block's; blocks are
/// in order along haplotype 1, and a tract goes on from one to the next if
/// both are with the same sequence of haplotype 2.
pub fn tracts(blocks: &[Block], marks: &[Vec<Mark>], opts: &TractOptions) -> Vec<Tract> {
    let mut out = Vec::new();
    let mut i = 0;
    for run in blocks.chunk_by(|a, b| (a.target.seq, a.query.seq) == (b.target.seq, b.query.seq)) {
        let mut all = Vec::new();
        for (k, b) in run.iter().enumerate() {
            if let Some(p) = k.checked_sub(1).map(|k| &run[k]) {
                // what neither aligned: the longer of the two sides
                let t = b.target.start.saturating_sub(p.target.end);
                let q = if p.query.end <= b.query.start { b.query.start - p.query.end } else { p.query.start.saturating_sub(b.query.end) };
                all.push(Mark { at: p.target.end, len: t, cost: t.max(q) });
            }
            all.extend(&marks[i + k]);
        }
        i += run.len();
        let (seq, query) = (run[0].target.seq, run[0].query.seq);
        let span = (run[0].target.start, run[run.len() - 1].target.end);
        scan(&all, span, opts, |start, end, m| {
            let missing = m.iter().map(|m| if m.len > 1 { m.len } else { 0 }).sum();
            out.push(Tract { seq, start, end, query, differences: m.len() as u64, missing });
        });
    }
    out
}

/// `tracts.bed`, without its provenance line.
pub fn tracts_table(tracts: &[Tract], hap1: &Indexed, hap2: &Indexed) -> String {
    let mut o = String::from("#sequence\tstart\tend\th2_sequence\tdifferences\tmissing\n");
    let name = |f: &Indexed, i: usize| String::from_utf8_lossy(&f.fai.entries[i].name).into_owned();
    for t in tracts {
        o += &format!("{}\t{}\t{}\t{}\t{}\t{}\n", name(hap1, t.seq), t.start, t.end, name(hap2, t.query), t.differences, t.missing);
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;
    use mmat::Span;

    fn block(t: (usize, u64, u64), q: (usize, u64, u64), reverse: bool) -> Block {
        Block { id: 0, target: Span::new(t.0, t.1, t.2), query: Span::new(q.0, q.1, q.2), reverse, chain: 1, n: Default::default() }
    }

    fn found(blocks: &[Block]) -> Vec<Event> {
        events(blocks, &Pairs::new(blocks, 3, 3))
    }

    #[test]
    fn an_inversion_lies_between_its_flanks() {
        let k = 1000;
        let b = [block((0, 0, 50 * k), (0, 0, 50 * k), false), block((0, 50 * k, 60 * k), (0, 50 * k, 60 * k), true), block((0, 60 * k, 90 * k), (0, 60 * k, 90 * k), false)];
        let inv = Event::Inversion { seq: 0, start: 50 * k, end: 60 * k, h2: (0, 50 * k, 60 * k) };
        assert_eq!(found(&b), [inv.clone()]);
        // haplotype 2 the other way round
        let turned: Vec<Block> = b.iter().map(|b| block((0, b.target.start, b.target.end), (0, 90 * k - b.query.end, 90 * k - b.query.start), !b.reverse)).collect();
        assert_eq!(found(&turned), [Event::Inversion { seq: 0, start: 50 * k, end: 60 * k, h2: (0, 30 * k, 40 * k) }]);
        // turned round and moved is not an inversion in place
        let moved = [b[0].clone(), block((0, 50 * k, 60 * k), (0, 95 * k, 105 * k), true), b[2].clone()];
        assert_eq!(found(&moved), []);
    }

    #[test]
    fn a_translocation_is_two_joins() {
        let k = 1000;
        // haplotype 2's first sequence has 30 kb of the second in it, turned round
        let b = [
            block((0, 0, 100 * k), (0, 0, 100 * k), false),
            block((0, 100 * k, 200 * k), (0, 130 * k, 230 * k), false),
            block((1, 0, 50 * k), (1, 0, 50 * k), false),
            block((1, 50 * k, 80 * k), (0, 100 * k, 130 * k), true),
            block((1, 80 * k, 200 * k), (1, 50 * k, 170 * k), false),
        ];
        let e = |seq, pos, left| End { seq, pos, left };
        let want = [
            Event::Join { a: e(0, 100 * k - 1, true), b: e(1, 80 * k - 1, true), h2: (0, 100 * k) },
            Event::Join { a: e(1, 50 * k, false), b: e(0, 100 * k, false), h2: (0, 130 * k) },
        ];
        assert_eq!(found(&b), want);
        let Event::Join { a, b, .. } = &want[0] else { panic!() };
        assert_eq!([breakend(*a, *b, "c2", b'G'), breakend(*b, *a, "c1", b'T')], ["G]c2:80000]", "T]c1:100000]"]);
        let Event::Join { a, b, .. } = &want[1] else { panic!() };
        assert_eq!([breakend(*a, *b, "c1", b'G'), breakend(*b, *a, "c2", b'T')], ["[c1:100001[G", "[c2:50001[T"]);
    }

    #[test]
    fn a_tract_allows_a_few_differences() {
        let m = |at| Mark { at, len: 1, cost: 0 };
        let o = TractOptions { min_len: 1000, per_difference: 100 };
        let run = |marks: &[Mark]| {
            let mut v = vec![];
            scan(marks, (0, 10_000), &o, |a, b, m| v.push((a, b, m.len())));
            v
        };
        assert_eq!(run(&[]), [(0, 10_000, 0)]);
        assert_eq!(run(&[m(5000)]), [(0, 10_000, 1)]);
        // many close together end it
        let dense: Vec<Mark> = (0..20).map(|i| m(4000 + 10 * i)).collect();
        assert_eq!(run(&dense), [(0, 4000, 0), (4191, 10_000, 0)]);
        // and a genome with a difference every 50 bases has none
        assert_eq!(run(&(0..200).map(|i| m(50 * i)).collect::<Vec<_>>()), []);
        // a long gap ends it too
        assert_eq!(run(&[Mark { at: 3000, len: 2000, cost: 2000 }]), [(0, 3000, 0), (5000, 10_000, 0)]);
    }
}
