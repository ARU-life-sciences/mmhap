//! How the two haplotypes lie against each other: which sequences pair up,
//! where one is turned round or joined to another, and the long stretches
//! where they are the same.

use crate::compare::Block;
use mmft::Indexed;
use std::collections::BTreeMap;

/// What two sequences have aligned with each other.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Shared {
    /// bases of haplotype 1's sequence
    pub hap1: u64,
    /// bases of haplotype 2's
    pub hap2: u64,
    /// haplotype 1's on the same strand
    pub forward: u64,
}

impl Shared {
    /// Whether most of it is on opposite strands.
    pub fn reverse(&self) -> bool {
        self.forward * 2 < self.hap1
    }
}

/// The sequences that pair up: each is the other's best, by aligned bases.
#[derive(Clone, Debug, Default)]
pub struct Pairs {
    /// what each two sequences (haplotype 1's index, haplotype 2's) have
    /// aligned
    pub shared: BTreeMap<(usize, usize), Shared>,
    /// for each sequence of haplotype 1, the one of haplotype 2 it has most
    /// aligned with
    pub best1: Vec<Option<usize>>,
    /// the same for each sequence of haplotype 2
    pub best2: Vec<Option<usize>>,
}

impl Pairs {
    /// Adds up the blocks. `n1` and `n2` are the numbers of sequences of
    /// haplotypes 1 and 2.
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
    Inversion {
        /// haplotype 1's sequence
        seq: usize,
        /// its first base, from 0
        start: u64,
        /// the base after its last
        end: u64,
        /// haplotype 2's sequence, start and end
        h2: (usize, u64, u64),
    },
    /// two places of haplotype 1 that haplotype 2 joins
    Join {
        /// the side that comes first along haplotype 2
        a: End,
        /// the side after it
        b: End,
        /// haplotype 2's sequence, and the place of the join in it
        h2: (usize, u64),
    },
}

/// One side of a join: haplotype 1's base `pos` (from 0), the last before the
/// break; the sequence kept runs left of it, or right.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct End {
    /// haplotype 1's sequence
    pub seq: usize,
    /// the base at the break, from 0
    pub pos: u64,
    /// whether the sequence kept runs left of it
    pub left: bool,
}

/// The shortest inversion, in aligned bases.
pub const MIN_INVERSION: u64 = 1000;
/// The shortest stretch of another chromosome that counts as moved, in
/// aligned bases.
pub const MIN_MOVED: u64 = 20_000;

/// Blocks of an inversion are at most this far apart, or as far as they have
/// bases aligned.
const MAX_APART: i64 = 10_000;

/// Where a block lies on both haplotypes of a pair, whose strand is forward.
#[derive(Clone, Copy, Debug)]
struct Lie {
    start: i64,
    end: i64,
    h2: (i64, i64),
}

/// The heaviest set of `items`, (key, weight), whose keys go up.
fn heaviest(items: &[(i64, i64)]) -> Vec<usize> {
    let mut keys: Vec<i64> = items.iter().map(|x| x.0).collect();
    keys.sort_unstable();
    keys.dedup();
    // a Fenwick tree of the best (weight, item) over the keys up to each
    let mut tree: Vec<(i64, usize)> = vec![(0, usize::MAX); keys.len() + 1];
    let mut before = vec![usize::MAX; items.len()];
    let mut best = (0, usize::MAX);
    for (i, &(key, weight)) in items.iter().enumerate() {
        let rank = keys.partition_point(|&k| k < key);
        let (mut at, mut from) = (rank, (0, usize::MAX));
        while at > 0 {
            if tree[at].0 > from.0 {
                from = tree[at];
            }
            at &= at - 1;
        }
        before[i] = from.1;
        let here = (from.0 + weight, i);
        if here.0 > best.0 {
            best = here;
        }
        at = rank + 1;
        while at < tree.len() {
            if here.0 > tree[at].0 {
                tree[at] = here;
            }
            at += at & at.wrapping_neg();
        }
    }
    let mut out = Vec::new();
    let mut i = best.1;
    while i != usize::MAX {
        out.push(i);
        i = before[i];
    }
    out.reverse();
    out
}

/// The inversions of a pair: `ahead` are its blocks on the pair's strand,
/// `turned` the others, both in order along haplotype 1. The heaviest
/// collinear set of `ahead` is the backbone. Turned blocks that go backwards
/// together, near each other, may be an inversion. It is one if it lies in
/// the same place of the backbone on both haplotypes, or if the blocks of the
/// backbone that say otherwise have fewer bases than it has: then they are
/// the stray ones. An inversion at the end of a sequence has one flank.
fn inversions(ahead: &[Lie], turned: &[Lie]) -> Vec<(i64, i64, (i64, i64))> {
    let weigh = |x: &Lie| x.end - x.start;
    // the backbone, with the inversions taken so far, and their aligned bases
    let mut line: Vec<(Lie, i64)> = heaviest(&ahead.iter().map(|x| (x.h2.0, weigh(x))).collect::<Vec<_>>()).into_iter().map(|i| (ahead[i], weigh(&ahead[i]))).collect();
    if line.is_empty() {
        return Vec::new();
    }
    let mut found: Vec<(Lie, i64)> = Vec::new();
    let mut left = turned.to_vec();
    while !left.is_empty() {
        let chain: Vec<Lie> = heaviest(&left.iter().map(|x| (-x.h2.0, weigh(x))).collect::<Vec<_>>()).into_iter().map(|i| left[i]).collect();
        // the stretch of it that holds together, from its longest block
        let long = (0..chain.len()).max_by_key(|&i| weigh(&chain[i])).unwrap_or(0);
        let (mut a, mut b, mut bases) = (long, long, weigh(&chain[long]));
        let near = |x: &Lie, y: &Lie, bases: i64| (y.start - x.end).max(x.h2.0 - y.h2.1) <= bases.max(MAX_APART);
        loop {
            if a > 0 && near(&chain[a - 1], &chain[a], bases) {
                a -= 1;
                bases += weigh(&chain[a]);
            } else if b + 1 < chain.len() && near(&chain[b], &chain[b + 1], bases) {
                b += 1;
                bases += weigh(&chain[b]);
            } else {
                break;
            }
        }
        let whole = Lie { start: chain[a].start, end: chain[b].end, h2: (chain[b].h2.0, chain[a].h2.1) };
        found.push((whole, bases));
        left.retain(|x| (x.end <= whole.start || x.start >= whole.end) && (x.h2.1 <= whole.h2.0 || x.h2.0 >= whole.h2.1));
    }
    found.sort_by_key(|x| std::cmp::Reverse(x.1));
    let mut out = Vec::new();
    for (x, bases) in found {
        let agrees = |y: &Lie| (y.end <= x.start && y.h2.1 <= x.h2.0) || (y.start >= x.end && y.h2.0 >= x.h2.1);
        let against: i64 = line.iter().filter(|y| !agrees(&y.0)).map(|y| y.1).sum();
        if against < bases {
            line.retain(|y| agrees(&y.0));
            line.push((x, bases));
            out.push((x.start, x.end, x.h2));
        }
    }
    // one that a larger one put aside is gone from the backbone
    out.retain(|x| line.iter().any(|y| (y.0.start, y.0.end, y.0.h2) == *x));
    out.sort_unstable();
    out
}

/// Inversions within pairs of sequences, and joins of two sequences of
/// haplotype 1 that both have a partner. `blocks` are in order along
/// haplotype 1.
pub fn events(blocks: &[Block], pairs: &Pairs) -> Vec<Event> {
    let mut out = Vec::new();
    for on in blocks.chunk_by(|a, b| a.target.seq == b.target.seq) {
        let a = on[0].target.seq;
        let Some(b) = pairs.of1(a) else { continue };
        let main = pairs.shared[&(a, b)].reverse();
        // both haplotypes read so that the pair's strand is forward
        let lie = |x: &Block| Lie {
            start: x.target.start as i64,
            end: x.target.end as i64,
            h2: if main { (-(x.query.end as i64), -(x.query.start as i64)) } else { (x.query.start as i64, x.query.end as i64) },
        };
        let on = on.iter().filter(|x| x.query.seq == b && x.target.len() >= MIN_INVERSION);
        let (turned, ahead): (Vec<&Block>, Vec<&Block>) = on.partition(|x| x.reverse != main);
        let (turned, ahead): (Vec<Lie>, Vec<Lie>) = (turned.into_iter().map(lie).collect(), ahead.into_iter().map(lie).collect());
        for (start, end, h2) in inversions(&ahead, &turned) {
            let h2 = if main { (-h2.1, -h2.0) } else { h2 };
            out.push(Event::Inversion { seq: a, start: start as u64, end: end as u64, h2: (b, h2.0 as u64, h2.1 as u64) });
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
///
/// ```
/// use mmhap::layout::{End, breakend};
///
/// // chr1 up to base 100 (from 1), then chr2 from base 501
/// let (a, b) = (End { seq: 0, pos: 99, left: true }, End { seq: 1, pos: 500, left: false });
/// assert_eq!(breakend(a, b, "chr2", b'G'), "G[chr2:501[");
/// ```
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
    /// haplotype 1's sequence
    pub seq: usize,
    /// its first base, from 0
    pub start: u64,
    /// the base after its last
    pub end: u64,
    /// haplotype 2's sequence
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
    /// where it starts, from 0
    pub at: u64,
    /// bases of haplotype 1 it takes
    pub len: u64,
    /// bases it counts against a tract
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
        assert_eq!(found(&b), std::slice::from_ref(&inv));
        // haplotype 2 the other way round
        let turned: Vec<Block> = b.iter().map(|b| block((0, b.target.start, b.target.end), (0, 90 * k - b.query.end, 90 * k - b.query.start), !b.reverse)).collect();
        assert_eq!(found(&turned), [Event::Inversion { seq: 0, start: 50 * k, end: 60 * k, h2: (0, 30 * k, 40 * k) }]);
        // turned round and moved is not an inversion in place
        let moved = [b[0].clone(), block((0, 50 * k, 60 * k), (0, 95 * k, 105 * k), true), b[2].clone()];
        assert_eq!(found(&moved), []);
    }

    #[test]
    fn stray_blocks_and_chromosome_ends_hide_no_inversion() {
        let k = 1000;
        let inv = |s, e| Event::Inversion { seq: 0, start: s * k, end: e * k, h2: (0, s * k, e * k) };
        let at = |t: (u64, u64), q: (u64, u64), r| block((0, t.0 * k, t.1 * k), (0, q.0 * k, q.1 * k), r);
        // in three blocks, with a stray one between it and its flank, and another of its own strand elsewhere
        let b = [
            at((0, 100), (0, 100), false),
            at((100, 130), (170, 200), true),
            at((131, 160), (140, 168), true),
            at((162, 200), (100, 138), true),
            at((201, 203), (138, 140), false),
            at((204, 206), (700, 702), true),
            at((210, 500), (210, 500), false),
        ];
        assert_eq!(found(&b), [inv(100, 200)]);
        // at either end there is one flank
        assert_eq!(found(&[at((0, 40), (0, 40), true), at((40, 300), (40, 300), false), at((300, 330), (300, 330), true)]), [inv(0, 40), inv(300, 330)]);
        // two beside each other; two short blocks far apart are not one long inversion (they cross, so one at most is in place)
        assert_eq!(found(&[at((0, 100), (0, 100), false), at((100, 120), (100, 120), true), at((120, 150), (120, 150), true), at((150, 300), (150, 300), false)]), [inv(100, 120), inv(120, 150)]);
        let far = found(&[at((0, 500), (0, 500), false), at((510, 512), (788, 790), true), at((788, 790), (510, 512), true), at((800, 1500), (800, 1500), false)]);
        assert_eq!(far, [Event::Inversion { seq: 0, start: 788 * k, end: 790 * k, h2: (0, 510 * k, 512 * k) }]);
    }

    #[test]
    fn the_heaviest_rising_set_is_found() {
        assert_eq!(heaviest(&[]), [0usize; 0]);
        assert_eq!(heaviest(&[(5, 1), (1, 3), (2, 3), (9, 1), (3, 10), (3, 11), (4, 1)]), [1, 2, 5, 6]);
        // against every subset, on small random sets
        let mut x = 7u64;
        let mut next = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % n) as i64
        };
        for _ in 0..300 {
            let v: Vec<(i64, i64)> = (0..9).map(|_| (next(12), 1 + next(20))).collect();
            let rises = |s: &[usize]| s.windows(2).all(|w| w[0] < w[1] && v[w[0]].0 < v[w[1]].0);
            let sum = |s: &[usize]| s.iter().map(|&i| v[i].1).sum::<i64>();
            let most = (0..1u32 << 9).map(|m| (0..9).filter(|i| m >> i & 1 == 1).collect::<Vec<_>>()).filter(|s| rises(s)).map(|s| sum(&s)).max();
            let got = heaviest(&v);
            assert!(rises(&got));
            assert_eq!(Some(sum(&got)), most);
        }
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
