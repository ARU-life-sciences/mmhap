//! Whether the reads hold both alleles, by their k-mers.
//!
//! For each difference, one k-mer of each haplotype is looked up in a k-mer
//! table of the reads (FastK's or mmkt's `.ktab`): the one centred on the
//! allele, as the haplotype has it, that is not also in the other haplotype
//! beside the site. A long allele has two, one across each of its ends, and
//! the lower count is its own.
//!
//! What a count means depends on the reads' depth. K-mers in stretches where
//! the two haplotypes are the same, one looked up every [`EVERY`] bases, are
//! on both, so their commonest count is the depth of two copies, and half of
//! it that of one. At a true heterozygous site each allele is on one
//! haplotype, and its k-mer is at the depth of one copy.

use crate::call::{Edit, is_acgt};
use anyhow::{Context, Result, bail};
use mmkt::list::KmerList;
use mmkt::matrix::{KmerSet, MatrixOptions, count_matrix_each};
use mmkt::{Kmer, Table};
use std::path::Path;

/// One k-mer both haplotypes have is looked up in this many bases.
pub const EVERY: u64 = 1000;
/// K-mers looked up in one pass over the table.
const PASS: usize = 32 << 20;
/// Marks a query as a shared k-mer's.
const SHARED: u32 = 1 << 31;

/// A k-mer table of the reads.
pub struct Reads {
    table: Table,
}

/// The two alleles' counts; `None` where no k-mer tells the alleles apart.
pub type Counts = [Option<u16>; 2];

/// The counts for one alignment block.
#[derive(Clone, Debug, Default)]
pub struct Block {
    /// for each of its edits
    pub alleles: Vec<Counts>,
    /// k-mers both haplotypes have: the offset in the block, and the count
    pub shared: Vec<(u32, u16)>,
}

/// What the reads say of a difference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// each allele is there once
    Confirmed,
    /// an allele is not in the reads, or in too few of them
    Unseen,
    /// both are in the reads, and one is there more than once: on both
    /// haplotypes, or repeated
    Multi,
    /// no k-mer tells the alleles apart: a repeat longer than k, the end of
    /// a block, or bases that are not known
    Unknown,
}

/// The depth of the reads, in k-mers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Depth {
    /// of a k-mer the genome has once
    pub one: f64,
}

impl Depth {
    /// From the counts of k-mers both haplotypes have: half the commonest,
    /// smoothed over a tenth of its value either way.
    pub fn of_shared(counts: impl IntoIterator<Item = u16>) -> Option<Depth> {
        let mut n = vec![0u64; 1 << 15];
        for c in counts {
            n[usize::from(c).min((1 << 15) - 1)] += 1;
        }
        // the running sum; counts of 0 and 1 are errors
        let mut sum = vec![0u64; n.len() + 1];
        for i in 0..n.len() {
            sum[i + 1] = sum[i] + if i > 1 { n[i] } else { 0 };
        }
        // k-mers per count, so that the wider windows of higher counts do not win by width
        let height = |i: usize| {
            let (a, b) = (i - i / 10, (i + i / 10 + 1).min(n.len()));
            (sum[b] - sum[a]) as f64 / (b - a) as f64
        };
        let top = (2..n.len()).max_by(|&a, &b| height(a).total_cmp(&height(b)).then(b.cmp(&a)))?;
        (height(top) > 0.0).then_some(Depth { one: top as f64 / 2.0 })
    }

    /// Fewer than this is none: a quarter of the depth of one copy, at least 2.
    pub fn least(&self) -> f64 {
        (self.one / 4.0).max(2.0)
    }

    /// This many or more is over one copy: one and a half times its depth.
    pub fn many(&self) -> f64 {
        self.one * 1.5
    }

    /// Whether a k-mer both haplotypes have is there once on each.
    pub fn two_copies(&self, c: u16) -> bool {
        f64::from(c) >= self.many() && f64::from(c) < self.one * 3.0
    }

    pub fn verdict(&self, c: Counts) -> Verdict {
        let [Some(a), Some(b)] = c.map(|c| c.map(f64::from)) else {
            // one allele alone can still be missing from the reads
            return match c.iter().flatten().any(|&c| f64::from(c) < self.least()) {
                true => Verdict::Unseen,
                false => Verdict::Unknown,
            };
        };
        if a < self.least() || b < self.least() {
            Verdict::Unseen
        } else if a >= self.many() || b >= self.many() {
            Verdict::Multi
        } else {
            Verdict::Confirmed
        }
    }
}

/// Where the k-mer of `s` starts that holds all of `s[a..=b]`, as near its
/// middle as can be.
fn centred(len: usize, k: usize, a: usize, b: usize) -> Option<usize> {
    if len < k || b >= len || b + 1 - a > k {
        return None;
    }
    let mid = (a + (b + 1 - a) / 2).saturating_sub(k / 2);
    Some(mid.clamp((b + 1).saturating_sub(k), a.min(len - k)))
}

/// Whether `x` is in `s` near `at`.
fn near(s: &[u8], at: usize, x: &[u8]) -> bool {
    let d = 2 * x.len();
    s[at.saturating_sub(d).min(s.len())..(at + d).min(s.len())].windows(x.len()).any(|w| w == x)
}

/// The k-mers of `e`'s allele in `s` (at `at`, `len` long), at most two,
/// that the other haplotype `o` (`oat`, `olen`) lacks there.
fn allele_kmers(k: usize, (s, at, len): (&[u8], usize, usize), (o, oat, olen): (&[u8], usize, usize), mut found: impl FnMut(&[u8])) {
    let mut take = |a: usize, b: usize| {
        let Some(i) = centred(s.len(), k, a, b) else { return false };
        let x = &s[i..i + k];
        let new = x.iter().all(|&b| is_acgt(b)) && !near(o, oat, x) && !near(o, oat + olen, x);
        if new {
            found(x);
        }
        new
    };
    if (len, olen) == (1, 1) {
        take(at, at);
        return;
    }
    // from the base before the allele to the first that differs from the other
    // haplotype, and the same from its other end
    let right = s[at..].iter().zip(&o[oat..]).take(k).take_while(|(a, b)| a == b).count();
    let first = at > 0 && take(at - 1, at + right);
    if len > 0 || !first {
        let left = s[..at + len].iter().rev().zip(o[..oat + olen].iter().rev()).take(k).take_while(|(a, b)| a == b).count();
        if at + len > left {
            take(at + len - 1 - left, at + len);
        }
    }
}

/// Collects the k-mers of blocks and looks them up, some blocks at a time.
pub struct Lookup<'a> {
    reads: &'a Reads,
    threads: usize,
    /// a k-mer, and the allele or shared k-mer it is for
    queries: Vec<(u128, u32)>,
    blocks: Vec<Block>,
    /// from this block on, counts are still to come
    pending: usize,
    /// where each pending block's edits and shared k-mers start
    starts: Vec<(u32, u32)>,
    next: (u32, u32),
}

impl Reads {
    /// Opens a table (`reads`, `reads.ktab`).
    pub fn open(path: &Path) -> Result<Reads> {
        let table = Table::open(path).with_context(|| format!("cannot read the k-mer table {}", path.display()))?;
        if table.k() < 15 {
            bail!("{} has k = {}: too short to be found once in a genome (use 21 or more)", path.display(), table.k());
        }
        Ok(Reads { table })
    }

    pub fn k(&self) -> usize {
        self.table.k()
    }

    pub fn lookup(&self, threads: usize) -> Lookup<'_> {
        Lookup { reads: self, threads, queries: vec![], blocks: vec![], pending: 0, starts: vec![], next: (0, 0) }
    }
}

/// A block's k-mers: `(k-mer, index)`, the index 2 for each edit, or
/// [`SHARED`] and the shared k-mer's number.
#[derive(Default)]
pub struct Kmers {
    queries: Vec<(u128, u32)>,
    edits: usize,
    shared: Vec<u32>,
}

impl Reads {
    /// The k-mers to look up for a block at `start` of its sequence.
    pub fn kmers(&self, t: &[u8], q: &[u8], edits: &[Edit], start: u64) -> Result<Kmers> {
        let k = self.k();
        let mut o = Kmers { edits: edits.len(), ..Default::default() };
        for (i, e) in edits.iter().enumerate() {
            let (a, b) = ((t, e.t, e.tl), (q, e.q, e.ql));
            for (h, (s, other)) in [(a, b), (b, a)].into_iter().enumerate() {
                let mut err = None;
                allele_kmers(k, s, other, |x| match Kmer::from_bytes(x) {
                    Ok(x) => o.queries.push((x.canonical().bits(), (2 * i + h) as u32)),
                    Err(e) => err = Some(e),
                });
                if let Some(e) = err {
                    return Err(e.into());
                }
            }
        }
        // a shared k-mer starts on each multiple of EVERY that an edit is not in reach of
        let mut next = edits.iter().peekable();
        let mut at = (start.next_multiple_of(EVERY) - start) as usize;
        while at + k <= t.len() {
            while next.next_if(|e| e.t + e.tl < at).is_some() {}
            let x = &t[at..at + k];
            if next.peek().is_none_or(|e| e.t > at + k) && x.iter().all(|&b| is_acgt(b)) {
                o.queries.push((Kmer::from_bytes(x)?.canonical().bits(), SHARED | o.shared.len() as u32));
                o.shared.push(at as u32);
            }
            at += EVERY as usize;
        }
        Ok(o)
    }
}

impl Lookup<'_> {
    /// Adds the next block's k-mers.
    pub fn push(&mut self, b: Kmers) -> Result<()> {
        if self.queries.len() + b.queries.len() > PASS {
            self.flush()?;
        }
        let (e0, s0) = self.next;
        self.queries.extend(b.queries.iter().map(|&(x, i)| (x, if i & SHARED != 0 { i + s0 } else { i + 2 * e0 })));
        self.starts.push(self.next);
        self.next = (e0 + b.edits as u32, s0 + b.shared.len() as u32);
        self.blocks.push(Block { alleles: vec![[None; 2]; b.edits], shared: b.shared.into_iter().map(|at| (at, 0)).collect() });
        if self.next.0 >= 1 << 29 || self.next.1 >= 1 << 30 {
            self.flush()?;
        }
        Ok(())
    }

    fn flush(&mut self) -> Result<()> {
        use rayon::prelude::*;
        let k = self.reads.k();
        let mut q = std::mem::take(&mut self.queries);
        q.par_sort_unstable();
        let list = KmerList::from_kmers(k, q.chunk_by(|a, b| a.0 == b.0).map(|c| (Kmer::from_bits(c[0].0, k), 1)))?;
        let mut found: Vec<(u32, u16)> = Vec::with_capacity(q.len());
        let (mut i, mut lost) = (0, false);
        let opts = MatrixOptions { threads: self.threads };
        count_matrix_each(KmerSet::List(&list), std::slice::from_ref(&self.reads.table), &opts, |x, n| {
            // the list is in the order of the sorted queries
            lost |= q.get(i).is_none_or(|a| a.0 != x.bits());
            while let Some(a) = q.get(i)
                && a.0 == x.bits()
            {
                found.push((a.1, n[0]));
                i += 1;
            }
        })?;
        if lost || i != q.len() {
            bail!("k-mers came back from the table out of order (a bug: please report it)");
        }
        drop(q);
        for (at, n) in found {
            let (shared, i) = (at & SHARED != 0, at & !SHARED);
            let key = |s: &(u32, u32)| if shared { s.1 } else { 2 * s.0 };
            let b = self.starts.partition_point(|s| key(s) <= i) - 1;
            let j = (i - key(&self.starts[b])) as usize;
            let block = &mut self.blocks[self.pending + b];
            if shared {
                block.shared[j].1 = n;
            } else {
                let c = &mut block.alleles[j / 2][j % 2];
                *c = Some(c.map_or(n, |c| c.min(n)));
            }
        }
        self.pending = self.blocks.len();
        self.starts.clear();
        self.next = (0, 0);
        Ok(())
    }

    /// The counts of every block, and the depth they point to.
    pub fn finish(mut self) -> Result<(Vec<Block>, Depth)> {
        self.flush()?;
        let depth = Depth::of_shared(self.blocks.iter().flat_map(|b| b.shared.iter().map(|s| s.1)));
        let depth = depth.context("the reads' k-mer table holds none of the k-mers the haplotypes share: is it of this individual?")?;
        Ok((self.blocks, depth))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mmat::Cigar;

    fn kmers(t: &str, q: &str, cigar: &str, k: usize) -> Vec<[Vec<String>; 2]> {
        let (t, q) = (t.as_bytes(), q.as_bytes());
        let edits = crate::call::edits(t, q, &cigar.parse::<Cigar>().unwrap()).unwrap();
        let get = |s, o| {
            let mut v = vec![];
            allele_kmers(k, s, o, |x| v.push(String::from_utf8(x.to_vec()).unwrap()));
            v
        };
        edits.iter().map(|e| [get((t, e.t, e.tl), (q, e.q, e.ql)), get((q, e.q, e.ql), (t, e.t, e.tl))]).collect()
    }

    #[test]
    fn a_snp_is_in_the_middle_of_its_kmers() {
        assert_eq!(kmers("ACGTTGCAAC", "ACGTCGCAAC", "4=1X5=", 5), [[vec!["GTTGC"], vec!["GTCGC"]]]);
        // and at the block's end as near it as can be
        assert_eq!(kmers("ACGTTGCAAC", "ACGTTGCAAT", "9=1X", 5), [[vec!["GCAAC"], vec!["GCAAT"]]]);
    }

    #[test]
    fn a_repeat_must_fit_in_the_kmer() {
        // one A more in a run of 4: only k-mers from the G to the C tell
        assert_eq!(kmers("TTGAAAACTT", "TTGAAAAACTT", "3=1I7=", 7), [[vec!["GAAAACT"], vec!["GAAAAAC", "TGAAAAA"]]]);
        assert_eq!(kmers("TTGAAAACTT", "TTGAAAAACTT", "3=1I7=", 5), [[vec![], vec![]]].map(|x: [Vec<String>; 2]| x));
    }

    #[test]
    fn a_long_allele_has_a_kmer_at_each_end() {
        let k = kmers("ACGTACCTTG", "ACGTAGGATCAGGCCTTG", "5=8I5=", 5);
        assert_eq!(k, [[vec!["TACCT"], vec!["TAGGA", "GGCCT"]]]);
    }

    #[test]
    fn the_depth_is_of_the_commonest_count() {
        // both copies at 40, repeats, and errors
        let c = (30..=50).flat_map(|c| vec![c; 100 - 9 * (c as i32 - 40).unsigned_abs() as usize]);
        let d = Depth::of_shared(c.chain([1; 900]).chain((100..400).flat_map(|c| [c; 3]))).unwrap();
        assert!((19.0..=21.0).contains(&d.one), "{d:?}");
        let v = |a, b| d.verdict([Some(a), Some(b)]);
        assert_eq!([v(20, 25), v(0, 20), v(20, 40), v(3, 40)], [Verdict::Confirmed, Verdict::Unseen, Verdict::Multi, Verdict::Unseen]);
        assert_eq!([d.verdict([None, Some(20)]), d.verdict([None, Some(0)])], [Verdict::Unknown, Verdict::Unseen]);
        assert_eq!(Depth::of_shared([0, 0, 1]), None);
    }
}
