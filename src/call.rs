//! The differences between two haplotypes along one alignment.
//!
//! An alignment is a list of [`Edit`]s: stretches of haplotype 1 replaced
//! by stretches of haplotype 2, with equal bases between them. [`edits`]
//! makes the list from the alignment's path, with each gap moved left as
//! far as it goes. This is `bcftools norm`'s form, reached in a way that
//! keeps the haplotype: bcftools moves an indel by the reference alone, and
//! in a repeat that can take it past a SNP of the same haplotype, after
//! which the two records no longer give haplotype 2. Here the gap moves in
//! the alignment, and what it passes moves with it. So the records are
//! normalised one by one, and together they still turn haplotype 1 into
//! haplotype 2. A gap stops at the alignment's first base, though the
//! reference may let it go on: what is there belongs to another alignment.

use anyhow::{Result, bail};
use mmat::{Cigar, Op};

/// Haplotype 1's bases `t..t + tl` are `q..q + ql` in haplotype 2: offsets
/// into the alignment's two stretches, haplotype 2's on haplotype 1's
/// strand.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Edit {
    /// where it starts in haplotype 1's stretch, from 0
    pub t: usize,
    /// bases of haplotype 1 replaced; 0 for an insertion
    pub tl: usize,
    /// where it starts in haplotype 2's stretch, from 0
    pub q: usize,
    /// bases of haplotype 2 in their place; 0 for a deletion
    pub ql: usize,
}

/// What an [`Edit`] is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// one base for another, both A, C, G or T
    Snp,
    /// two bases that differ, at least one of them not A, C, G or T:
    /// nothing to call
    Unknown,
    /// bases haplotype 2 has and haplotype 1 lacks
    Insertion,
    /// bases haplotype 1 has and haplotype 2 lacks
    Deletion,
    /// bases of both haplotypes replaced, at least two of one of them
    Complex,
}

/// Whether `b` is A, C, G or T, in upper case.
pub fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

impl Edit {
    /// What the edit is. `t` and `q` are the alignment's two stretches, as
    /// given to [`edits`].
    pub fn kind(&self, t: &[u8], q: &[u8]) -> Kind {
        match (self.tl, self.ql) {
            (1, 1) if is_acgt(t[self.t]) && is_acgt(q[self.q]) => Kind::Snp,
            (1, 1) => Kind::Unknown,
            (0, _) => Kind::Insertion,
            (_, 0) => Kind::Deletion,
            _ => Kind::Complex,
        }
    }

    /// Whether an indel stopped at the alignment's first base, and could go
    /// further by the reference alone.
    pub fn could_leave(&self, t: &[u8], q: &[u8]) -> bool {
        match (self.tl, self.ql) {
            _ if self.t != 1 => false,
            (0, n) if n > 0 => q[self.q + n - 1] == t[0],
            (n, 0) => t[n] == t[0],
            _ => false,
        }
    }

    fn substitution(&self) -> bool {
        (self.tl, self.ql) == (1, 1)
    }
}

/// The edits of an alignment, in order. `t` and `q` are its two stretches,
/// uppercase, `q` on `t`'s strand. A gap at either end of the path has no
/// base beside it that both haplotypes share, and is left out.
///
/// # Errors
///
/// If the path's matches and mismatches are not those of the bases, or it
/// does not cover both stretches from end to end.
///
/// # Examples
///
/// ```
/// use mmhap::call::{Edit, Kind, edits};
///
/// // the aligner put the missing A at the end of the run; it goes to its start
/// let (t, q) = (b"GCAAAT", b"GCAAC");
/// let e = edits(t, q, &"4=1D1X".parse()?)?;
/// assert_eq!(e, [Edit { t: 2, tl: 1, q: 2, ql: 0 }, Edit { t: 5, tl: 1, q: 4, ql: 1 }]);
/// assert_eq!([e[0].kind(t, q), e[1].kind(t, q)], [Kind::Deletion, Kind::Snp]);
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn edits(t: &[u8], q: &[u8], path: &Cigar) -> Result<Vec<Edit>> {
    let mut out: Vec<Edit> = Vec::new();
    let (mut i, mut j) = (0, 0);
    let mut gap: Option<Edit> = None;
    let mut after = Vec::new();
    for (op, n) in path.iter() {
        let n = n as usize;
        match op {
            Op::Match | Op::Mismatch => {
                if let Some(g) = gap.take()
                    && i > 0
                    && g.t > 0
                {
                    place(t, q, g, &mut out, &mut after);
                }
                if i + n > t.len() || j + n > q.len() {
                    bail!("the path goes past the alignment's ends");
                }
                if op == Op::Mismatch || t[i..i + n] != q[j..j + n] {
                    for k in 0..n {
                        let (a, b) = (t[i + k], q[j + k]);
                        if is_acgt(a) && is_acgt(b) && (a == b) != (op == Op::Match) {
                            bail!(
                                "base {} of the alignment is {} in haplotype 1 and {} in haplotype 2, but a {} in the PAF: \
                                 are these the FASTAs that were aligned?",
                                i + k + 1,
                                a as char,
                                b as char,
                                if op == Op::Match { "match" } else { "mismatch" }
                            );
                        }
                        if a != b {
                            out.push(Edit { t: i + k, tl: 1, q: j + k, ql: 1 });
                        }
                    }
                }
                i += n;
                j += n;
            }
            Op::Insertion | Op::Deletion => {
                let g = gap.get_or_insert(Edit { t: i, tl: 0, q: j, ql: 0 });
                if op == Op::Insertion {
                    g.ql += n;
                    j += n;
                } else {
                    g.tl += n;
                    i += n;
                }
            }
        }
    }
    if (i, j) != (t.len(), q.len()) {
        bail!("the path covers {i} and {j} bases, and the alignment {} and {}", t.len(), q.len());
    }
    Ok(out)
}

/// Puts the gap `g` after the edits `out`, as far left as it goes.
fn place(t: &[u8], q: &[u8], mut g: Edit, out: &mut Vec<Edit>, after: &mut Vec<Edit>) {
    loop {
        if g.tl > 0 && g.ql > 0 {
            // bases both have at either end are no part of it
            if t[g.t + g.tl - 1] == q[g.q + g.ql - 1] {
                g.tl -= 1;
                g.ql -= 1;
                continue;
            }
            if t[g.t] == q[g.q] {
                g = Edit { t: g.t + 1, tl: g.tl - 1, q: g.q + 1, ql: g.ql - 1 };
                continue;
            }
            break;
        }
        // the first base of the alignment stays, as the base before the gap
        if g.tl + g.ql == 0 || g.t <= 1 {
            break;
        }
        let beside = out.last().copied().filter(|p| p.t + p.tl == g.t);
        if let Some(p) = beside
            && !p.substitution()
        {
            out.pop();
            g = Edit { t: p.t, tl: p.tl + g.tl, q: p.q, ql: p.ql + g.ql };
            continue;
        }
        // one to the left, if the base that leaves the gap on the right is the
        // reference base that enters it
        let last = if g.tl > 0 { t[g.t + g.tl - 1] } else { q[g.q + g.ql - 1] };
        if last != t[g.t - 1] {
            break;
        }
        g.t -= 1;
        g.q -= 1;
        if beside.is_some() {
            out.pop();
            // past a deletion the two bases stay paired up as they were (the
            // reference's are the same); past an insertion the pair is now equal
            if g.tl > 0 {
                after.push(Edit { t: g.t + g.tl, tl: 1, q: g.q, ql: 1 });
            }
        }
    }
    if g.tl + g.ql > 0 {
        out.push(g);
    }
    out.extend(after.drain(..).rev());
}

/// The alignment's stretch of haplotype 2, from haplotype 1's and the edits.
pub fn apply(t: &[u8], q: &[u8], edits: &[Edit]) -> Vec<u8> {
    let (mut out, mut i) = (Vec::with_capacity(q.len()), 0);
    for e in edits {
        out.extend(&t[i..e.t]);
        out.extend(&q[e.q..e.q + e.ql]);
        i = e.t + e.tl;
    }
    out.extend(&t[i..]);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(t: &str, q: &str, path: &str) -> Vec<(usize, String, String)> {
        let (tb, qb) = (t.as_bytes(), q.as_bytes());
        let e = edits(tb, qb, &path.parse().unwrap()).unwrap();
        assert_eq!(apply(tb, qb, &e), qb);
        e.iter().map(|e| (e.t, t[e.t..e.t + e.tl].into(), q[e.q..e.q + e.ql].into())).collect()
    }
    fn v(t: usize, r: &str, a: &str) -> (usize, String, String) {
        (t, r.into(), a.into())
    }

    #[test]
    fn gaps_move_left() {
        assert_eq!(run("GCACACAT", "GCACAT", "5=2D1="), [v(1, "CA", "")]);
        assert_eq!(run("GCACAT", "GCACACAT", "5=2I1="), [v(1, "", "CA")]);
        // not past the first base
        assert_eq!(run("AAAAT", "AAAT", "3=1D1="), [v(1, "A", "")]);
    }

    /// By the reference alone both go left past the SNP, which would leave
    /// another haplotype.
    #[test]
    fn a_gap_takes_the_snp_it_passes_along() {
        // the SNP is at the A of the first CA, and moves to that of the second
        assert_eq!(run("GTCACACT", "GTCGCT", "3=1X2D2="), [v(2, "CA", ""), v(5, "A", "G")]);
        // an insertion that passes a SNP makes it a match
        assert_eq!(run("GTCAT", "GTCGCAT", "3=1X2I1="), [v(2, "", "CG")]);
    }

    #[test]
    fn gaps_that_meet_are_one() {
        assert_eq!(run("GACTTT", "GAGGTTT", "2=1D2I3="), [v(2, "C", "GG")]);
        assert_eq!(run("GACTTT", "GAGTTT", "2=1D1I3="), [v(2, "C", "G")]);
        // the same base out and in is no difference
        assert_eq!(run("GACTTT", "GACTTT", "2=1D1I3="), []);
        // moved left, the second deletion joins the first
        assert_eq!(run("GCAAAT", "GAT", "1=1D1=2D1="), [v(1, "CAA", "")]);
    }

    #[test]
    fn bases_the_path_does_not_have_are_an_error() {
        let e = |p: &str| edits(b"ACGT", b"ACGA", &p.parse().unwrap()).unwrap_err().to_string();
        assert!(e("4=").contains("base 4 of the alignment is T in haplotype 1 and A in haplotype 2, but a match"));
        assert!(e("2=2X").contains("but a mismatch"));
        // ambiguous bases are neither
        assert_eq!(edits(b"ANGT", b"ACGT", &"4=".parse().unwrap()).unwrap()[0].kind(b"ANGT", b"ACGT"), Kind::Unknown);
    }

    /// On random repetitive alignments: the edits still give haplotype 2,
    /// don't touch or overlap out of order, and no gap could move further.
    #[test]
    fn random_alignments_keep_the_haplotype() {
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        let mut rng = |n: usize| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 33) as usize % n
        };
        for _ in 0..200_000 {
            let letters = if rng(2) == 0 { b"ACAC" } else { b"ACGN" };
            let (mut t, mut q, mut path) = (vec![b'G'], vec![b'G'], String::from("1="));
            for _ in 0..rng(12) + 1 {
                let n = rng(3) + 1;
                match rng(6) {
                    0 => {
                        t.extend((0..n).map(|_| letters[rng(4)]));
                        path += &format!("{n}D");
                    }
                    1 => {
                        q.extend((0..n).map(|_| letters[rng(4)]));
                        path += &format!("{n}I");
                    }
                    2 => {
                        let (a, b) = (letters[rng(4)], letters[rng(4)]);
                        t.push(a);
                        q.push(b);
                        path += if a == b { "1=" } else { "1X" };
                    }
                    _ => {
                        let s: Vec<u8> = (0..n).map(|_| letters[rng(4)]).collect();
                        t.extend(&s);
                        q.extend(&s);
                        path += &format!("{n}=");
                    }
                }
            }
            t.push(b'T');
            q.push(b'T');
            path += "1=";
            let e = edits(&t, &q, &path.parse().unwrap()).unwrap();
            assert_eq!(apply(&t, &q, &e), q, "{path}");
            assert!(e.windows(2).all(|w| w[0].t + w[0].tl <= w[1].t), "{path} {e:?}");
            for g in &e {
                match g.kind(&t, &q) {
                    Kind::Insertion => assert!(g.t == 1 || q[g.q + g.ql - 1] != t[g.t - 1]),
                    Kind::Deletion => assert!(g.t == 1 || t[g.t + g.tl - 1] != t[g.t - 1]),
                    Kind::Complex => assert!(t[g.t] != q[g.q] && t[g.t + g.tl - 1] != q[g.q + g.ql - 1]),
                    _ => assert!(t[g.t] != q[g.q]),
                }
            }
        }
    }
}
