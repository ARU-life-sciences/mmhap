//! A simulated pair of haplotypes with known differences.
//!
//! Haplotype 1 is random sequence with microsatellites, homopolymers,
//! soft-masked stretches and a run of Ns. Haplotype 2 is a copy of it with
//! planted differences ([`Kind`]), and the alignment between the two is
//! written down as it is made, so the PAF is the truth and no aligner is
//! involved. Three things make the coverage rules matter: chr1 holds an
//! inversion (its alignment is in three records), all of chr2 is reversed in
//! haplotype 2, and haplotype 2 has a second, diverged copy of part of chr2
//! (`h2_dup`), so that part of haplotype 1 is covered twice. chr3 is on
//! haplotype 1 only, and part of chr1 is identical in both.

#![allow(dead_code)]

use std::fmt::Write as _;

pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }
    pub fn next(&mut self) -> u64 {
        // xorshift64*
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    /// 0..n
    pub fn below(&mut self, n: usize) -> usize {
        ((self.next() >> 32) as usize) % n.max(1)
    }
    /// a..=b
    pub fn range(&mut self, a: usize, b: usize) -> usize {
        a + self.below(b - a + 1)
    }
    pub fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    let c = |b: &u8| match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        x => *x,
    };
    s.iter().rev().map(c).collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Snp,
    /// 1 to 49 bases only in haplotype 2 / only in haplotype 1
    Ins,
    Del,
    /// the same, 50 to 2,000 bases
    SvIns,
    SvDel,
    /// a transposon only in haplotype 2, between two copies of its
    /// target site
    TeIns,
    /// the stretch is reversed in haplotype 2
    Inv,
}

/// One planted difference, before any normalisation. Coordinates are from
/// 0, on the forward strand of each haplotype; `r` and `a` are what each
/// haplotype has there, both on haplotype 1's strand.
pub struct Truth {
    pub kind: Kind,
    pub target: String,
    pub start: usize,
    pub end: usize,
    pub query: String,
    pub qstart: usize,
    pub qend: usize,
    pub reverse: bool,
    pub r: Vec<u8>,
    pub a: Vec<u8>,
    /// planted in the copy `h2_dup`, not the allele
    pub paralog: bool,
}

/// One alignment. `cs` runs along haplotype 1.
struct Block {
    target: String,
    tlen: usize,
    t: (usize, usize),
    q: (usize, usize),
    reverse: bool,
    cs: String,
    matches: usize,
    columns: usize,
}

pub struct Pair {
    pub hap1: Vec<(String, Vec<u8>)>,
    pub hap2: Vec<(String, Vec<u8>)>,
    pub truth: Vec<Truth>,
    /// haplotype 2 against haplotype 1, with `cg:Z:` (=/X) and `cs:Z:`
    pub paf: String,
}

/// What `mutate` makes from a stretch of haplotype 1.
struct Copy {
    seq: Vec<u8>,
    blocks: Vec<Block>,
    truth: Vec<Truth>,
}

fn lower(s: &[u8]) -> String {
    String::from_utf8_lossy(s).to_ascii_lowercase()
}

/// Random sequence with a microsatellite, homopolymer or soft-masked stretch
/// every kilobase or so.
fn genome(rng: &mut Rng, len: usize) -> Vec<u8> {
    let mut s = Vec::with_capacity(len + 200);
    while s.len() < len {
        let n = rng.range(300, 1500);
        let plain = rng.seq(n);
        s.extend(plain);
        let (unit, copies) = match rng.below(3) {
            0 => (1, rng.range(6, 15)),
            1 => (rng.range(2, 6), rng.range(5, 20)),
            _ => {
                let at = s.len() - rng.range(50, 250);
                s[at..].make_ascii_lowercase();
                continue;
            }
        };
        let unit = rng.seq(unit);
        for _ in 0..copies {
            s.extend(&unit);
        }
    }
    s.truncate(len);
    s
}

/// The block under construction.
struct Open {
    t0: usize,
    q0: usize,
    cs: String,
    run: usize,
    matches: usize,
    columns: usize,
}

impl Open {
    fn new(t0: usize, q0: usize) -> Open {
        Open { t0, q0, cs: String::new(), run: 0, matches: 0, columns: 0 }
    }
    fn matched(&mut self, n: usize) {
        self.run += n;
        self.matches += n;
        self.columns += n;
    }
    fn op(&mut self, op: char, arg: &str, columns: usize) {
        self.flush();
        self.cs.push(op);
        self.cs.push_str(arg);
        self.columns += columns;
    }
    fn flush(&mut self) {
        if self.run > 0 {
            write!(self.cs, ":{}", self.run).unwrap();
            self.run = 0;
        }
    }
    fn close(mut self, name: &str, tlen: usize, t1: usize, q1: usize, reverse: bool) -> Block {
        self.flush();
        Block {
            target: name.into(),
            tlen,
            t: (self.t0, t1),
            q: (self.q0, q1),
            reverse,
            cs: self.cs,
            matches: self.matches,
            columns: self.columns,
        }
    }
}

struct Plan<'a> {
    /// differences on average this many bases apart
    spacing: usize,
    same: Option<(usize, usize)>,
    inversion: Option<(usize, usize)>,
    tes: &'a [Vec<u8>],
    paralog: bool,
}

/// Copies `s[from..to]`, planting differences.
fn mutate(rng: &mut Rng, name: &str, s: &[u8], (from, to): (usize, usize), plan: &Plan) -> Copy {
    let mut out = Copy { seq: Vec::new(), blocks: Vec::new(), truth: Vec::new() };
    let mut p = from;
    let mut b = Open::new(p, 0);
    loop {
        // at least 10 matching bases between two differences
        let mut next = p + 10 + rng.below(2 * plan.spacing);
        if let Some((i0, i1)) = plan.inversion
            && p < i0
            && next + 3000 > i0
        {
            out.seq.extend(&s[p..i0]);
            b.matched(i0 - p);
            let done = std::mem::replace(&mut b, Open::new(i1, 0));
            out.blocks.push(done.close(name, s.len(), i0, out.seq.len(), false));
            let q = out.seq.len();
            out.seq.extend(revcomp(&s[i0..i1]));
            let mut inv = Open::new(i0, q);
            inv.matched(i1 - i0);
            out.blocks.push(inv.close(name, s.len(), i1, out.seq.len(), true));
            out.truth.push(truth(Kind::Inv, name, (i0, i1), (q, out.seq.len()), &[], &[], plan));
            b.q0 = out.seq.len();
            p = i1;
            continue;
        }
        if let Some((s0, s1)) = plan.same
            && next >= s0
            && p < s1
        {
            next = next.max(s1 + 10);
        }
        if next + 3000 >= to {
            break;
        }
        // none in or beside the Ns
        if s[next - 10..next + 2100].contains(&b'N') {
            out.seq.extend(&s[p..next]);
            b.matched(next - p);
            p = next;
            continue;
        }
        out.seq.extend(&s[p..next]);
        b.matched(next - p);
        p = next;
        let q = out.seq.len();
        let kind = match rng.below(1000) {
            0..800 => Kind::Snp,
            800..890 => Kind::Ins,
            890..980 => Kind::Del,
            980..987 => Kind::SvIns,
            987..994 => Kind::SvDel,
            _ => Kind::TeIns,
        };
        // small indels are mostly short, and half the insertions copy the
        // bases before them, so that they can be placed in several ways
        let small = if rng.below(2) == 0 { 1 } else { rng.range(2, 49) };
        let (dl, ins) = match kind {
            Kind::Snp => {
                let now = s[p].to_ascii_uppercase();
                let mut a = now;
                while a == now {
                    a = b"ACGT"[rng.below(4)];
                }
                (1, vec![a])
            }
            Kind::Ins if rng.below(2) == 0 && small <= 10 => (0, s[p - small..p].to_vec()),
            Kind::Ins => (0, rng.seq(small)),
            Kind::Del => (small, vec![]),
            Kind::SvIns => {
                let n = rng.range(50, 2000);
                (0, rng.seq(n))
            }
            Kind::SvDel => (rng.range(50, 2000), vec![]),
            _ => {
                let te = &plan.tes[rng.below(plan.tes.len())];
                let te = if rng.below(2) == 0 { te.clone() } else { revcomp(te) };
                let tsd = rng.range(4, 9);
                (0, [&te[..], &s[p - tsd..p]].concat())
            }
        };
        let r = &s[p..p + dl];
        match kind {
            Kind::Snp => b.op('*', &(lower(r) + &lower(&ins)), 1),
            _ if dl > 0 => b.op('-', &lower(r), dl),
            _ => b.op('+', &lower(&ins), ins.len()),
        }
        out.seq.extend(&ins);
        out.truth.push(truth(kind, name, (p, p + dl), (q, out.seq.len()), r, &ins, plan));
        p += dl;
    }
    out.seq.extend(&s[p..to]);
    b.matched(to - p);
    out.blocks.push(b.close(name, s.len(), to, out.seq.len(), false));
    out
}

fn truth(kind: Kind, target: &str, t: (usize, usize), q: (usize, usize), r: &[u8], a: &[u8], plan: &Plan) -> Truth {
    Truth {
        kind,
        target: target.into(),
        start: t.0,
        end: t.1,
        query: String::new(),
        qstart: q.0,
        qend: q.1,
        reverse: false,
        r: r.to_ascii_uppercase(),
        a: a.to_ascii_uppercase(),
        paralog: plan.paralog,
    }
}

/// Turns the copy round: haplotype 2 has the other strand.
fn flip(c: &mut Copy) {
    let n = c.seq.len();
    c.seq = revcomp(&c.seq);
    for b in &mut c.blocks {
        b.q = (n - b.q.1, n - b.q.0);
        b.reverse = !b.reverse;
    }
    for t in &mut c.truth {
        (t.qstart, t.qend) = (n - t.qend, n - t.qstart);
        t.reverse = !t.reverse;
    }
}

/// The CIGAR (=/X) a short `cs` string describes.
fn cigar(cs: &str) -> String {
    let mut ops: Vec<(char, usize)> = Vec::new();
    let mut rest = cs;
    while let Some(op) = rest.chars().next() {
        let n = rest[1..].find([':', '*', '+', '-']).map_or(rest.len(), |i| i + 1);
        let arg = &rest[1..n];
        let (o, l) = match op {
            ':' => ('=', arg.parse().unwrap()),
            '*' => ('X', 1),
            '+' => ('I', arg.len()),
            _ => ('D', arg.len()),
        };
        match ops.last_mut() {
            Some((last, m)) if *last == o => *m += l,
            _ => ops.push((o, l)),
        }
        rest = &rest[n..];
    }
    ops.iter().map(|(o, l)| format!("{l}{o}")).collect()
}

pub fn simulate(seed: u64) -> Pair {
    let mut rng = Rng::new(seed);
    let rng = &mut rng;
    let mut chr1 = genome(rng, 300_000);
    chr1[20_000..20_100].fill(b'N');
    let chr2 = genome(rng, 200_000);
    let chr3 = genome(rng, 30_000);
    let tes: Vec<Vec<u8>> = [300, 900, 2500].iter().map(|&n| rng.seq(n)).collect();

    let plan = Plan { spacing: 100, same: Some((60_000, 110_000)), inversion: Some((180_000, 192_000)), tes: &tes, paralog: false };
    let one = mutate(rng, "h1_chr1", &chr1, (0, 300_000), &plan);
    let plan = Plan { spacing: 100, same: None, inversion: None, tes: &tes, paralog: false };
    let mut two = mutate(rng, "h1_chr2", &chr2, (0, 200_000), &plan);
    flip(&mut two);
    let plan = Plan { spacing: 30, same: None, inversion: None, tes: &tes, paralog: true };
    let dup = mutate(rng, "h1_chr2", &chr2, (70_000, 130_000), &plan);

    let mut pair = Pair { hap1: vec![], hap2: vec![], truth: vec![], paf: String::new() };
    let mut lines = Vec::new();
    for (name, c) in [("h2_chr1", one), ("h2_chr2", two), ("h2_dup", dup)] {
        for b in &c.blocks {
            let line = format!(
                "{name}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t60\ttp:A:P\tcg:Z:{}\tcs:Z:{}\n",
                c.seq.len(),
                b.q.0,
                b.q.1,
                if b.reverse { '-' } else { '+' },
                b.target,
                b.tlen,
                b.t.0,
                b.t.1,
                b.matches,
                b.columns,
                cigar(&b.cs),
                b.cs
            );
            lines.push((b.target.clone(), b.t.0, line));
        }
        pair.truth.extend(c.truth.into_iter().map(|t| Truth { query: name.into(), ..t }));
        pair.hap2.push((name.into(), c.seq));
    }
    lines.sort();
    pair.paf = lines.into_iter().map(|l| l.2).collect();
    pair.hap1 = vec![("h1_chr1".into(), chr1), ("h1_chr2".into(), chr2), ("h1_chr3".into(), chr3)];
    pair
}

pub fn fasta(seqs: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut o = Vec::new();
    for (n, s) in seqs {
        o.extend(format!(">{n}\n").bytes());
        for l in s.chunks(60) {
            o.extend(l);
            o.push(b'\n');
        }
    }
    o
}

pub fn truth_tsv(truth: &[Truth]) -> String {
    let mut o = String::from("kind\ttarget\tstart\tend\tref\talt\tquery\tqstart\tqend\tstrand\tcopy\n");
    let s = |b: &[u8]| if b.is_empty() { "-".to_string() } else { String::from_utf8_lossy(b).into_owned() };
    for t in truth {
        writeln!(
            o,
            "{:?}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            t.kind,
            t.target,
            t.start,
            t.end,
            s(&t.r),
            s(&t.a),
            t.query,
            t.qstart,
            t.qend,
            if t.reverse { '-' } else { '+' },
            if t.paralog { "paralog" } else { "allele" }
        )
        .unwrap();
    }
    o
}
