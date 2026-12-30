//! `paftools.js call` (minimap2): variants between an assembly and a
//! reference, from the parts of the reference covered by exactly one
//! alignment.
//!
//! The rules, the text and VCF output and the counts are those of
//! paftools.js 2.28 (its `call` is the same in 2.31), given its input sorted
//! as its usage says (`LC_ALL=C sort -k6,6 -k8,8n`, done here). An
//! alignment counts if it has at least [`Options::min_cov_len`] columns and
//! [`Options::min_mapq`], and is not secondary. Variants are called from
//! those of at least [`Options::min_var_len`], out of their `cs:Z:` tags,
//! and written if no other alignment that counts covers them.
//!
//! It differs where paftools.js is wrong:
//!
//! - **QSTRAND** in the VCF is the strand of the variant's own alignment.
//!   paftools.js writes that of the alignment it is reading when it prints
//!   the variant.
//! - **Coverage** is the most alignments over any base of the variant (for
//!   an insertion, over both bases beside it). paftools.js counts a later
//!   alignment only if it holds the whole variant, so it calls deletions
//!   that are partly covered twice; and what it counts for an insertion
//!   where another alignment ends depends on which of them came first.
//! - **An alignment without `cs:Z:`** covers what it covers. paftools.js
//!   leaves it out when it counts a variant's coverage, though not for the
//!   regions covered once.
//! - **An indel at the first base of a sequence** is written with the base
//!   after it, as the VCF specification has it, and an insertion after the
//!   last base with that base. paftools.js stops with an error at both.
//!
//! It also stops if the bases in the `cs:Z:` tags are not those of the
//! reference given.

use anyhow::{Context, Result, bail};
use mmat::paf::Record;
use mmft::Indexed;
use std::collections::VecDeque;
use std::io::Write;
use std::ops::Range;

/// The options of `paftools.js call`.
#[derive(Clone, Debug)]
pub struct Options {
    /// `-l`: the shortest alignment that counts as coverage
    pub min_cov_len: u64,
    /// `-L`: the shortest alignment variants are called from
    pub min_var_len: u64,
    /// `-q`: the lowest mapping quality
    pub min_mapq: u8,
    /// `-g`: indels from this long are counted as long (counts only)
    pub gap: u64,
    /// `-s`: the sample's name in the VCF
    pub sample: String,
}

impl Default for Options {
    fn default() -> Options {
        Options { min_cov_len: 10_000, min_var_len: 50_000, min_mapq: 5, gap: 50, sample: "sample".into() }
    }
}

/// Indels from this long have a class of their own in the counts.
const LONG: u64 = 1000;

/// What was called.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Counts {
    /// reference bases covered by exactly one alignment
    pub once: u64,
    /// transitions (A with G, C with T)
    pub ts: u64,
    /// transversions
    pub tv: u64,
    /// deletions by length: 1 bp, 2 bp, 3 to -g, -g to 1,000, 1,000 or more
    pub del: [u64; 5],
    /// insertions, by the same lengths
    pub ins: [u64; 5],
    /// alignments long enough to call from, but without a `cs:Z:` tag
    pub no_cs: u64,
}

impl Counts {
    /// The lines `paftools.js call` prints on stderr.
    pub fn report(&self, gap: u64) -> String {
        let mut o = format!(
            "{} reference bases covered by exactly one contig\n{} substitutions; ts/tv = {}\n",
            self.once,
            self.ts + self.tv,
            to_fixed3(self.ts, self.tv)
        );
        let size = ["1bp".to_string(), "2bp".into(), format!("[3,{gap})"), format!("[{gap},{LONG})"), format!(">={LONG}")];
        for (i, s) in size.iter().enumerate() {
            o += &format!("{} {s} deletions\n{} {s} insertions\n", self.del[i], self.ins[i]);
        }
        o
    }

    fn add(&mut self, v: &Var, gap: u64) {
        let class = |n: usize| match n as u64 {
            1 => 0,
            2 => 1,
            n if n < gap => 2,
            n if n < LONG => 3,
            _ => 4,
        };
        match (v.r, v.a) {
            ("-", a) => self.ins[class(a.len())] += 1,
            (r, "-") => self.del[class(r.len())] += 1,
            (r, a) => match (r.to_ascii_lowercase().as_str(), a.to_ascii_lowercase().as_str()) {
                ("a", "g") | ("g", "a") | ("c", "t") | ("t", "c") => self.ts += 1,
                _ => self.tv += 1,
            },
        }
    }
}

/// `(a / b).toFixed(3)`, as JavaScript writes it.
fn to_fixed3(a: u64, b: u64) -> String {
    match (a, b) {
        (0, 0) => "NaN".into(),
        (_, 0) => "Infinity".into(),
        _ => {
            let x = a as f64 / b as f64;
            // an exact tie (an odd number of sixteenths) goes up, where Rust rounds to even
            let tie = (x * 16.0).fract() == 0.0 && (x * 16.0) % 2.0 == 1.0;
            format!("{:.3}", if tie { x + 1e-6 } else { x })
        }
    }
}

struct Aln {
    line: String,
    r: Record,
    cs: Option<Range<usize>>,
}

/// The alignments that count, in paftools.js's order.
pub struct Input {
    alns: Vec<Aln>,
    /// alignments read
    pub read: u64,
}

impl Input {
    /// Reads the PAF `path` (`-` for stdin), plain or compressed.
    ///
    /// # Errors
    ///
    /// If the file cannot be read, or a line is not PAF.
    pub fn read(path: &std::path::Path, threads: usize, opts: &Options) -> Result<Input> {
        let mut alns = Vec::new();
        let mut read = 0;
        crate::paf::read(path, threads, |mut r, line| {
            read += 1;
            let (mut cs, mut tp, mut s1, mut s2) = (None, None, false, false);
            let mut at = line.len() - r.tags.iter().map(|t| t.len() + 1).sum::<usize>();
            for t in &r.tags {
                at += 1;
                match t.get(..5) {
                    Some("cs:Z:") => cs = Some(at + 5..at + t.len()),
                    Some("tp:A:") => tp = Some(t[5..].to_string()),
                    Some("s1:i:") => s1 = true,
                    Some("s2:i:") => s2 = true,
                    _ => {}
                }
                at += t.len();
            }
            let secondary = (s1 && !s2) || matches!(tp.as_deref(), Some("S" | "i"));
            if r.block_len >= opts.min_cov_len && r.mapq >= opts.min_mapq && !secondary {
                r.tags = Vec::new();
                alns.push(Aln { line: line.to_string(), r, cs });
            }
            Ok(())
        })?;
        // sort -k6,6 -k8,8n, then by the whole line
        alns.sort_by(|a, b| (&a.r.target, a.r.target_start, &a.line).cmp(&(&b.r.target, b.r.target_start, &b.line)));
        Ok(Input { alns, read })
    }
}

/// A variant waiting to be written.
struct Var<'a> {
    start: u64,
    end: u64,
    cov: usize,
    r: &'a str,
    a: &'a str,
    q: (u64, u64),
    from: &'a Record,
}

/// Where the alignments of one target start and end, each in order.
struct Depth {
    starts: Vec<u64>,
    ends: Vec<u64>,
}

impl Depth {
    fn new(alns: &[Aln]) -> Depth {
        // an alignment of no target bases covers nothing
        let some = || alns.iter().map(|a| &a.r).filter(|r| r.target_end > r.target_start);
        let mut ends: Vec<u64> = some().map(|r| r.target_end).collect();
        ends.sort_unstable();
        Depth { starts: some().map(|r| r.target_start).collect(), ends }
    }

    /// The alignments over base `p`.
    fn at(&self, p: u64) -> usize {
        self.starts.partition_point(|&s| s <= p) - self.ends.partition_point(|&e| e <= p)
    }

    /// The coverage of a variant at `s..e` called from `own`, itself included.
    fn of(&self, s: u64, e: u64, own: &Record) -> usize {
        if s == e {
            let over = self.starts.partition_point(|&x| x < s) - self.ends.partition_point(|&x| x <= s);
            return over + usize::from(!(own.target_start < s && s < own.target_end));
        }
        // it can only rise where an alignment starts
        let (i, j) = (self.starts.partition_point(|&x| x <= s), self.starts.partition_point(|&x| x < e));
        self.starts[i..j].iter().map(|&x| self.at(x)).fold(self.at(s), usize::max)
    }
}

/// The parts of a `cs` string: the operation, and what follows it.
fn cs_ops(cs: &str) -> impl Iterator<Item = Result<(u8, &str)>> {
    let mut rest = cs;
    std::iter::from_fn(move || {
        let op = *rest.as_bytes().first()?;
        let n = 1 + rest.bytes().skip(1).take_while(u8::is_ascii_alphanumeric).count();
        let arg = rest.get(1..n)?;
        let good = match op {
            b':' => !arg.is_empty() && arg.bytes().all(|c| c.is_ascii_digit()),
            b'*' => arg.len() == 2 && arg.bytes().all(|c| c.is_ascii_alphabetic()),
            b'=' | b'+' | b'-' => !arg.is_empty() && arg.bytes().all(|c| c.is_ascii_alphabetic()),
            _ => false,
        };
        if !good {
            return Some(Err(anyhow::anyhow!("cs:Z: has '{}', which is not an operation of a genome alignment", rest.chars().take(20).collect::<String>())));
        }
        rest = &rest[n..];
        Some(Ok((op, arg)))
    })
}

/// Writes the variants of `input` to `out`: as VCF if there is a
/// `reference`, else as text (`R`, a stretch covered once, and `V`, a
/// variant).
///
/// # Errors
///
/// If `out` cannot be written, the reference cannot be read, or its bases or
/// sequences are not those of the PAF.
///
/// # Examples
///
/// ```
/// use mmhap::paftools::{Input, Options, call};
///
/// let paf = std::env::temp_dir().join(format!("mmhap-doc-{}.paf", std::process::id()));
/// std::fs::write(&paf, "h2\t100\t0\t100\t+\th1\t100\t0\t100\t99\t100\t60\tcs:Z::49*ag:50\n")?;
/// let opts = Options { min_cov_len: 50, min_var_len: 50, ..Options::default() };
/// let mut out = Vec::new();
/// let n = call(&Input::read(&paf, 1, &opts)?, None, &opts, &mut out)?;
/// assert_eq!((n.once, n.ts, n.tv), (100, 1, 0));
/// assert!(String::from_utf8(out)?.contains("V\th1\t49\t50\t"));
/// # std::fs::remove_file(&paf)?;
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn call(input: &Input, reference: Option<&Indexed>, opts: &Options, out: &mut dyn Write) -> Result<Counts> {
    let mut n = Counts::default();
    if let Some(f) = reference {
        writeln!(out, "##fileformat=VCFv4.1")?;
        for e in &f.fai.entries {
            writeln!(out, "##contig=<ID={},length={}>", String::from_utf8_lossy(&e.name), e.len)?;
        }
        write!(
            out,
            "##INFO=<ID=QNAME,Number=1,Type=String,Description=\"Query name\">\n\
             ##INFO=<ID=QSTART,Number=1,Type=Integer,Description=\"Query start\">\n\
             ##INFO=<ID=QSTRAND,Number=1,Type=String,Description=\"Query strand\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
            opts.sample
        )?;
    }
    // the stretch covered once so far: target, start, end, and whether it counts
    let mut once: Option<(&str, u64, u64, bool)> = None;
    // paftools.js writes a target's last variants after it has met the next
    // target's first alignment, and so after the target's last R line
    let mut waiting: VecDeque<Var> = VecDeque::new();
    let mut seq = Vec::new();
    for group in input.alns.chunk_by(|a, b| a.r.target == b.r.target) {
        let target = group[0].r.target.as_str();
        let depth = Depth::new(group);
        for (i, a) in group.iter().enumerate() {
            let r = &a.r;
            let (x, end) = (r.target_start, r.target_end);
            let counted = r.block_len >= opts.min_var_len;
            // the stretches covered once
            let mut emit = |c: &str, s: u64, e: u64| -> Result<()> {
                n.once += e - s;
                if reference.is_none() {
                    writeln!(out, "R\t{c}\t{s}\t{e}")?;
                }
                Ok(())
            };
            once = match once {
                Some((c, s, e, k)) if c == target && x < e => {
                    if end > e {
                        if k && x > s {
                            emit(c, s, x)?;
                        }
                        Some((c, e, end, counted))
                    } else if end > s {
                        if k && x > s {
                            emit(c, s, x)?;
                        }
                        Some((c, end, e, k))
                    } else {
                        once
                    }
                }
                last => {
                    if let Some((c, s, e, true)) = last
                        && e > s
                    {
                        emit(c, s, e)?;
                    }
                    Some((target, x, end, counted))
                }
            };
            // the variants before this alignment
            while let Some(v) = waiting.front() {
                if i > 0 && v.end > x {
                    break;
                }
                write_var(v, reference, &seq, opts, &mut n, out)?;
                waiting.pop_front();
            }
            if i == 0
                && let Some(f) = reference
            {
                seq.clear();
                if let Some(e) = f.entry(target.as_bytes()) {
                    if e.len != r.target_len {
                        bail!("{target} has {} bases in the PAF and {} in the reference", r.target_len, e.len);
                    }
                    f.fetcher()?.fetch(e, 0, e.len, &mut seq)?;
                    seq.make_ascii_uppercase();
                } else {
                    bail!("{target}, a target in the PAF, is not in the reference");
                }
            }
            if !counted {
                continue;
            }
            let Some(cs) = &a.cs else {
                n.no_cs += 1;
                continue;
            };
            let at = || format!("the alignment of {} with {target}:{}-{}", r.query, x + 1, end);
            walk(r, &a.line[cs.clone()], &depth, reference.is_some().then_some(&seq[..]), &mut waiting).with_context(at)?;
        }
    }
    if let Some((c, s, e, true)) = once
        && e > s
    {
        n.once += e - s;
        if reference.is_none() {
            writeln!(out, "R\t{c}\t{s}\t{e}")?;
        }
    }
    for v in &waiting {
        write_var(v, reference, &seq, opts, &mut n, out)?;
    }
    Ok(n)
}

/// Queues the variants of the alignment `r`, whose `cs` this is.
fn walk<'a>(r: &'a Record, cs: &'a str, depth: &Depth, seq: Option<&[u8]>, to: &mut VecDeque<Var<'a>>) -> Result<()> {
    let mut x = r.target_start;
    // how far along the query, from the end the target's strand starts at
    let mut done = 0;
    let q = |done: u64, l: u64| if r.reverse { (r.query_end - done - l, r.query_end - done) } else { (r.query_start + done, r.query_start + done + l) };
    let (tlen, qlen) = (r.target_end - r.target_start, r.query_end - r.query_start);
    for op in cs_ops(cs) {
        let (op, arg) = op?;
        let l = if op == b':' { arg.parse().context("cs:Z: has a run that is too long")? } else { arg.len() as u64 };
        let (dt, dq) = match op {
            b'*' => (1, 1),
            b'+' => (0, l),
            b'-' => (l, 0),
            _ => (l, l),
        };
        if x - r.target_start + dt > tlen || done + dq > qlen {
            bail!("cs:Z: goes past the alignment's ends");
        }
        if let Some(seq) = seq {
            let have = &seq[x as usize..(x + dt) as usize];
            let says = match op {
                b'*' => &arg[..1],
                b'-' | b'=' => arg,
                _ => "",
            };
            // an N in the tag is any ambiguous base (minimap2 writes them all as n)
            if !says.bytes().zip(have).all(|(a, b)| a.eq_ignore_ascii_case(b) || a.eq_ignore_ascii_case(&b'N') && !b"ACGT".contains(b)) {
                bail!("cs:Z: and the reference have different bases at {}:{}: is this the FASTA that was aligned?", r.target, x + 1);
            }
        }
        let mut push = |start, end, a, b, q| to.push_back(Var { start, end, cov: depth.of(start, end, r), r: a, a: b, q, from: r });
        match op {
            // no SNP at an ambiguous base
            b'*' if arg.bytes().all(|c| b"acgtACGT".contains(&c)) => push(x, x + 1, &arg[..1], &arg[1..], q(done, 1)),
            b'+' => push(x, x, "-", arg, q(done, l)),
            // a deletion is between two query bases
            b'-' => push(x, x + l, arg, "-", q(done, 0)),
            _ => {}
        }
        x += dt;
        done += dq;
    }
    if x != r.target_end || done != qlen {
        bail!("cs:Z: covers {} target and {done} query bases, and the alignment {tlen} and {qlen}", x - r.target_start);
    }
    Ok(())
}

fn write_var(v: &Var, reference: Option<&Indexed>, seq: &[u8], opts: &Options, n: &mut Counts, out: &mut dyn Write) -> Result<()> {
    let r = v.from;
    let strand = if r.reverse { '-' } else { '+' };
    if v.cov == 1 {
        n.add(v, opts.gap);
    }
    if reference.is_none() {
        writeln!(
            out,
            "V\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{strand}",
            r.target, v.start, v.end, v.cov, r.mapq, v.r, v.a, r.query, v.q.0, v.q.1
        )?;
        return Ok(());
    }
    if v.cov != 1 {
        return Ok(());
    }
    let bases = |s: &str| if s == "-" { String::new() } else { s.to_ascii_uppercase() };
    let (mut rf, mut alt, mut pos) = (bases(v.r), bases(v.a), v.start + 1);
    if rf.is_empty() || alt.is_empty() {
        if v.start > 0 {
            pos = v.start;
            let b = seq[v.start as usize - 1] as char;
            rf.insert(0, b);
            alt.insert(0, b);
        } else if let Some(&b) = seq.get(v.end as usize) {
            rf.push(b as char);
            alt.push(b as char);
        } else {
            bail!("all of {} is deleted: a VCF record has no base to put it beside", r.target);
        }
    }
    writeln!(out, "{}\t{pos}\t.\t{rf}\t{alt}\t{}\t.\tQNAME={};QSTART={};QSTRAND={strand}\tGT\t1/1", r.target, r.mapq, r.query, v.q.0 + 1)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values from JavaScript (node 22).
    #[test]
    fn ratios_are_written_as_javascript_writes_them() {
        assert_eq!(to_fixed3(0, 0), "NaN");
        assert_eq!(to_fixed3(3, 0), "Infinity");
        assert_eq!(to_fixed3(1, 16), "0.063");
        assert_eq!(to_fixed3(3, 16), "0.188");
        assert_eq!(to_fixed3(2, 3), "0.667");
        assert_eq!(to_fixed3(5, 1), "5.000");
    }
}
