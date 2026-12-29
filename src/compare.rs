//! Two haplotypes compared over a PAF: which alignments are allelic
//! ([`mmat::net`]), the differences along them ([`crate::call`]), and what
//! each window and the genome add up to.
//!
//! **Callable** bases are those of haplotype 1 aligned with a base of
//! haplotype 2, both A, C, G or T. Rates are per callable base: sequence
//! that is not aligned, or is deleted in haplotype 2, is not counted as
//! identical.

use crate::call::{self, Edit, Kind, is_acgt};
use crate::support::{self, Depth, Reads, Verdict};
use anyhow::{Context, Result, bail};
use mmat::net::{NetOptions, Piece, net};
use mmat::{Alignment, Span};
use mmft::Indexed;
use mmvt::{Header, Number, Record, Type, Writer, WriterOpts};
use rayon::prelude::*;
use std::ops::AddAssign;
use std::path::Path;

#[derive(Clone, Debug)]
pub struct Options {
    pub net: NetOptions,
    /// window length
    pub window: u64,
    /// the sample's name in the VCF
    pub sample: String,
    pub threads: usize,
}

impl Default for Options {
    fn default() -> Options {
        Options { net: NetOptions::default(), window: 100_000, sample: "sample".into(), threads: 1 }
    }
}

/// The alignments of a PAF, their sequences numbered as in the FASTA indexes.
pub fn read_paf(paf: &Path, hap1: &Indexed, hap2: &Indexed, threads: usize) -> Result<Vec<Alignment>> {
    let mut alns = Vec::new();
    crate::paf::read(paf, threads, |r, _| {
        let find = |name: &str, len: u64, f: &Indexed, which: &str, other: &Indexed| {
            let Some(i) = f.fai.get(name.as_bytes()) else {
                let swapped = other.fai.get(name.as_bytes()).is_some();
                bail!(
                    "{name} is not in {which}{}",
                    if swapped { "; it is in the other: the PAF must have haplotype 2 as the query and haplotype 1 as the target" } else { "" }
                );
            };
            let have = f.fai.entries[i].len;
            if have != len {
                bail!("{name} has {len} bases in the PAF and {have} in {which}");
            }
            Ok(i)
        };
        let t = find(&r.target, r.target_len, hap1, "haplotype 1", hap2)?;
        let q = find(&r.query, r.query_len, hap2, "haplotype 2", hap1)?;
        alns.push(r.alignment(q, t)?);
        Ok(())
    })?;
    if alns.is_empty() {
        bail!("{} has no alignments", paf.display());
    }
    Ok(alns)
}

/// One allelic alignment, or part of one.
#[derive(Clone, Debug)]
pub struct Block {
    /// from 1, along haplotype 1
    pub id: usize,
    pub target: Span,
    pub query: Span,
    pub reverse: bool,
    /// the rank of its chain, best first, from 1
    pub chain: usize,
    pub n: Tally,
}

/// The six SNP classes, haplotype 1's base first, on the strand where it is
/// C or T.
pub const CLASSES: [&str; 6] = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"];
/// The smallest indel of each size class.
pub const SIZES: [usize; 5] = [1, 2, 3, 50, 1000];
const SIZE_NAMES: [&str; 5] = ["1bp", "2bp", "3-49bp", "50-999bp", "1000bp+"];

/// Counts over a stretch of haplotype 1.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Tally {
    pub callable: u64,
    pub snps: u64,
    pub insertions: u64,
    pub deletions: u64,
    pub complex: u64,
    pub reads: ReadTally,
}

/// What the reads' k-mers say ([`crate::support`]), if there are any.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReadTally {
    /// SNPs, by verdict: confirmed, unseen, multi, unknown
    pub snps: [u64; 4],
    /// the same for indels and complex variants
    pub indels: [u64; 4],
    /// k-mers looked up that both haplotypes have, and those of them on each
    /// haplotype once
    pub shared: u64,
    pub shared_once: u64,
}

impl AddAssign for Tally {
    fn add_assign(&mut self, o: Tally) {
        self.callable += o.callable;
        self.snps += o.snps;
        self.insertions += o.insertions;
        self.deletions += o.deletions;
        self.complex += o.complex;
        let (a, b) = (&mut self.reads, o.reads);
        a.snps.iter_mut().zip(b.snps).for_each(|(a, b)| *a += b);
        a.indels.iter_mut().zip(b.indels).for_each(|(a, b)| *a += b);
        a.shared += b.shared;
        a.shared_once += b.shared_once;
    }
}

/// Counts over the genome.
#[derive(Clone, Debug, Default)]
pub struct Summary {
    pub hap1_bases: u64,
    pub hap2_bases: u64,
    /// alignments read, blocks kept, and the bases of each haplotype in them
    pub alignments: usize,
    pub blocks: usize,
    pub hap1_aligned: u64,
    pub hap2_aligned: u64,
    pub n: Tally,
    pub classes: [u64; 6],
    /// transitions where either haplotype has a CpG
    pub cpg_ts: u64,
    pub ins_sizes: [u64; 5],
    pub del_sizes: [u64; 5],
    pub ins_bases: u64,
    pub del_bases: u64,
    /// indels left out: they hold a base that is not A, C, G, T or N
    pub ambiguous: u64,
    /// VCF records written
    pub records: u64,
    /// indels at the start of their block that `bcftools norm` would move
    /// left out of it
    pub at_edge: u64,
    /// the k-mers' length and the reads' depth, if there are reads
    pub reads: Option<(usize, Depth)>,
}

/// The names of the verdicts, in [`ReadTally`]'s order.
pub const VERDICTS: [&str; 4] = ["confirmed", "unseen", "multi", "unknown"];

impl ReadTally {
    /// Confirmed SNPs per kb of the callable sequence that is there once in
    /// each haplotype, as far as the shared k-mers show it.
    fn per_kb(&self, callable: u64) -> String {
        let once = callable as f64 * self.shared_once as f64 / self.shared.max(1) as f64;
        if once == 0.0 { "NA".into() } else { format!("{:.4}", self.snps[0] as f64 * 1000.0 / once) }
    }

    const HEADER: &str = "\tsnps_confirmed\tsnps_unseen\tsnps_multi\tsnps_unknown\tshared_kmers\tshared_kmers_single_copy";

    fn cells(&self) -> String {
        let [a, b, c, d] = self.snps;
        format!("\t{a}\t{b}\t{c}\t{d}\t{}\t{}", self.shared, self.shared_once)
    }
}

fn per_kb(n: u64, callable: u64) -> String {
    if callable == 0 { "NA".into() } else { format!("{:.4}", n as f64 * 1000.0 / callable as f64) }
}

impl Summary {
    pub fn transitions(&self) -> u64 {
        self.classes[2] + self.classes[4]
    }

    /// `summary.tsv`, without its provenance line.
    pub fn table(&self) -> String {
        let mut o = String::from("measure\tvalue\n");
        let mut row = |k: &str, v: String| o += &format!("{k}\t{v}\n");
        let n = &self.n;
        let ratio = |a: u64, b: u64, d: usize| if b == 0 { "NA".into() } else { format!("{:.d$}", a as f64 / b as f64) };
        row("hap1_bases", self.hap1_bases.to_string());
        row("hap2_bases", self.hap2_bases.to_string());
        row("alignments_read", self.alignments.to_string());
        row("blocks", self.blocks.to_string());
        row("hap1_bases_in_blocks", self.hap1_aligned.to_string());
        row("hap2_bases_in_blocks", self.hap2_aligned.to_string());
        row("callable_bases", n.callable.to_string());
        row("callable_fraction_of_hap1", ratio(n.callable, self.hap1_bases, 4));
        row("snps", n.snps.to_string());
        row("snps_per_kb", per_kb(n.snps, n.callable));
        let ts = self.transitions();
        row("transitions", ts.to_string());
        row("transversions", (n.snps - ts).to_string());
        row("ts_tv", ratio(ts, n.snps - ts, 3));
        row("transitions_at_cpg", self.cpg_ts.to_string());
        for (c, k) in CLASSES.iter().zip(self.classes) {
            row(&format!("snps_{c}"), k.to_string());
        }
        let indels = n.insertions + n.deletions;
        row("indels", indels.to_string());
        row("indels_per_kb", per_kb(indels, n.callable));
        row("insertions", n.insertions.to_string());
        row("deletions", n.deletions.to_string());
        for (s, (i, d)) in SIZE_NAMES.iter().zip(self.ins_sizes.iter().zip(self.del_sizes)) {
            row(&format!("insertions_{s}"), i.to_string());
            row(&format!("deletions_{s}"), d.to_string());
        }
        row("inserted_bases", self.ins_bases.to_string());
        row("deleted_bases", self.del_bases.to_string());
        row("complex", n.complex.to_string());
        row("indels_held_at_block_start", self.at_edge.to_string());
        row("indels_left_out_ambiguous", self.ambiguous.to_string());
        if let Some((k, d)) = self.reads {
            let r = &n.reads;
            row("kmer_length", k.to_string());
            row("kmer_depth_one_copy", format!("{:.1}", d.one));
            for (name, v) in [("snps", r.snps), ("indels", r.indels)] {
                for (verdict, v) in VERDICTS.iter().zip(v) {
                    row(&format!("{name}_{verdict}"), v.to_string());
                }
            }
            row("shared_kmers", r.shared.to_string());
            row("shared_kmers_single_copy", r.shared_once.to_string());
            row("snps_per_kb_single_copy", r.per_kb(n.callable));
        }
        o
    }

    fn add(&mut self, o: &Summary) {
        self.hap1_aligned += o.hap1_aligned;
        self.hap2_aligned += o.hap2_aligned;
        self.n += o.n;
        self.cpg_ts += o.cpg_ts;
        self.ins_bases += o.ins_bases;
        self.del_bases += o.del_bases;
        self.ambiguous += o.ambiguous;
        self.at_edge += o.at_edge;
        for (a, b) in [(&mut self.ins_sizes, &o.ins_sizes), (&mut self.del_sizes, &o.del_sizes)] {
            a.iter_mut().zip(b).for_each(|(a, b)| *a += b);
        }
        self.classes.iter_mut().zip(o.classes).for_each(|(a, b)| *a += b);
    }
}

/// The class of a SNP, an index into [`CLASSES`].
fn class(a: u8, b: u8) -> usize {
    match (a, b) {
        (b'C', b'A') | (b'G', b'T') => 0,
        (b'C', b'G') | (b'G', b'C') => 1,
        (b'C', b'T') | (b'G', b'A') => 2,
        (b'T', b'A') | (b'A', b'T') => 3,
        (b'T', b'C') | (b'A', b'G') => 4,
        _ => 5,
    }
}

/// A block, its sequences and its edits.
struct Called {
    block: Block,
    t: Vec<u8>,
    q: Vec<u8>,
    edits: Vec<Edit>,
    /// the windows it touches, from this one
    first: usize,
    windows: Vec<Tally>,
    sum: Summary,
}

struct Fetch {
    hap1: mmft::io::fai::Fetcher,
    hap2: mmft::io::fai::Fetcher,
}

/// The reverse complement, in place; anything but A, C, G and T as it is.
fn revcomp(s: &mut [u8]) {
    s.reverse();
    for b in s {
        *b = match *b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        };
    }
}

/// A block's two stretches, haplotype 2's on haplotype 1's strand, and the
/// differences between them.
fn block_edits(p: &Piece, hap1: &Indexed, hap2: &Indexed, f: &mut Fetch) -> Result<(Vec<u8>, Vec<u8>, Vec<Edit>)> {
    let a = &p.aln;
    let (te, qe) = (&hap1.fai.entries[a.target.seq], &hap2.fai.entries[a.query.seq]);
    let (mut t, mut q) = (Vec::new(), Vec::new());
    f.hap1.fetch(te, a.target.start, a.target.end, &mut t).context("haplotype 1")?;
    f.hap2.fetch(qe, a.query.start, a.query.end, &mut q).context("haplotype 2")?;
    t.make_ascii_uppercase();
    q.make_ascii_uppercase();
    if a.reverse {
        revcomp(&mut q);
    }
    let at = || {
        let name = |e: &mmft::io::fai::Entry| String::from_utf8_lossy(&e.name).into_owned();
        format!(
            "the alignment of {}:{}-{} with {}:{}-{}",
            name(qe),
            a.query.start + 1,
            a.query.end,
            name(te),
            a.target.start + 1,
            a.target.end
        )
    };
    let path = a.path().context("an alignment has no path")?;
    let edits = call::edits(&t, &q, path).with_context(at)?;
    Ok((t, q, edits))
}

fn call_block(
    p: &Piece,
    id: usize,
    hap1: &Indexed,
    hap2: &Indexed,
    f: &mut Fetch,
    window: u64,
    reads: Option<(&support::Block, Depth)>,
) -> Result<Called> {
    let a = &p.aln;
    let (t, q, edits) = block_edits(p, hap1, hap2, f)?;
    let t0 = a.target.start;
    let first = (t0 / window) as usize;
    let mut windows = vec![Tally::default(); ((a.target.end.max(t0 + 1) - 1) / window) as usize - first + 1];
    let win = |i: usize| ((t0 + i as u64) / window) as usize - first;
    let mut sum = Summary { hap1_aligned: t.len() as u64, hap2_aligned: q.len() as u64, ..Default::default() };
    // between two edits the bases are the same
    let same = |mut i: usize, end: usize, windows: &mut [Tally]| {
        while i < end {
            let w = win(i);
            let stop = end.min(((w + first + 1) as u64 * window - t0) as usize);
            windows[w].callable += t[i..stop].iter().filter(|&&b| is_acgt(b)).count() as u64;
            i = stop;
        }
    };
    let mut i = 0;
    let verdict = |n: usize| reads.map(|(b, d)| d.verdict(b.alleles[n]) as usize);
    for (n, e) in edits.iter().enumerate() {
        same(i, e.t, &mut windows);
        i = e.t + e.tl;
        let w = &mut windows[win(e.t.min(t.len() - 1))];
        let size = |n: usize| SIZES.iter().rposition(|&s| n >= s).unwrap_or(0);
        match e.kind(&t, &q) {
            Kind::Unknown => {}
            Kind::Snp => {
                w.callable += 1;
                w.snps += 1;
                if let Some(v) = verdict(n) {
                    w.reads.snps[v] += 1;
                }
                let (a, b) = (t[e.t], q[e.q]);
                let c = class(a, b);
                sum.classes[c] += 1;
                // C/T before a G, or G/A after a C
                let cpg = match a {
                    b'C' | b'T' => t.get(e.t + 1) == Some(&b'G'),
                    _ => e.t > 0 && t[e.t - 1] == b'C',
                };
                sum.cpg_ts += u64::from(cpg && (c == 2 || c == 4));
            }
            k => {
                if !writable(e, &t, &q) {
                    sum.ambiguous += 1;
                    continue;
                }
                sum.at_edge += u64::from(e.could_leave(&t, &q));
                if let Some(v) = verdict(n) {
                    w.reads.indels[v] += 1;
                }
                match k {
                    Kind::Insertion => {
                        w.insertions += 1;
                        sum.ins_sizes[size(e.ql)] += 1;
                        sum.ins_bases += e.ql as u64;
                    }
                    Kind::Deletion => {
                        w.deletions += 1;
                        sum.del_sizes[size(e.tl)] += 1;
                        sum.del_bases += e.tl as u64;
                    }
                    _ => w.complex += 1,
                }
            }
        }
    }
    same(i, t.len(), &mut windows);
    if let Some((b, d)) = reads {
        for &(at, c) in &b.shared {
            let r = &mut windows[win(at as usize)].reads;
            r.shared += 1;
            r.shared_once += u64::from(d.two_copies(c));
        }
    }
    for w in &windows {
        sum.n += *w;
    }
    let block = Block { id, target: a.target, query: a.query, reverse: a.reverse, chain: p.chain + 1, n: sum.n };
    Ok(Called { block, t, q, edits, first, windows, sum })
}

/// Whether VCF can hold the alleles: A, C, G, T and N.
fn writable(e: &Edit, t: &[u8], q: &[u8]) -> bool {
    let from = e.t.saturating_sub(1);
    t[from..e.t + e.tl].iter().chain(&q[e.q..e.q + e.ql]).all(|&b| is_acgt(b) || b == b'N')
}

/// Where the outputs go.
pub struct Outputs<'a> {
    /// the VCF (`.gz`: BGZF)
    pub vcf: &'a Path,
    /// the VCF's provenance line
    pub provenance: Option<String>,
}

/// What a run gives besides the VCF.
pub struct Comparison {
    pub summary: Summary,
    pub blocks: Vec<Block>,
    /// for each sequence of haplotype 1, its windows
    pub windows: Vec<Vec<Tally>>,
}

/// Calls the differences along the allelic ones of `alns`, writes the VCF,
/// and gives the counts. With the reads' k-mers, each difference is checked
/// against them.
pub fn compare(alns: Vec<Alignment>, hap1: &Indexed, hap2: &Indexed, reads: Option<&Reads>, opts: &Options, out: &Outputs) -> Result<Comparison> {
    if opts.window == 0 {
        bail!("windows must be at least 1 base long");
    }
    let mut sum = Summary {
        hap1_bases: hap1.fai.entries.iter().map(|e| e.len).sum(),
        hap2_bases: hap2.fai.entries.iter().map(|e| e.len).sum(),
        alignments: alns.len(),
        ..Default::default()
    };
    let mut kept = net(&alns, &opts.net)?.kept;
    drop(alns);
    kept.retain(|p| !p.aln.target.is_empty() && !p.aln.query.is_empty());
    kept.sort_by_key(|p| (p.aln.target.seq, p.aln.target.start));
    sum.blocks = kept.len();

    let pool = rayon::ThreadPoolBuilder::new().num_threads(opts.threads).build()?;
    let support = reads.map(|r| look_up(&kept, hap1, hap2, r, opts.threads, &pool)).transpose()?;
    sum.reads = support.as_ref().zip(reads).map(|((_, d), r)| (r.k(), *d));

    let mut h = Header::new();
    if let Some(l) = &out.provenance {
        h.provenance(l)?;
    }
    h.contigs_from(hap1)?;
    let ids: Vec<u32> = hap1.fai.entries.iter().map(|e| h.contig_id(&String::from_utf8_lossy(&e.name)).context("contig")).collect::<Result<_>>()?;
    let k_name = h.info("H2NAME", Number::Count(1), Type::String, "Haplotype 2 sequence")?;
    let k_pos = h.info("H2POS", Number::Count(1), Type::Integer, "Haplotype 2 position, from 1 on its forward strand, where the stretch aligned with ALT starts")?;
    let k_strand = h.info("H2STRAND", Number::Count(1), Type::String, "Strand of haplotype 2 that ALT is on")?;
    let k_block = h.info("BLOCK", Number::Count(1), Type::Integer, "Alignment block, a line of blocks.tsv")?;
    let checks = match &support {
        None => None,
        Some((_, d)) => Some((
            h.info("KC1", Number::Count(1), Type::Integer, "Times the reads hold haplotype 1's allele: the k-mer across it")?,
            h.info("KC2", Number::Count(1), Type::Integer, "Times the reads hold haplotype 2's allele: the k-mer across it")?,
            h.filter("unseen", &format!("An allele's k-mer is in the reads fewer than {:.1} times", d.least()))?,
            h.filter("multi", &format!("An allele's k-mer is in the reads {:.1} times or more: over one copy", d.many()))?,
            h.filter("nokmer", "No k-mer tells the alleles apart")?,
        )),
    };
    let gt = h.std_format("GT")?;
    h.sample(&opts.sample)?;
    // no reference: the records are normalised already, and normalising by the
    // reference alone could move one out of its block, over another's
    let wopts = WriterOpts { threads: opts.threads, ..Default::default() };
    let mut w = Writer::create(out.vcf, h, &wopts)?;

    let mut windows: Vec<Vec<Tally>> = hap1.fai.entries.iter().map(|e| vec![Tally::default(); e.len.div_ceil(opts.window) as usize]).collect();
    let mut blocks = Vec::with_capacity(kept.len());
    let (mut rec, mut alt) = (Record::new(), Vec::new());
    let mut id = 0;
    for contig in kept.chunk_by(|a, b| a.aln.target.seq == b.aln.target.seq) {
        // some blocks at a time, so that their sequence stays within bounds
        for part in batches(contig, 256 << 20) {
            let called: Vec<Called> = pool.install(|| {
                part.par_iter()
                    .enumerate()
                    .map_init(
                        || Ok::<_, anyhow::Error>(Fetch { hap1: hap1.fetcher()?, hap2: hap2.fetcher()? }),
                        |f, (i, p)| {
                            let f = f.as_mut().map_err(|e| anyhow::anyhow!("{e:#}"))?;
                            let r = support.as_ref().map(|(b, d)| (&b[id + i], *d));
                            call_block(p, id + i + 1, hap1, hap2, f, opts.window, r)
                        },
                    )
                    .collect::<Result<_>>()
            })?;
            id += part.len();
            for c in called {
                let b = &c.block;
                let name = &hap2.fai.entries[b.query.seq].name;
                for (n, e) in c.edits.iter().enumerate() {
                    let kind = e.kind(&c.t, &c.q);
                    if kind == Kind::Unknown || (kind != Kind::Snp && !writable(e, &c.t, &c.q)) {
                        continue;
                    }
                    // an indel is written with the base before it: haplotype 1's, also
                    // where that base is a SNP, which has its own record
                    let pad = usize::from(matches!(kind, Kind::Insertion | Kind::Deletion));
                    let rf = &c.t[e.t - pad..e.t + e.tl];
                    alt.clear();
                    alt.extend_from_slice(&c.t[e.t - pad..e.t]);
                    alt.extend_from_slice(&c.q[e.q..e.q + e.ql]);
                    rec.clear();
                    rec.set_pos(ids[b.target.seq], b.target.start + (e.t - pad) as u64 + 1);
                    rec.set_alleles(rf, &[&alt[..]])?;
                    rec.info_str(k_name, name)?;
                    let q0 = if b.reverse { b.query.end - (e.q + e.ql) as u64 } else { b.query.start + (e.q - pad) as u64 };
                    rec.info_int(k_pos, i32::try_from(q0 + 1).context("a haplotype 2 position is over 2^31, which VCF cannot hold")?);
                    rec.info_str(k_strand, if b.reverse { b"-" } else { b"+" })?;
                    rec.info_int(k_block, i32::try_from(b.id)?);
                    if let (Some((k1, k2, unseen, multi, nokmer)), Some((s, d))) = (checks, &support) {
                        let counts = s[b.id - 1].alleles[n];
                        for (key, c) in [k1, k2].into_iter().zip(counts) {
                            if let Some(c) = c {
                                rec.info_int(key, c.into());
                            }
                        }
                        match d.verdict(counts) {
                            Verdict::Confirmed => rec.pass(),
                            Verdict::Unseen => rec.add_filter(unseen),
                            Verdict::Multi => rec.add_filter(multi),
                            Verdict::Unknown => rec.add_filter(nokmer),
                        }
                    }
                    rec.set_format(&[gt]);
                    rec.gt(&[Some(0), Some(1)], true);
                    w.write(&rec)?;
                }
                for (i, n) in c.windows.iter().enumerate() {
                    windows[b.target.seq][c.first + i] += *n;
                }
                sum.add(&c.sum);
                blocks.push(c.block);
            }
        }
    }
    sum.records = w.finish()?.records;
    Ok(Comparison { summary: sum, blocks, windows })
}

/// The counts in the reads for every block, and the reads' depth.
fn look_up(kept: &[Piece], hap1: &Indexed, hap2: &Indexed, reads: &Reads, threads: usize, pool: &rayon::ThreadPool) -> Result<(Vec<support::Block>, Depth)> {
    let mut l = reads.lookup(threads);
    for part in batches(kept, 256 << 20) {
        let found: Vec<support::Kmers> = pool.install(|| {
            part.par_iter()
                .map_init(
                    || Ok::<_, anyhow::Error>(Fetch { hap1: hap1.fetcher()?, hap2: hap2.fetcher()? }),
                    |f, p| {
                        let f = f.as_mut().map_err(|e| anyhow::anyhow!("{e:#}"))?;
                        let (t, q, edits) = block_edits(p, hap1, hap2, f)?;
                        reads.kmers(&t, &q, &edits, p.aln.target.start)
                    },
                )
                .collect::<Result<_>>()
        })?;
        found.into_iter().try_for_each(|b| l.push(b))?;
    }
    l.finish()
}

/// Runs of `pieces` of at most `bases` bases each (or one piece).
fn batches(pieces: &[Piece], bases: u64) -> impl Iterator<Item = &[Piece]> {
    let mut rest = pieces;
    std::iter::from_fn(move || {
        let mut sum = 0;
        let n = rest.iter().take_while(|p| {
            sum += p.aln.target.len() + p.aln.query.len();
            sum <= bases
        });
        let n = n.count().max(1).min(rest.len());
        let (a, b) = rest.split_at(n);
        rest = b;
        (n > 0).then_some(a)
    })
}

impl Comparison {
    /// `windows.tsv`, without its provenance line.
    pub fn windows_table(&self, hap1: &Indexed, window: u64) -> String {
        let mut o = String::from("sequence\tstart\tend\tcallable\tsnps\tinsertions\tdeletions\tcomplex\tsnps_per_kb");
        let reads = self.summary.reads.is_some();
        o += if reads { ReadTally::HEADER } else { "" };
        o.push('\n');
        for (e, ws) in hap1.fai.entries.iter().zip(&self.windows) {
            let name = String::from_utf8_lossy(&e.name);
            for (i, n) in ws.iter().enumerate() {
                let s = i as u64 * window;
                o += &format!(
                    "{name}\t{s}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}\n",
                    (s + window).min(e.len),
                    n.callable,
                    n.snps,
                    n.insertions,
                    n.deletions,
                    n.complex,
                    per_kb(n.snps, n.callable),
                    if reads { n.reads.cells() } else { String::new() }
                );
            }
        }
        o
    }

    /// `blocks.tsv`, without its provenance line.
    pub fn blocks_table(&self, hap1: &Indexed, hap2: &Indexed) -> String {
        let mut o = String::from("block\tsequence\tstart\tend\th2_sequence\th2_start\th2_end\tstrand\tchain\tcallable\tsnps\tinsertions\tdeletions\tcomplex");
        let reads = self.summary.reads.is_some();
        o += if reads { ReadTally::HEADER } else { "" };
        o.push('\n');
        let name = |f: &Indexed, i: usize| String::from_utf8_lossy(&f.fai.entries[i].name).into_owned();
        for b in &self.blocks {
            let n = &b.n;
            o += &format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}\n",
                b.id,
                name(hap1, b.target.seq),
                b.target.start,
                b.target.end,
                name(hap2, b.query.seq),
                b.query.start,
                b.query.end,
                if b.reverse { '-' } else { '+' },
                b.chain,
                n.callable,
                n.snps,
                n.insertions,
                n.deletions,
                n.complex,
                if reads { n.reads.cells() } else { String::new() }
            );
        }
        o
    }
}
