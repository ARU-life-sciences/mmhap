//! `--reads`: the verdicts on simulated pairs, whose reads hold every k-mer
//! of both haplotypes, against counts made here; and planted assembly errors.

mod common;

use common::{Kind, Pair, simulate};
use mmhap::compare::{Comparison, Options, Outputs, compare, read_paf};
use mmhap::support::Reads;
use mmkt::list::KmerList;
use mmkt::{Kmer, TableOptions};
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

const K: usize = 31;
const DEPTH: u16 = 20;

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("support_{name}"));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn canonical(s: &[u8]) -> Option<Kmer> {
    s.iter().all(|b| b"ACGTacgt".contains(b)).then(|| Kmer::from_bytes(s).unwrap().canonical())
}

/// How often the genome, both haplotypes, has each k-mer.
fn copies(p: &Pair) -> HashMap<Kmer, u16> {
    let mut n = HashMap::new();
    for (_, s) in p.hap1.iter().chain(&p.hap2) {
        for x in s.windows(K).filter_map(canonical) {
            *n.entry(x).or_insert(0) += 1;
        }
    }
    n
}

fn run(d: &Path, p: &Pair, genome: &HashMap<Kmer, u16>) -> (Comparison, String) {
    let list = KmerList::from_kmers(K, genome.iter().map(|(&x, &n)| (x, n * DEPTH))).unwrap();
    list.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    std::fs::write(d.join("hap1.fa"), common::fasta(&p.hap1)).unwrap();
    std::fs::write(d.join("hap2.fa"), common::fasta(&p.hap2)).unwrap();
    std::fs::write(d.join("aln.paf"), &p.paf).unwrap();
    let open = |f: &str| mmft::Indexed::open_or_build(d.join(f), 1).unwrap().unwrap();
    let (hap1, hap2) = (open("hap1.fa"), open("hap2.fa"));
    let alns = read_paf(&d.join("aln.paf"), &hap1, &hap2, 1).unwrap();
    let vcf = d.join("out.vcf");
    let reads = Reads::open(&d.join("reads")).unwrap();
    let out = Outputs { vcf: &vcf, provenance: None, insertions: None };
    let c = compare(alns, &hap1, &hap2, Some(&reads), &Options { threads: 2, ..Default::default() }, out).unwrap();
    (c, std::fs::read_to_string(vcf).unwrap())
}

/// A VCF line's place, FILTER and counts.
#[allow(clippy::type_complexity)]
fn line(l: &str) -> ((String, usize), bool, String, [Option<u16>; 2], (String, usize)) {
    let f: Vec<&str> = l.split('\t').collect();
    let info: HashMap<&str, &str> = f[7].split(';').map(|x| x.split_once('=').unwrap()).collect();
    let n = |k| info.get(k).map(|v| v.parse().unwrap());
    let q = (info["H2NAME"].to_string(), info["H2POS"].parse::<usize>().unwrap() - 1);
    ((f[0].into(), f[1].parse::<usize>().unwrap() - 1), f[3].len() == 1 && f[4].len() == 1, f[6].into(), [n("KC1"), n("KC2")], q)
}

#[test]
fn the_counts_and_verdicts_are_those_of_the_genome() {
    let (mut snps, mut verdicts) = (0, HashMap::new());
    for seed in 1..=3 {
        let p = simulate(seed);
        let genome = copies(&p);
        let (c, vcf) = run(&dir(&format!("truth{seed}")), &p, &genome);
        let (k, depth) = c.summary.reads.unwrap();
        assert_eq!(k, K);
        assert!((depth.one - f64::from(DEPTH)).abs() <= 2.0, "{depth:?}");
        let seq: HashMap<&str, &[u8]> = p.hap1.iter().chain(&p.hap2).map(|(n, s)| (n.as_str(), &s[..])).collect();
        for (at, snp, filter, counts, q) in vcf.lines().filter(|l| !l.starts_with('#')).map(line) {
            *verdicts.entry(filter.clone()).or_insert(0) += 1;
            // everything is in the reads
            assert_ne!(filter, "unseen");
            if !snp {
                continue;
            }
            snps += 1;
            for (at, c) in [&at, &q].into_iter().zip(counts) {
                let Some(c) = c else { continue };
                let s = seq[at.0.as_str()];
                // the k-mer centred on the SNP, unless its block ends within it
                let Some(x) = (at.1 >= K).then(|| s.get(at.1 - K / 2..at.1 + K / 2 + 1)).flatten().and_then(canonical) else { continue };
                assert_eq!(c, genome[&x] * DEPTH, "{at:?}");
            }
            if let [Some(a), Some(b)] = counts {
                assert_eq!(filter == "PASS", (a, b) == (DEPTH, DEPTH), "{at:?} {counts:?}");
            }
        }
        let r = c.summary.n.reads;
        assert_eq!(r.snps.iter().sum::<u64>(), c.summary.n.snps);
        assert!(r.snps[0] * 10 > c.summary.n.snps * 7, "{r:?}");
    }
    println!("{snps} SNPs, {verdicts:?}");
    assert!(snps > 5000 && verdicts["PASS"] > 5000 && verdicts["multi"] > 20 && verdicts["nokmer"] > 5, "{verdicts:?}");
}

/// Bases of haplotype 2 that no read has: `unseen` at each SNP they make, and
/// nowhere their k-mers do not reach.
#[test]
fn assembly_errors_are_unseen() {
    let mut p = simulate(4);
    let genome = copies(&p);
    // SNPs of the forward chromosome whose allele becomes another base
    let mut wrong = HashSet::new();
    let picked: Vec<_> = p.truth.iter().filter(|t| t.kind == Kind::Snp && !t.paralog && !t.reverse && t.query == "h2_chr1").step_by(40).collect();
    let mut paf = p.paf.clone();
    for t in picked {
        let (r, a) = (t.r[0].to_ascii_lowercase(), t.a[0].to_ascii_lowercase());
        let new = *b"acgt".iter().find(|&&b| b != r && b != a).unwrap();
        let s = &mut p.hap2.iter_mut().find(|h| h.0 == t.query).unwrap().1;
        assert_eq!(s[t.qstart].to_ascii_lowercase(), a);
        s[t.qstart] = new.to_ascii_uppercase();
        wrong.insert((t.target.clone(), t.start));
    }
    // cs says which base it is: cg is enough
    paf = paf.lines().map(|l| l.split('\t').filter(|f| !f.starts_with("cs:")).collect::<Vec<_>>().join("\t") + "\n").collect();
    p.paf = paf;
    let (_, vcf) = run(&dir("errors"), &p, &genome);
    let mut found = 0;
    for (at, snp, filter, counts, _) in vcf.lines().filter(|l| !l.starts_with('#')).map(line) {
        if snp && wrong.contains(&at) {
            assert_eq!((filter.as_str(), counts[1]), ("unseen", Some(0)), "{at:?}");
            found += 1;
        } else if filter == "unseen" {
            assert!(wrong.iter().any(|w| w.0 == at.0 && w.1.abs_diff(at.1) < 3 * K + 2000), "{at:?}");
        }
    }
    assert!(found == wrong.len() && found > 20, "{found} of {}", wrong.len());
}

/// Errors in the assembly do not break up an identical tract, if the reads
/// say they are errors.
#[test]
fn errors_do_not_end_a_tract() {
    let mut p = simulate(5);
    let genome = copies(&p);
    // chr1:60,000-110,000 is the same in both; an error every 2 kb
    let s = &mut p.hap1[0].1;
    for at in (62_000..108_000).step_by(2000) {
        s[at] = if s[at].eq_ignore_ascii_case(&b'A') { b'C' } else { b'A' };
    }
    let d = dir("tract");
    let open = |f: &str| mmft::Indexed::open_or_build(d.join(f), 1).unwrap().unwrap();
    // (mmat aligns them again, as the simulated alignment has no such SNPs)
    std::fs::write(d.join("hap1.fa"), common::fasta(&p.hap1)).unwrap();
    std::fs::write(d.join("hap2.fa"), common::fasta(&p.hap2)).unwrap();
    KmerList::from_kmers(K, genome.iter().map(|(&x, &n)| (x, n * DEPTH))).unwrap().write_table(d.join("reads"), &TableOptions::default()).unwrap();
    let (hap1, hap2, reads) = (open("hap1.fa"), open("hap2.fa"), Reads::open(&d.join("reads")).unwrap());
    let mut o = Options { threads: 2, ..Default::default() };
    (o.tracts.min_len, o.tracts.per_difference) = (20_000, 5_000);
    let tract = |reads: Option<&Reads>| {
        let alns = mmhap::align::align((&d.join("hap1.fa"), &hap1), (&d.join("hap2.fa"), &hap2), 2).unwrap();
        let vcf = d.join("out.vcf");
        let c = compare(alns, &hap1, &hap2, reads, &o, Outputs { vcf: &vcf, provenance: None, insertions: None }).unwrap();
        c.tracts.iter().filter(|t| t.seq == 0 && t.start <= 60_000 && t.end >= 110_000).count()
    };
    assert_eq!((tract(Some(&reads)), tract(None)), (1, 0));
}
