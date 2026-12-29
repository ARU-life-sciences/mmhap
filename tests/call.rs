//! `mmhap call` on simulated pairs: everything planted is found, nothing
//! else is, and the output does not depend on the tag or the threads.

mod common;

use common::{Kind, Pair, simulate};
use mmhap::compare::{Comparison, Options, Outputs, compare, read_paf};
use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};
use std::sync::Arc;

type Call = (String, u64, String, String);

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("call_{name}"));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn write(d: &Path, p: &Pair, paf: &str) {
    std::fs::write(d.join("hap1.fa"), common::fasta(&p.hap1)).unwrap();
    std::fs::write(d.join("hap2.fa"), common::fasta(&p.hap2)).unwrap();
    std::fs::write(d.join("aln.paf"), paf).unwrap();
}

fn index(f: PathBuf) -> mmft::Indexed {
    mmft::Indexed::open_or_build(f, 1).unwrap().unwrap()
}

fn run(d: &Path, threads: usize) -> anyhow::Result<(Comparison, String)> {
    let (hap1, hap2) = (index(d.join("hap1.fa")), index(d.join("hap2.fa")));
    let alns = read_paf(&d.join("aln.paf"), &hap1, &hap2, 1)?;
    let vcf = d.join("out.vcf");
    let c = compare(alns, &hap1, &hap2, None, &Options { threads, ..Default::default() }, Outputs { vcf: &vcf, provenance: None, insertions: None })?;
    Ok((c, std::fs::read_to_string(vcf)?))
}

fn calls(vcf: &str) -> Vec<Call> {
    let f = |l: &str| {
        let f: Vec<&str> = l.split('\t').collect();
        (f[0].to_string(), f[1].parse().unwrap(), f[3].to_uppercase(), f[4].to_uppercase())
    };
    vcf.lines().filter(|l| !l.starts_with('#') && !l.contains("<INV>")).map(f).collect()
}

/// The planted alleles, each normalised against haplotype 1 on its own by
/// mmvt (as `bcftools norm` does), with the kind of each.
fn planted(d: &Path, p: &Pair) -> HashMap<Call, Kind> {
    let reference = Arc::new(index(d.join("hap1.fa")));
    let h1: HashMap<_, _> = p.hap1.iter().map(|(n, s)| (n.as_str(), s.to_ascii_uppercase())).collect();
    let mut h = mmvt::Header::new();
    h.contigs_from(&reference).unwrap();
    let ids: Vec<u32> = p.truth.iter().map(|t| h.contig_id(&t.target).unwrap()).collect();
    let out = d.join("truth.vcf");
    let opts = mmvt::WriterOpts { reference: Some(reference), ..Default::default() };
    let mut w = mmvt::Writer::create(&out, h, &opts).unwrap();
    for (i, t) in p.truth.iter().enumerate().filter(|(_, t)| t.kind != Kind::Inv && !t.paralog) {
        let mut r = mmvt::Record::new();
        let pad = usize::from(t.kind != Kind::Snp);
        let anchor = &h1[t.target.as_str()][t.start - pad..t.start];
        r.set_pos(ids[i], (t.start - pad) as u64 + 1);
        r.set_alleles(&[anchor, &t.r].concat(), &[&[anchor, &t.a].concat()]).unwrap();
        r.add_id(i.to_string().as_bytes()).unwrap();
        w.write(&r).unwrap();
    }
    w.finish().unwrap();
    let vcf = std::fs::read_to_string(out).unwrap();
    let kinds = vcf.lines().filter(|l| !l.starts_with('#')).map(|l| p.truth[l.split('\t').nth(2).unwrap().parse::<usize>().unwrap()].kind);
    calls(&vcf).into_iter().zip(kinds).collect()
}

/// Precision and recall of 1, for every kind.
#[test]
fn the_planted_alleles_are_called_and_nothing_else() {
    let mut found = HashMap::new();
    for seed in 1..=12 {
        let d = dir(&format!("truth{seed}"));
        let p = simulate(seed);
        write(&d, &p, &p.paf);
        let (c, vcf) = run(&d, 2).unwrap();
        let truth = planted(&d, &p);
        let called: BTreeSet<Call> = calls(&vcf).into_iter().collect();
        // (the inversion has a record of its own)
        assert_eq!((called.len() as u64 + 1, c.summary.inversions, c.summary.at_edge), (c.summary.records, 1, 0));
        let missed: Vec<_> = truth.keys().filter(|t| !called.contains(*t)).collect();
        let extra: Vec<_> = called.iter().filter(|t| !truth.contains_key(*t)).collect();
        assert!(missed.is_empty() && extra.is_empty(), "seed {seed}: missed {missed:?}, extra {extra:?}");
        for k in truth.values() {
            *found.entry(format!("{k:?}")).or_insert(0) += 1;
        }
    }
    println!("{found:?}");
    assert!(found["Snp"] > 30_000 && found["TeIns"] > 200 && found["SvDel"] > 200);
}

#[test]
fn the_output_does_not_depend_on_the_tag_or_the_threads() {
    let p = simulate(20);
    let without = |tag: &str| {
        let drop = |l: &str| l.split('\t').filter(|f| !f.starts_with(tag)).collect::<Vec<_>>().join("\t") + "\n";
        p.paf.lines().map(drop).collect::<String>()
    };
    let d = dir("tags");
    write(&d, &p, &p.paf);
    let (both, vcf) = run(&d, 1).unwrap();
    for (paf, threads) in [(without("cg:"), 1), (without("cs:"), 1), (p.paf.clone(), 4)] {
        write(&d, &p, &paf);
        let (c, v) = run(&d, threads).unwrap();
        assert!(v == vcf);
        assert_eq!(c.summary.table(), both.summary.table());
    }
}

/// The blocks: the inversion is one, and the diverged copy (h2_dup) is not.
#[test]
fn blocks_and_windows() {
    let p = simulate(1);
    let d = dir("blocks");
    write(&d, &p, &p.paf);
    let (c, _) = run(&d, 1).unwrap();
    let (hap1, hap2) = (index(d.join("hap1.fa")), index(d.join("hap2.fa")));
    let b = c.blocks_table(&hap1, &hap2);
    assert_eq!(b.lines().count(), 5);
    assert!(b.contains("2\th1_chr1\t180000\t192000\th2_chr1\t182502\t194502\t-\t4\t12000\t0\t"));
    assert!(!b.contains("h2_dup"));
    let w = c.windows_table(&hap1, 100_000);
    assert_eq!(w.lines().count(), 1 + 3 + 2 + 1);
    // chr3 is on haplotype 1 only: not identical, but not known
    assert_eq!(w.lines().last(), Some("h1_chr3\t0\t30000\t0\t0\t0\t0\t0\tNA"));
}

/// A SNP with an indel right after it, on both strands: the indel's first
/// base is haplotype 1's, and applied together they give haplotype 2.
#[test]
fn an_indel_beside_a_snp() {
    let d = dir("beside");
    let (t, q) = ("CCGATTACAGGATCCGTTAGC", "CCGATTACTTTGGATCCGTTAGC");
    let rc = String::from_utf8(common::revcomp(q.as_bytes())).unwrap();
    for (strand, q2) in [('+', q), ('-', rc.as_str())] {
        std::fs::write(d.join("hap1.fa"), format!(">a\n{t}\n")).unwrap();
        std::fs::write(d.join("hap2.fa"), format!(">b\n{q2}\n")).unwrap();
        std::fs::write(d.join("aln.paf"), format!("b\t23\t0\t23\t{strand}\ta\t21\t0\t21\t20\t23\t60\tcg:Z:8=1X2I12=\n")).unwrap();
        let (hap1, hap2) = (index(d.join("hap1.fa")), index(d.join("hap2.fa")));
        let mut o = Options::default();
        o.net.min_score = 0;
        o.net.min_len = 1;
        let vcf = d.join("out.vcf");
        let alns = read_paf(&d.join("aln.paf"), &hap1, &hap2, 1).unwrap();
        compare(alns, &hap1, &hap2, None, &o, Outputs { vcf: &vcf, provenance: None, insertions: None }).unwrap();
        let v = std::fs::read_to_string(vcf).unwrap();
        let v: Vec<&str> = v.lines().filter(|l| !l.starts_with('#')).collect();
        let (p1, p2) = if strand == '+' { (9, 9) } else { (15, 13) };
        assert_eq!(v[0], format!("a\t9\t.\tA\tT\t.\t.\tH2NAME=b;H2POS={p1};H2STRAND={strand};BLOCK=1\tGT\t0|1"));
        assert_eq!(v[1], format!("a\t9\t.\tA\tATT\t.\t.\tH2NAME=b;H2POS={p2};H2STRAND={strand};BLOCK=1\tGT\t0|1"));
    }
}

/// Two blocks that meet in a repeat: the deletion at the start of the second
/// stays there, though bcftools norm would take it into the first.
#[test]
fn an_indel_stays_in_its_block() {
    let d = dir("edge");
    std::fs::write(d.join("hap1.fa"), ">a\nGGCTACACACACACACTTG\n").unwrap();
    std::fs::write(d.join("hap2.fa"), ">b\nGGCTACACNNNNACACTTG\n").unwrap();
    std::fs::write(d.join("aln.paf"), "b\t19\t0\t8\t+\ta\t19\t0\t8\t8\t8\t60\tcg:Z:8=\nb\t19\t12\t19\t+\ta\t19\t10\t19\t7\t9\t60\tcg:Z:2=2D5=\n").unwrap();
    let (hap1, hap2) = (index(d.join("hap1.fa")), index(d.join("hap2.fa")));
    let mut o = Options::default();
    (o.net.min_score, o.net.min_len) = (-100, 1);
    let vcf = d.join("out.vcf");
    let c = compare(read_paf(&d.join("aln.paf"), &hap1, &hap2, 1).unwrap(), &hap1, &hap2, None, &o, Outputs { vcf: &vcf, provenance: None, insertions: None }).unwrap();
    assert_eq!((c.summary.blocks, c.summary.at_edge), (2, 1));
    assert_eq!(calls(&std::fs::read_to_string(vcf).unwrap()), [("a".into(), 11, "ACA".into(), "A".into())]);
}

#[test]
fn a_paf_of_other_sequences_stops_it() {
    let p = simulate(1);
    let d = dir("wrong");
    let e = |p: &Pair, paf: &str| {
        write(&d, p, paf);
        format!("{:#}", run(&d, 1).err().unwrap())
    };
    let swapped = Pair { hap1: p.hap2.clone(), hap2: p.hap1.clone(), truth: vec![], paf: String::new() };
    assert!(e(&swapped, &p.paf).contains("the PAF must have haplotype 2 as the query"));
    let mut other = simulate(1);
    other.hap2[0].1[500..600].reverse();
    assert!(e(&other, &p.paf).contains("are these the FASTAs that were aligned?"));
    assert!(e(&p, "").contains("no alignments"));
    let bare: String = p.paf.lines().map(|l| l.split('\t').take(12).collect::<Vec<_>>().join("\t") + "\n").collect();
    assert!(e(&p, &bare).contains("no path"));
}
