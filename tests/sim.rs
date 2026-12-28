//! The simulated pair is what it says it is, and the crates mmhap builds on
//! (mmat, mmft, mmvt) work together on it.

mod common;

use common::{Kind, revcomp, simulate};
use mmat::{Op, paf};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

/// Every record's path, read by mmat from cg:Z: and again from cs:Z:, spells
/// haplotype 2 from haplotype 1.
#[test]
fn the_paf_is_the_true_alignment() {
    for seed in 1..=5 {
        let p = simulate(seed);
        let h1: HashMap<_, _> = p.hap1.iter().map(|(n, s)| (n.as_str(), s)).collect();
        let h2: HashMap<_, _> = p.hap2.iter().map(|(n, s)| (n.as_str(), s)).collect();
        assert_eq!(p.paf.lines().count(), 5);
        for line in p.paf.lines() {
            let r: paf::Record = line.parse().unwrap();
            let aln = r.alignment(0, 0).unwrap();
            let mut only_cs = r.clone();
            only_cs.tags.retain(|t| !t.starts_with("cg:"));
            assert_eq!(only_cs.alignment(0, 0).unwrap(), aln);
            let path = aln.path().unwrap();
            let n = path.counts();
            assert_eq!((n.matches, n.columns()), (r.matches, r.block_len));

            let t = h1[r.target.as_str()];
            let q = &h2[r.query.as_str()][r.query_start as usize..r.query_end as usize];
            let q = if r.reverse { revcomp(q) } else { q.to_vec() };
            let (mut i, mut j) = (r.target_start as usize, 0);
            for (op, len) in path.iter() {
                let len = len as usize;
                match op {
                    Op::Match => assert!(t[i..i + len].eq_ignore_ascii_case(&q[j..j + len])),
                    Op::Mismatch => assert!((0..len).all(|k| !t[i + k].eq_ignore_ascii_case(&q[j + k]))),
                    _ => {}
                }
                i += if op.in_target() { len } else { 0 };
                j += if op.in_query() { len } else { 0 };
            }
        }
    }
}

/// The truth table's alleles are what each haplotype has at its places.
#[test]
fn the_truth_matches_both_haplotypes() {
    let p = simulate(1);
    for t in &p.truth {
        let h1 = &p.hap1.iter().find(|s| s.0 == t.target).unwrap().1[t.start..t.end];
        let h2 = &p.hap2.iter().find(|s| s.0 == t.query).unwrap().1[t.qstart..t.qend];
        if t.kind == Kind::Inv {
            assert_eq!(revcomp(h1), h2);
            continue;
        }
        let h2 = if t.reverse { revcomp(h2) } else { h2.to_vec() };
        assert!(t.r.eq_ignore_ascii_case(h1) && t.a.eq_ignore_ascii_case(&h2));
    }
    for k in [Kind::Snp, Kind::Ins, Kind::Del, Kind::SvIns, Kind::SvDel, Kind::TeIns, Kind::Inv] {
        assert!(p.truth.iter().any(|t| t.kind == k && !t.paralog), "no {k:?} planted");
    }
}

/// The two rules mmat has for the allelic alignments: both leave the
/// diverged copy's variants out, and the net keeps the inversion.
#[test]
fn mmat_picks_the_allelic_alignments() {
    let p = simulate(1);
    let recs: Vec<paf::Record> = p.paf.lines().map(|l| l.parse().unwrap()).collect();
    let once = mmat::net::paftools(&recs, &Default::default()).once;
    assert!(once.iter().all(|(c, s, e)| c != "h1_chr2" || *e <= 70_000 || *s >= 130_000));

    let id = |n: &str| ["h1_chr1", "h1_chr2", "h2_chr1", "h2_chr2", "h2_dup"].iter().position(|x| *x == n).unwrap();
    let alns: Vec<_> = recs.iter().map(|r| r.alignment(id(&r.query), id(&r.target)).unwrap()).collect();
    let net = mmat::net::net(&alns, &Default::default()).unwrap();
    let kept: Vec<&str> = net.kept.iter().map(|k| recs[k.source].query.as_str()).collect();
    assert_eq!(kept.iter().filter(|q| **q == "h2_chr1").count(), 3);
    assert!(kept.contains(&"h2_chr2") && !kept.contains(&"h2_dup"));
}

/// The planted alleles, written through mmvt against haplotype 1 (which
/// checks every REF), come out sorted, one for one.
#[test]
fn mmvt_writes_the_truth() {
    let p = simulate(1);
    let fa = tmp("sim_hap1.fa");
    std::fs::write(&fa, common::fasta(&p.hap1)).unwrap();
    let fai = {
        let mut o = Vec::new();
        mmft::io::fai::write_fai(&mut o, &mmft::io::fai::build(&fa, 1).unwrap()).unwrap();
        o
    };
    std::fs::write(tmp("sim_hap1.fa.fai"), fai).unwrap();
    let reference = Arc::new(mmft::Indexed::require(&fa).unwrap());
    let mut h = mmvt::Header::new();
    h.contigs_from(&reference).unwrap();
    let gt = h.std_format("GT").unwrap();
    h.sample("hap2").unwrap();
    let ids: HashMap<_, _> = p.hap1.iter().map(|(n, _)| (n.clone(), h.contig_id(n).unwrap())).collect();

    let out = tmp("sim_truth.vcf");
    let opts = mmvt::WriterOpts { reference: Some(reference), ..Default::default() };
    let mut w = mmvt::Writer::create(&out, h, &opts).unwrap();
    let mut r = mmvt::Record::new();
    let mut n = 0;
    for t in p.truth.iter().filter(|t| t.kind != Kind::Inv && !t.paralog) {
        r.clear();
        if t.kind == Kind::Snp {
            r.set_pos(ids[&t.target], t.start as u64 + 1);
            r.set_alleles(&t.r, &[&t.a]).unwrap();
        } else {
            // the base before the indel anchors it
            let chrom = &p.hap1.iter().find(|s| s.0 == t.target).unwrap().1;
            let anchor = [chrom[t.start - 1]];
            r.set_pos(ids[&t.target], t.start as u64);
            r.set_alleles(&[&anchor, &t.r[..]].concat(), &[&[&anchor, &t.a[..]].concat()]).unwrap();
        }
        r.set_format(&[gt]);
        r.gt(&[Some(0), Some(1)], true);
        w.write(&r).unwrap();
        n += 1;
    }
    let s = w.finish().unwrap();
    assert_eq!((s.records, s.out_of_order), (n, 0));
    assert!(s.norm.changed > 0);
}
