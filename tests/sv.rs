//! Structural variants, identical tracts and pairs on simulated haplotypes,
//! from the true alignment and from mmat's own.

mod common;

use common::{Kind, Pair, simulate};
use mmhap::compare::{Comparison, Options, Outputs, compare, read_paf};
use mmhap::layout::TractOptions;
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

/// Runs on the simulated alignment, or (`own`) on mmat's.
fn run(name: &str, p: &Pair, own: bool) -> (Comparison, String, Vec<HashMap<String, String>>) {
    let d: PathBuf = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("sv_{name}"));
    std::fs::create_dir_all(&d).unwrap();
    let (f1, f2) = (d.join("hap1.fa"), d.join("hap2.fa"));
    std::fs::write(&f1, common::fasta(&p.hap1)).unwrap();
    std::fs::write(&f2, common::fasta(&p.hap2)).unwrap();
    std::fs::write(d.join("aln.paf"), &p.paf).unwrap();
    let open = |f: &Path| mmft::Indexed::open_or_build(f, 1).unwrap().unwrap();
    let (hap1, hap2) = (open(&f1), open(&f2));
    let alns = if own { mmhap::align::align((&f1, &hap1), (&f2, &hap2), 2) } else { read_paf(&d.join("aln.paf"), &hap1, &hap2, 1) };
    let mut table = Vec::new();
    let vcf = d.join("out.vcf");
    let o = Options { threads: 2, tracts: TractOptions { min_len: 20_000, per_difference: 5_000 }, ..Default::default() };
    let out = Outputs { vcf: &vcf, provenance: None, insertions: Some((Box::new(&mut table), String::new())) };
    let c = compare(alns.unwrap(), &hap1, &hap2, None, &o, out).unwrap();
    let table = String::from_utf8(table).unwrap();
    let mut lines = table.lines().map(|l| l.split('\t').map(String::from).collect::<Vec<_>>());
    let head = lines.next().unwrap();
    let rows = lines.map(|l| head.iter().cloned().zip(l).collect()).collect();
    (c, std::fs::read_to_string(vcf).unwrap(), rows)
}

/// Every planted insertion and deletion of 50 bases or more is found on its
/// haplotype near where it was planted, with its length but for a few bases
/// (where an end matches by chance, the aligner may put them elsewhere).
#[test]
fn long_insertions_and_deletions_are_found() {
    let (mut planted, mut exact, mut tes, mut tsds) = (0, 0, 0, 0);
    for (seed, own) in [(1, false), (2, false), (1, true), (2, true), (3, true), (4, true), (5, true), (6, true)] {
        let p = simulate(seed);
        let (c, _, rows) = run(&format!("long{seed}{own}"), &p, own);
        let mut left: Vec<&HashMap<String, String>> = rows.iter().collect();
        for t in p.truth.iter().filter(|t| !t.paralog && t.kind != Kind::Inv && t.r.len().abs_diff(t.a.len()) >= 50) {
            planted += 1;
            let (on, len) = if t.a.len() > t.r.len() { ("2", t.a.len()) } else { ("1", t.r.len()) };
            let at = |r: &HashMap<String, String>| r["start"].parse::<usize>().unwrap();
            let i = left.iter().position(|r| r["sequence"] == t.target && r["on"] == on && r["length"].parse::<usize>().unwrap().abs_diff(len) <= 15 && at(r).abs_diff(t.start) <= 60);
            exact += usize::from(i.is_some_and(|i| left[i]["length"] == len.to_string()));
            let Some(i) = i else { panic!("seed {seed} own {own}: {:?} of {len} at {}:{} not found", t.kind, t.target, t.start) };
            let r = left.swap_remove(i);
            if t.kind == Kind::TeIns {
                tes += 1;
                // the target site, and what the element's end shares with it by chance
                let n: usize = r["slide"].parse().unwrap();
                tsds += usize::from(n >= 4 && r["class"] == "tsd" && r["duplication"].len() == n);
            }
        }
        // (a planted one just under 50 bases may be found just over)
        left.retain(|r| r["length"].parse::<usize>().unwrap() > 55);
        assert!(left.is_empty(), "seed {seed} own {own}: extra {left:?}");
        assert_eq!(rows.len() as u64, c.summary.ins_sizes[3..].iter().chain(&c.summary.del_sizes[3..]).sum::<u64>());
    }
    println!("{planted} planted, {exact} with their exact length, {tes} transposons, {tsds} with a target-site duplication");
    assert!(planted > 400 && exact * 100 > planted * 95 && tes > 100 && tsds * 20 > tes * 19);
}

#[test]
fn inversions_tracts_and_pairs() {
    for own in [false, true] {
        let p = simulate(7);
        let (c, vcf, _) = run(&format!("layout{own}"), &p, own);
        let near = |a: u64, b: u64, d: u64| assert!(a.abs_diff(b) <= d, "{a} {b}");
        // an inversion
        let inv: Vec<&str> = vcf.lines().filter(|l| l.contains("<INV>")).filter(|l| !l.starts_with('#')).collect();
        assert_eq!(inv.len(), 1, "{inv:?}");
        let f: Vec<&str> = inv[0].split('\t').collect();
        let info: HashMap<&str, &str> = f[7].split(';').map(|x| x.split_once('=').unwrap()).collect();
        // (mmat's alignments may run a little past its ends)
        let slack = if own { 60 } else { 0 };
        near(f[1].parse().unwrap(), 180_000, slack);
        near(info["END"].parse().unwrap(), 192_000, slack);
        assert_eq!((c.summary.inversions, c.summary.joins), (1, 0));
        // the stretch planted the same, from the last difference before it to the first after
        let tract = c.tracts.iter().find(|t| t.start < 70_000 && t.end > 100_000 && t.seq == 0).unwrap();
        let snps: HashSet<usize> = p.truth.iter().filter(|t| t.target == "h1_chr1").map(|t| t.start).collect();
        assert!(tract.start <= 60_000 && tract.end >= 110_000 && tract.end - tract.start < 60_000, "{tract:?}");
        assert!(snps.iter().filter(|&&s| (s as u64) > tract.start && (s as u64) < tract.end).count() < 12);
        // chr1 with chr1, chr2 with chr2 turned round, and one sequence on its own
        let names = |i: usize| p.hap2[i].0.as_str();
        assert_eq!([c.pairs.of1(0).map(names), c.pairs.of1(1).map(names), c.pairs.of1(2).map(names)], [Some("h2_chr1"), Some("h2_chr2"), None]);
        assert!(!c.pairs.shared[&(0, 0)].reverse() && c.pairs.shared[&(1, 1)].reverse());
        // joined over the insertions between them, the blocks are few
        assert!(c.summary.blocks < 12, "{}", c.summary.blocks);
    }
}
