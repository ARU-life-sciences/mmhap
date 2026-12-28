//! `mmhap call --paftools` against paftools.js call's own output for the
//! simulated pair, and a test for each place where the two should differ
//! (src/paftools.rs). dev/paftools/fuzz.py compares them at scale.

use mmhap::paftools::{Counts, Input, Options, call};
use std::io::Read;
use std::path::{Path, PathBuf};

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sim").join(name)
}

fn text(path: &Path) -> String {
    let mut s = String::new();
    mmft::io::input::open(path, 1).unwrap().0.read_to_string(&mut s).unwrap();
    s
}

/// Calls from PAF `lines` with -l 10 -L 50, as text or against `seq` (chr1).
fn run(name: &str, lines: &[String], seq: Option<&str>) -> anyhow::Result<(Vec<String>, Counts)> {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("paftools_{name}"));
    std::fs::create_dir_all(&d)?;
    std::fs::write(d.join("in.paf"), lines.concat())?;
    let opts = Options { min_cov_len: 10, min_var_len: 50, ..Default::default() };
    let reference = seq.map(|s| {
        let fa = d.join("ref.fa");
        std::fs::write(&fa, format!(">chr1\n{s}\n")).unwrap();
        mmft::Indexed::open_or_build(&fa, 1).unwrap().unwrap()
    });
    let mut out = Vec::new();
    let n = call(&Input::read(&d.join("in.paf"), 1, &opts)?, reference.as_ref(), &opts, &mut out)?;
    Ok((String::from_utf8(out)?.lines().filter(|l| !l.starts_with('#')).map(String::from).collect(), n))
}

/// A PAF line on chr1 (1,000 bases); `cs` may be empty (no tag).
fn aln(q: &str, strand: char, t: (u64, u64), qlen: u64, columns: u64, cs: &str) -> String {
    let cs = if cs.is_empty() { String::new() } else { format!("\tcs:Z:{cs}") };
    format!("{q}\t5000\t100\t{}\t{strand}\tchr1\t1000\t{}\t{}\t{columns}\t{columns}\t60\ttp:A:P{cs}\n", 100 + qlen, t.0, t.1)
}

fn all_a() -> String {
    "A".repeat(1000)
}

#[test]
fn the_simulated_pair_as_text() {
    let opts = Options::default();
    let mut out = Vec::new();
    let n = call(&Input::read(&data("aln.paf.gz"), 1, &opts).unwrap(), None, &opts, &mut out).unwrap();
    assert!(String::from_utf8(out).unwrap() == text(&data("call.txt.gz")), "the text differs from paftools.js's");
    assert_eq!(n.report(opts.gap), text(&data("call.err")));
}

/// The same bytes, but for QSTRAND: chr1's calls are on h2_chr1's forward
/// strand and chr2's on h2_chr2's reverse, and paftools.js has them the
/// other way round.
#[test]
fn the_simulated_pair_as_vcf() {
    let opts = Options { sample: "hap2".into(), ..Default::default() };
    let reference = mmft::Indexed::open_or_build(data("hap1.fa.gz"), 1).unwrap().unwrap();
    let mut out = Vec::new();
    call(&Input::read(&data("aln.paf.gz"), 1, &opts).unwrap(), Some(&reference), &opts, &mut out).unwrap();
    let (ours, theirs) = (String::from_utf8(out).unwrap(), text(&data("call.vcf.gz")));
    let swap = |l: &str| match l.split_once('\t') {
        Some(("h1_chr1", _)) => l.replace("QSTRAND=-", "QSTRAND=+"),
        Some(("h1_chr2", _)) => l.replace("QSTRAND=+", "QSTRAND=-"),
        _ => l.to_string(),
    };
    assert!(ours != theirs);
    assert!(ours.lines().eq(theirs.lines().map(swap)), "the VCF differs from paftools.js's in more than QSTRAND");
}

#[test]
fn qstrand_is_the_variants_own() {
    let lines = [aln("q1", '+', (0, 100), 100, 100, ":50*ag:49"), aln("q2", '-', (200, 300), 100, 100, ":50*ag:49")];
    let (v, _) = run("qstrand", &lines, Some(&all_a())).unwrap();
    assert_eq!(v[0], "chr1\t51\t.\tA\tG\t60\t.\tQNAME=q1;QSTART=151;QSTRAND=+\tGT\t1/1");
    assert_eq!(v[1], "chr1\t251\t.\tA\tG\t60\t.\tQNAME=q2;QSTART=150;QSTRAND=-\tGT\t1/1");
}

#[test]
fn a_deletion_partly_covered_twice_is_not_called() {
    let del = format!(":50-{}:50", "a".repeat(100));
    let lines = [aln("q1", '+', (0, 200), 100, 200, &del), aln("q2", '+', (80, 100), 20, 20, ":20")];
    let (v, n) = run("partly", &lines, None).unwrap();
    assert_eq!(v.iter().find(|l| l.starts_with('V')).unwrap().split('\t').nth(4), Some("2"));
    assert_eq!(n.del, [0; 5]);
}

#[test]
fn an_alignment_without_cs_covers() {
    let lines = [aln("q1", '+', (0, 200), 200, 200, ""), aln("q2", '+', (100, 200), 100, 100, ":50*ag:49")];
    let (_, n) = run("nocs", &lines, None).unwrap();
    assert_eq!((n.ts, n.no_cs), (0, 1));
}

/// Two alignments that meet at an insertion: neither covers both bases
/// beside the other's.
#[test]
fn an_insertion_where_another_alignment_ends() {
    let lines = [aln("q1", '+', (0, 100), 102, 102, ":100+gg"), aln("q2", '+', (100, 200), 103, 103, "+ccc:100")];
    let (v, n) = run("meet", &lines, None).unwrap();
    assert_eq!(n.ins, [0, 1, 1, 0, 0]);
    assert_eq!(v.iter().filter(|l| l.starts_with("V\tchr1\t100\t100\t1\t")).count(), 2);
}

#[test]
fn indels_at_both_ends_of_a_sequence() {
    let mut seq = all_a();
    seq.replace_range(..2, "CG");
    let one = |t, q, cs: &str| run("ends", &[aln("q", '+', t, q, 200, cs)], Some(&seq)).unwrap().0[0].split('\t').take(5).collect::<Vec<_>>().join(" ");
    assert_eq!(one((0, 100), 102, "+tt:100"), "chr1 1 . C TTC");
    assert_eq!(one((0, 100), 99, "-c:99"), "chr1 1 . CG G");
    assert_eq!(one((900, 1000), 102, ":100+tt"), "chr1 1000 . A ATT");
}

#[test]
fn a_wrong_reference_or_tag_stops_it() {
    let e = |cs: &str, seq: &str| format!("{:#}", run("wrong", &[aln("q", '+', (0, 100), 100, 100, cs)], Some(seq)).unwrap_err());
    assert!(e(":50*cg:49", &all_a()).contains("chr1:51: is this the FASTA that was aligned?"));
    assert!(e(":100", "ACGT").contains("1000 bases in the PAF and 4 in the reference"));
    assert!(e(":90", &all_a()).contains("covers 90 target"));
    assert!(e(":50~gt12ag:50", &all_a()).contains("not an operation"));
}
