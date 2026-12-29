//! The mmhap command.
#![cfg(feature = "cli")]

use std::path::Path;
use std::process::{Command, Output};

fn mmhap(args: &[&str]) -> Output {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mmhap"));
    c.env_remove("MM_NO_PROVENANCE").env_remove("MM_LOG").env("MM_PROGRESS", "never");
    c.current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sim")).args(args).output().unwrap()
}

fn text(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

#[test]
fn help_and_version() {
    assert!(text(&mmhap(&["--version"]).stdout).starts_with("mmhap 0."));
    let h = text(&mmhap(&["--help"]).stdout);
    assert!(h.contains("compares the two haplotypes") && !h.contains("clap"));
    let h = text(&mmhap(&["call", "--help"]).stdout);
    assert!(h.contains("minimap2 -cx asm5 --cs") && !h.contains("LogArgs"));
}

#[test]
fn a_wrong_command_line_exits_2() {
    for a in [&["call", "--paf", "aln.paf.gz"][..], &["call", "--paf", "aln.paf.gz", "hap1.fa.gz", "hap2.fa.gz", "-o", "x", "-l", "5"]] {
        assert_eq!(mmhap(a).status.code(), Some(2), "{a:?}");
    }
    // the output must not be an input
    let o = mmhap(&["call", "--paftools", "--paf", "aln.paf.gz", "-o", "aln.paf.gz"]);
    assert_eq!(o.status.code(), Some(2));
    assert!(text(&o.stderr).contains("is an input"));
}

#[test]
fn call_writes_four_files() {
    let p = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cli_sim");
    let p = p.to_str().unwrap();
    let o = mmhap(&["call", "--paf", "aln.paf.gz", "hap1.fa.gz", "hap2.fa.gz", "-o", p, "-W", "50k"]);
    assert_eq!(o.status.code(), Some(2)); // -W takes a number
    let o = mmhap(&["call", "--paf", "aln.paf.gz", "hap1.fa.gz", "hap2.fa.gz", "-o", p, "-W", "50000"]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(o.stdout.is_empty());
    for (f, lines) in [("windows", 1 + 1 + 6 + 4 + 1), ("blocks", 1 + 1 + 4)] {
        let t = std::fs::read_to_string(format!("{p}.{f}.tsv")).unwrap();
        assert!(t.starts_with("#mm {"));
        assert_eq!(t.lines().count(), lines, "{f}");
    }
    assert!(std::fs::read_to_string(format!("{p}.summary.tsv")).unwrap().contains("\nsnps\t2804\n"));
    assert!(std::fs::read(format!("{p}.vcf.gz")).unwrap().starts_with(&[0x1f, 0x8b]));
}

/// The index gives, for any region, the records that a scan of the VCF gives.
#[test]
fn the_vcf_is_indexed() {
    use mmbt::tabix::{Query, open_index};
    use mmhap::compare::index_vcf;
    let p = Path::new(env!("CARGO_TARGET_TMPDIR")).join("cli_index");
    let vcf = p.with_extension("vcf.gz");
    let (tbi, csi) = (p.with_extension("vcf.gz.tbi"), p.with_extension("vcf.gz.csi"));
    // an index an earlier run left, which htslib would read first
    std::fs::write(&csi, "old").unwrap();
    let o = mmhap(&["call", "--paf", "aln.paf.gz", "hap1.fa.gz", "hap2.fa.gz", "-o", p.to_str().unwrap()]);
    assert!(o.status.success(), "{}", text(&o.stderr));
    assert!(tbi.exists() && !csi.exists());
    let data = std::fs::read(&vcf).unwrap();
    let mut all = String::new();
    std::io::Read::read_to_string(&mut mmft::io::input::open(&vcf, 1).unwrap().0, &mut all).unwrap();
    let records: Vec<(&str, u64, u64, &str)> = all
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let pos: u64 = f[1].parse().unwrap();
            let end = f[7].split(';').find_map(|x| x.strip_prefix("END=")).map_or(pos + f[3].len() as u64 - 1, |e| e.parse().unwrap());
            (f[0], pos, end, l)
        })
        .collect();
    assert!(records.len() > 2800);
    let check = |found_some: &mut usize| {
        let (index, _) = open_index(&vcf).unwrap();
        let mut q = Query::new(&data, &index, "vcf");
        for i in 0..200 {
            let (seq, pos, ..) = records[i * 7919 % records.len()];
            let (from, to) = (pos.saturating_sub(i as u64 * 40).max(1), pos + i as u64 * 60);
            let mut out = vec![];
            q.region(&format!("{seq}:{from}-{to}"), &mut out).unwrap();
            let want: Vec<&str> = records.iter().filter(|r| r.0 == seq && r.1 <= to && r.2 >= from).map(|r| r.3).collect();
            assert_eq!(text(&out).lines().collect::<Vec<_>>(), want, "{seq}:{from}-{to}");
            *found_some += usize::from(!want.is_empty());
        }
    };
    let mut n = 0;
    check(&mut n);
    // a longer sequence than a .tbi can hold
    assert_eq!(index_vcf(&vcf, (1 << 29) + 1, 2).unwrap(), csi);
    assert!(csi.exists() && !tbi.exists());
    check(&mut n);
    assert_eq!(n, 400);
}

#[test]
fn paftools_to_stdout() {
    let o = mmhap(&["call", "--quiet", "--paftools", "--paf", "aln.paf.gz"]);
    assert!(o.status.success());
    assert!(text(&o.stdout).starts_with("V\th1_chr1\t") || text(&o.stdout).starts_with("R\th1_chr1\t"));
    let want = std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sim/call.err")).unwrap();
    assert_eq!(text(&o.stderr), text(&want));
}
