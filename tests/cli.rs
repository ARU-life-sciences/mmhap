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

#[test]
fn paftools_to_stdout() {
    let o = mmhap(&["call", "--quiet", "--paftools", "--paf", "aln.paf.gz"]);
    assert!(o.status.success());
    assert!(text(&o.stdout).starts_with("V\th1_chr1\t") || text(&o.stdout).starts_with("R\th1_chr1\t"));
    let want = std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/sim/call.err")).unwrap();
    assert_eq!(text(&o.stderr), text(&want));
}
