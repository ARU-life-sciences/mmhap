//! Writes a simulated pair of haplotypes with known differences
//! (tests/common/mod.rs says what is in it):
//!
//!     cargo run --example simulate -- SEED DIR
//!
//! DIR/hap1.fa, DIR/hap2.fa, DIR/aln.paf (the true alignment, cg:Z: and
//! cs:Z:) and DIR/truth.tsv.

#[path = "../tests/common/mod.rs"]
mod common;

fn main() -> anyhow::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let [_, seed, dir] = &a[..] else { anyhow::bail!("usage: simulate SEED DIR") };
    let p = common::simulate(seed.parse()?);
    let d = std::path::Path::new(dir);
    std::fs::create_dir_all(d)?;
    std::fs::write(d.join("hap1.fa"), common::fasta(&p.hap1))?;
    std::fs::write(d.join("hap2.fa"), common::fasta(&p.hap2))?;
    std::fs::write(d.join("aln.paf"), &p.paf)?;
    std::fs::write(d.join("truth.tsv"), common::truth_tsv(&p.truth))?;
    Ok(())
}
