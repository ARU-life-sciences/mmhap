//! The alignment of haplotype 2 with haplotype 1, by mmat.

use anyhow::{Context, Result, bail};
use mmat::align::{AlignOptions, align_each};
use mmat::paf::CigarTag;
use mmat::{Alignment, Genome};
use mmft::Indexed;
use std::path::Path;

/// Aligns haplotype 2 (the query) with haplotype 1 (the target), as
/// `mmat align -F pafx hap2 hap1` does. Sequences are numbered as in the
/// FASTA indexes. mmat puts its temporary files in `$TMPDIR`.
///
/// # Errors
///
/// If a FASTA cannot be read, an index is not of the same sequences as its
/// FASTA, mmat fails, or the haplotypes have no alignments.
pub fn align(hap1: (&Path, &Indexed), hap2: (&Path, &Indexed), threads: usize) -> Result<Vec<Alignment>> {
    let open = |(path, index): (&Path, &Indexed)| {
        let g = Genome::open(path).with_context(|| format!("cannot read {}", path.display()))?;
        let same = g.len() == index.fai.entries.len()
            && index.fai.entries.iter().enumerate().all(|(i, e)| g.name(i).as_bytes() == &e.name[..] && g.seq_len(i) == e.len);
        if !same {
            bail!("the index of {} is not of the same sequences: make it again (`mmft faidx`)", path.display());
        }
        Ok(g)
    };
    let (t, q) = (open(hap1)?, open(hap2)?);
    let mut o = AlignOptions::default();
    (o.threads, o.cigar) = (threads, CigarTag::Eqx);
    let mut out = Vec::new();
    align_each(&q, Some(&t), &o, |a| {
        out.push(a.alignment()?);
        Ok(())
    })
    .context("mmat could not align the haplotypes")?;
    if out.is_empty() {
        bail!("the two haplotypes have no alignments");
    }
    Ok(out)
}
