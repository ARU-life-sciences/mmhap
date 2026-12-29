//! # mmhap
//!
//! Compares the two haplotypes of a diploid assembly: the SNPs and indels
//! between them, and heterozygosity per window. Part of the mm* family:
//! alignments and the choice of the allelic ones come from mmat, sequence
//! from mmft, VCF from mmvt.
//!
//! - [`compare`]: the allelic blocks of a PAF, their differences as a
//!   normalised VCF, and counts per window and genome-wide.
//! - [`align`]: the alignment, by mmat.
//! - [`bridge`]: neighbouring blocks joined over a long insertion.
//! - [`layout`]: pairs of sequences, inversions, breakends, identical tracts.
//! - [`call`]: the differences along one alignment.
//! - [`support`]: whether the reads hold both alleles.
//! - [`paftools`]: `paftools.js call`, on a PAF with `cs:Z:` tags.
//!
//! ```no_run
//! use mmhap::compare::{compare, read_paf, Options, Outputs};
//!
//! let hap1 = mmft::Indexed::require("hap1.fa.gz")?;
//! let hap2 = mmft::Indexed::require("hap2.fa.gz")?;
//! let alns = read_paf("aln.paf".as_ref(), &hap1, &hap2, 8)?;
//! let out = Outputs { vcf: "birch.vcf.gz".as_ref(), provenance: None, insertions: None };
//! let c = compare(alns, &hap1, &hap2, None, &Options::default(), out)?;
//! println!("{} SNPs in {} bases", c.summary.n.snps, c.summary.n.callable);
//! # Ok::<(), anyhow::Error>(())
//! ```

pub mod align;
pub mod bridge;
pub mod call;
pub mod compare;
pub mod layout;
pub mod paf;
pub mod paftools;
pub mod support;
