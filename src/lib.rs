//! # mmhap
//!
//! Compares the two haplotypes of a diploid assembly: the SNPs and indels
//! between them, and heterozygosity per window. Part of the mm* family:
//! alignments and the choice of the allelic ones come from mmat, sequence
//! from mmft, VCF from mmvt.
//!
//! - [`compare`]: the allelic blocks of a PAF, their differences as a
//!   normalised VCF, and counts per window and genome-wide.
//! - [`call`]: the differences along one alignment.
//! - [`paftools`]: `paftools.js call`, on a PAF with `cs:Z:` tags.

pub mod call;
pub mod compare;
pub mod paf;
pub mod paftools;
