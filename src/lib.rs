//! Compares the two haplotypes of a diploid assembly: their SNPs, indels and
//! structural variants as VCF, heterozygosity per window, and the stretches
//! where they are the same. [`compare::compare`] does all of it, from
//! alignments that [`align::align`] makes or [`compare::read_paf`] reads. This
//! is the library behind the `mmhap` command, whose outputs the
//! [README](https://github.com/ARU-life-sciences/mmhap#output) describes.
//!
//! # A first comparison
//!
//! Two haplotypes of 20 kb that differ by one SNP and one deletion, with
//! their alignment as PAF:
//!
//! ```
//! use mmhap::compare::{Options, Outputs, compare, index_vcf, read_paf};
//!
//! # let dir = std::env::temp_dir().join(format!("mmhap-doc-{}", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! # let mut x = 1u64;
//! # let mut hap1: Vec<u8> = (0..20_000).map(|_| {
//! #     x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
//! #     b"ACGT"[(x >> 60) as usize & 3]
//! # }).collect();
//! # hap1[4_999..5_002].copy_from_slice(b"GAC");
//! # hap1[11_999..12_005].copy_from_slice(b"CAGTAC");
//! # let mut hap2 = hap1.clone();
//! # hap2[5_000] = b'G';
//! # hap2.drain(12_000..12_003);
//! # let (fa1, fa2, paf, vcf) = (dir.join("hap1.fa"), dir.join("hap2.fa"), dir.join("aln.paf"), dir.join("out.vcf.gz"));
//! # std::fs::write(&fa1, format!(">chr1\n{}\n", String::from_utf8(hap1)?))?;
//! # std::fs::write(&fa2, format!(">chr1_b\n{}\n", String::from_utf8(hap2)?))?;
//! # std::fs::write(&paf, "chr1_b\t19997\t0\t19997\t+\tchr1\t20000\t0\t20000\t19996\t20000\t60\tcg:Z:5000=1X6999=3D7997=\n")?;
//! // indexed on first use, as `samtools faidx` does
//! let hap1 = mmft::Indexed::open_or_build(&fa1, 1)?.expect("lines of even length");
//! let hap2 = mmft::Indexed::open_or_build(&fa2, 1)?.expect("lines of even length");
//!
//! let alignments = read_paf(&paf, &hap1, &hap2, 1)?;
//! let out = Outputs { vcf: &vcf, provenance: None, insertions: None };
//! let c = compare(alignments, &hap1, &hap2, None, &Options::default(), out)?;
//!
//! assert_eq!((c.summary.n.snps, c.summary.n.deletions), (1, 1));
//! assert_eq!(c.summary.n.callable, 19_997); // the 3 deleted bases are not callable
//!
//! let index = index_vcf(&vcf, 20_000, 1)?;
//! assert!(index.ends_with("out.vcf.gz.tbi"));
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! # Cookbook
//!
//! **Align the haplotypes and check them against the reads.** The k-mer table
//! is FastK's or mmkt's (`.ktab`), of the same individual's reads.
//!
//! ```no_run
//! use mmhap::compare::{Options, Outputs, compare};
//! use mmhap::support::Reads;
//! use std::path::Path;
//!
//! let (fa1, fa2) = (Path::new("hap1.fa.gz"), Path::new("hap2.fa.gz")); // plain or BGZF
//! let (hap1, hap2) = (mmft::Indexed::require(fa1)?, mmft::Indexed::require(fa2)?);
//! let alignments = mmhap::align::align((fa1, &hap1), (fa2, &hap2), 8)?;
//! let reads = Reads::open(Path::new("reads.ktab"))?;
//!
//! let opts = Options { threads: 8, sample: "birch".into(), ..Options::default() };
//! let out = Outputs { vcf: Path::new("birch.vcf.gz"), provenance: None, insertions: None };
//! let c = compare(alignments, &hap1, &hap2, Some(&reads), &opts, out)?;
//! let [confirmed, unseen, multi, unknown] = c.summary.n.reads.snps;
//! println!("SNPs: {confirmed} confirmed, {unseen} unseen, {multi} multi, {unknown} unknown");
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! **Heterozygosity along a chromosome,** and the tables the command writes:
//!
//! ```no_run
//! # let (c, hap1, hap2): (mmhap::compare::Comparison, mmft::Indexed, mmft::Indexed) = unimplemented!();
//! // c.windows[i] are the windows of haplotype 1's sequence i
//! for w in c.windows[0].iter().filter(|w| w.callable > 0) {
//!     println!("{:.5}", w.snps as f64 / w.callable as f64);
//! }
//! std::fs::write("birch.windows.tsv", c.windows_table(&hap1, 100_000))?; // Options::window
//! std::fs::write("birch.pairs.tsv", c.pairs.table(&hap1, &hap2))?;
//! std::fs::write("birch.tracts.bed", mmhap::layout::tracts_table(&c.tracts, &hap1, &hap2))?;
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! **The differences along one alignment,** without any files:
//! [`call::edits`]. **Variants as minimap2's `paftools.js call` gives them:**
//! [`paftools::call`].
//!
//! # Modules
//!
//! | Module | What it does |
//! |---|---|
//! | [`compare`] | picks the allelic alignments, writes the VCF, counts per window, block and genome |
//! | [`align`] | aligns the haplotypes, with mmat |
//! | [`bridge`] | joins neighbouring alignments over a long insertion or deletion |
//! | [`call`] | the differences along one alignment |
//! | [`layout`] | pairs of sequences, inversions, breakends, identical tracts |
//! | [`support`] | whether the reads hold both alleles |
//! | [`paftools`] | `paftools.js call`, on a PAF with `cs:Z:` tags |
//! | [`paf`] | reads PAF, plain or compressed |
//!
//! # Conventions
//!
//! - **Haplotypes:** haplotype 1 is the target and the reference of the VCF.
//!   Haplotype 2 is the query.
//! - **Coordinates** are 0-based and half-open, on the forward strand. The VCF
//!   is 1-based.
//! - **Sequences** are numbered as in the FASTA's index ([`mmft::Indexed`]),
//!   from 0.
//! - **Threads:** one unless you ask for more. The results are the same on any
//!   number.
//! - **Errors** are [`anyhow::Error`], with the file or sequence in the message.
//! - **Logging:** some functions write progress and steps to stderr, through
//!   mm-io's run log, only if the program has started one.
//!
//! # Features
//!
//! | Feature | Default | What it adds |
//! |---|---|---|
//! | `cli` | yes | the `mmhap` command, with clap; the library needs none of it |
//!
//! For the library alone: `mmhap = { version = "0.1", default-features = false }`.
//!
//! # Stability
//!
//! mmhap needs Rust 1.91. A new minor version (0.x) may change the API, and
//! the CHANGELOG says how. Types from mmat ([`mmat::Alignment`],
//! [`mmat::Span`]), mmft and rayon are part of the API.

#![warn(missing_docs)]
#![warn(rustdoc::broken_intra_doc_links)]

pub mod align;
pub mod bridge;
pub mod call;
pub mod compare;
pub mod layout;
pub mod paf;
pub mod paftools;
pub mod support;
