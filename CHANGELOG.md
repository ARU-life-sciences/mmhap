# Changelog

## Unreleased

- `mmhap call --paf ALN hap1 hap2 -o PREFIX`: SNPs and indels between two haplotypes from a PAF (`cg:Z:` with
  `=` and `X`, or `cs:Z:`), along the one-to-one alignments `mmat net` keeps. Writes a VCF with indels
  left-aligned, and tables per window, per block and for the genome.
- `mmhap call --reads TABLE`: checks each allele against the reads' k-mers (FastK or mmkt table). The VCF gets
  `KC1`, `KC2` and FILTER (`PASS`, `unseen`, `multi`, `nokmer`), and the tables the counts of each.
- `mmhap call --paftools`: `paftools.js call` (minimap2 2.28), as text or VCF, with five errors of its
  put right (listed in `src/paftools.rs`).
- The crate, its CI, and test data: a simulated pair of haplotypes with known differences
  (`examples/simulate.rs`), and the script for the birch pair (`dev/fixtures/birch.sh`).
