# Changelog

## 0.1.0 (Hesperomannia)

First release.

- The library is documented throughout: a guide with tested examples, and every public item.
- `mmhap call` indexes its VCF: `PREFIX.vcf.gz.tbi`, as `tabix -p vcf` writes, or `.csi` where a sequence of
  haplotype 1 is longer than 512 Mb (`compare::index_vcf` in the library).
- `mmhap call hap1 hap2`: aligns the haplotypes itself, with mmat; `--paf` is optional.
- Neighbouring blocks are joined over the insertion or deletion between them.
- Structural variants in the VCF: `SVTYPE` and `SVLEN` on insertions and deletions of 50 bases or more, `<INV>`,
  and breakends where haplotype 2 joins two chromosomes of haplotype 1.
- `PREFIX.insertions.tsv.gz` (both alleles' places, target-site duplication, flank identity, sequence),
  `PREFIX.pairs.tsv` (which sequences pair up) and `PREFIX.tracts.bed` (long identical stretches, `--min-tract`).
- `mmhap call --paf ALN hap1 hap2 -o PREFIX`: SNPs and indels between two haplotypes from a PAF (`cg:Z:` with
  `=` and `X`, or `cs:Z:`), along the one-to-one alignments `mmat net` keeps. Writes a VCF with indels
  left-aligned, and tables per window, per block and for the genome.
- `mmhap call --reads TABLE`: checks each allele against the reads' k-mers (FastK or mmkt table). The VCF gets
  `KC1`, `KC2` and FILTER (`PASS`, `unseen`, `multi`, `nokmer`), and the tables the counts of each.
- `mmhap call --paftools`: `paftools.js call` (minimap2 2.28), as text or VCF, with five errors of its
  put right (listed in `src/paftools.rs`).
- The crate, its CI, and test data: a simulated pair of haplotypes with known differences
  (`examples/simulate.rs`), and the script for the birch pair (`dev/fixtures/birch.sh`).
