# mmhap

mmhap is a command-line tool and Rust library that compares the two haplotypes of a diploid
assembly. It is being built: it does not call variants yet.

The first version will read a PAF alignment of haplotype 2 against haplotype 1 and write the SNPs
and indels between them as a normalised VCF, with heterozygosity per window and genome-wide. A
`--paftools` mode will write what `paftools.js call` (minimap2) writes.

## Building

Needs Rust 1.91 or later, and [mmvt](https://github.com/ARU-life-sciences/mmvt) checked out beside
this repository.

```sh
cargo build --release
cargo test
```

`dev/README.md` describes the test data.

## Licence

MIT.
