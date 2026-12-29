# mmhap

mmhap is a command-line tool and Rust library that compares the two haplotypes of a diploid
assembly. It reads both haplotypes (FASTA) and an alignment between them (PAF), and writes their
SNPs and indels as VCF, with heterozygosity per window and for the genome. It can also call as
minimap2's `paftools.js call` does, with that script's errors put right.

## Install

mmhap is not on crates.io. Building needs Rust 1.91 or later, on Linux or macOS, with
[mmvt](https://github.com/ARU-life-sciences/mmvt) checked out beside it:

```sh
git clone https://github.com/ARU-life-sciences/mmvt
git clone https://github.com/ARU-life-sciences/mmhap
cargo install --path mmhap
```

## Usage

```sh
minimap2 -cx asm5 --cs hap1.fa.gz hap2.fa.gz > aln.paf    # align haplotype 2 with haplotype 1
mmhap call --paf aln.paf hap1.fa.gz hap2.fa.gz -o birch   # birch.vcf.gz and three tables
tabix -p vcf birch.vcf.gz                                 # index the VCF

mmat align -F pafx hap2.fa.gz hap1.fa.gz > aln.paf        # or align with mmat (or FastGA)

mmhap call --paftools --paf aln.paf > calls.txt               # as paftools.js call
mmhap call --paftools --paf aln.paf -f hap1.fa.gz > calls.vcf # as paftools.js call -f
```

The FASTAs may be plain or BGZF. The PAF may be plain, gzip, BGZF or zstd, or `-` for stdin. Each
alignment needs its path: a `cg:Z:` tag with `=` and `X`, or a `cs:Z:` tag.

| Option | What it is for |
|---|---|
| `-o PREFIX` | names of the output files |
| `-W BP` | window length (default 100,000) |
| `-s NAME` | sample name in the VCF |
| `-j N` | threads |
| `--paftools` | the rules and output of `paftools.js call`, with its options `-l -L -q -g -f -s` |

**Which alignments count.** Two haplotypes' alignments include some between paralogous copies, which
would give false heterozygous sites. mmhap keeps the one-to-one set that
[mmat](https://github.com/ARU-life-sciences/mmat)'s `net` picks by chain score, so each base of
either haplotype is compared at most once.

**Indels** are left-aligned, as `bcftools norm` does it, but within the alignment. `bcftools norm`
can move an indel past a SNP of the same haplotype, and the two records then describe a haplotype
that is not there. mmhap moves both, so all the records together turn haplotype 1 into haplotype 2.

### Library

```rust
use mmhap::compare::{compare, read_paf, Options, Outputs};

let hap1 = mmft::Indexed::require("hap1.fa.gz")?;
let hap2 = mmft::Indexed::require("hap2.fa.gz")?;
let alns = read_paf("aln.paf".as_ref(), &hap1, &hap2, 8)?;
let out = Outputs { vcf: "birch.vcf.gz".as_ref(), provenance: None, insertions: None };
let c = compare(alns, &hap1, &hap2, None, &Options::default(), out)?;
println!("{} SNPs in {} bases", c.summary.n.snps, c.summary.n.callable);
```

## Output

`PREFIX.vcf.gz` is on haplotype 1's coordinates, with genotype `0|1`. Indels of any length have their
sequence in REF and ALT.

| INFO | Meaning |
|---|---|
| `H2NAME` | haplotype 2 sequence |
| `H2POS` | where the stretch aligned with ALT starts on it (from 1, forward strand) |
| `H2STRAND` | the strand of haplotype 2 that ALT is on |
| `BLOCK` | the alignment block, a line of `PREFIX.blocks.tsv` |

The tables count from 0, ends excluded, and start with a `#mm` line that records the command and its
inputs.

| File | Contents |
|---|---|
| `PREFIX.windows.tsv` | `sequence start end callable snps insertions deletions complex snps_per_kb` |
| `PREFIX.blocks.tsv` | each block: its place on both haplotypes, strand, chain rank and the same counts |
| `PREFIX.summary.tsv` | `measure value`: callable bases, SNP rate, ts/tv, the six SNP classes, transitions at CpG, indels by size |

- **Callable** bases are haplotype 1's bases aligned with one of haplotype 2, both A, C, G or T. Rates
  are per callable base. Sequence without an alignment is never counted as identical.
- **Complex** is a stretch replaced by another, at least one of them 2 bases or longer.
- **SNP classes** (`C>T`) go from haplotype 1 to haplotype 2. Neither is the ancestor.

With `--paftools`, the text or VCF goes to stdout (or `-o FILE`) and the counts to stderr.

## Performance

Silver birch (*Betula pendula*) GCA_965285905.1 against GCA_965285875.1, 404 Mb, minimap2 2.28 `asm5`
alignment. Medians of 3 runs, all in one job on an AMD EPYC 7713.

| Task | Threads | mmhap | paftools.js 2.28 |
|---|---|---|---|
| `call` | 4 | 4.4 s, 192 MB | |
| `call --paftools`, VCF | 1 | 2.7 s, 144 MB | 9.8 s, 577 MB |

- **`call`:** the VCF and haplotype 1 give back haplotype 2 in all 27,079 birch blocks (317.8 Mb). On 12
  simulated genomes, all 43,004 planted variants are found and nothing else is.
- **`--paftools`:** byte-identical to paftools.js with its errors repaired, on birch and on 14,000
  comparisons of random PAFs. The original paftools.js differs on birch in `QSTRAND` (13,283 of
  734,937 records) and in 14 deletions it should not call.

The scripts are in [`dev/`](dev/README.md).

## Limitations

- The aligner decides much of the result. On birch, minimap2 `asm5` gives 8.8 SNPs per kb and mmat
  14.3. Nearly all the difference is in blocks more than 2% diverged, which mmat aligns more of.
- It does not run an aligner itself.
- Inversions and translocations are not called. An inversion shows as a block on the other strand.
- Long indels have no `SVTYPE`.
- Diploid assemblies only.
- An indel in a repeat at the very start of a block stays in its block, where `bcftools norm` would
  move it on (`indels_held_at_block_start` in the summary).
- Positions are limited to 2^31, as VCF's integers are.

## Citation and related tools

- [minimap2](https://github.com/lh3/minimap2) and its `paftools.js`: Li (2018),
  [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191).
- [mmat](https://github.com/ARU-life-sciences/mmat): genome alignment, and the one-to-one net.
- [mmvt](https://github.com/ARU-life-sciences/mmvt): VCF writing.
- [mmft](https://github.com/ARU-life-sciences/mmft): FASTA reading.

## Licence

MIT.
