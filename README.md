# mmhap

mmhap is a command-line tool and Rust library that compares the two haplotypes of a diploid
assembly. It aligns them (FASTA in), or reads your alignment (PAF), and writes their SNPs, indels and
structural variants as VCF, with tables of heterozygosity, long insertions and identical tracts. It
checks alleles against the reads' k-mers, and can call as minimap2's `paftools.js call` does.

## Install

```sh
cargo install mmhap      # or a binary: https://github.com/ARU-life-sciences/mmhap/releases
```

Building needs Rust 1.91 or later, on Linux or macOS. The binaries are for Linux x86_64 and macOS (arm64 and
x86_64).

## Usage

```sh
mmhap call hap1.fa.gz hap2.fa.gz -o birch                       # align, and call the differences
mmhap call --reads reads.ktab hap1.fa.gz hap2.fa.gz -o birch    # and check them against the reads
mmbt query birch.vcf.gz OZ260445.1:1-100000                     # the variants in a region (or tabix)

minimap2 -cx asm5 --cs hap1.fa.gz hap2.fa.gz > aln.paf          # or bring your own alignment
mmhap call --paf aln.paf hap1.fa.gz hap2.fa.gz -o birch

mmhap call --paftools --paf aln.paf -f hap1.fa.gz > calls.vcf   # as paftools.js call -f
```

The FASTAs may be plain or BGZF. A PAF has haplotype 2 as the query, and each alignment needs its
path: a `cg:Z:` tag with `=` and `X`, or a `cs:Z:` tag.

| Option | What it is for |
|---|---|
| `-o PREFIX` | names of the output files |
| `--reads TABLE` | k-mer table of the reads, from FastK or [mmkt](https://github.com/ARU-life-sciences/mmkt) (`.ktab`) |
| `--paf PAF` | an alignment to use; without it, mmhap aligns with [mmat](https://github.com/ARU-life-sciences/mmat) |
| `-W BP` | window length (default 100,000) |
| `-t BP` | shortest identical tract (default 1,000,000) |
| `-s NAME` | sample name in the VCF |
| `-j N` | threads |
| `--paftools` | the rules and output of `paftools.js call`, with its options `-l -L -q -g -f -s` |

**Which alignments count.** Two haplotypes' alignments include some between paralogous copies, which
would give false heterozygous sites. mmhap keeps the one-to-one set that mmat's `net` picks by chain
score, so each base of either haplotype is compared at most once. Neighbouring alignments are joined
over the insertion or deletion between them.

**Indels** are left-aligned, as `bcftools norm` does it, but within the alignment. `bcftools norm`
can move an indel past a SNP of the same haplotype, and the two records then describe a haplotype
that is not there. mmhap moves both, so all the records together turn haplotype 1 into haplotype 2.

**Reads.** With `--reads`, mmhap looks up the k-mer across each allele. K-mers that both haplotypes
share give the depth of two copies. At a true heterozygous site each allele is at the depth of one.

### Library

```rust
use mmhap::compare::{compare, read_paf, Options, Outputs};

let hap1 = mmft::Indexed::require("hap1.fa.gz")?;
let hap2 = mmft::Indexed::require("hap2.fa.gz")?;
let alns = read_paf("aln.paf".as_ref(), &hap1, &hap2, 8)?; // or mmhap::align::align
let out = Outputs { vcf: "birch.vcf.gz".as_ref(), provenance: None, insertions: None };
let c = compare(alns, &hap1, &hap2, None, &Options::default(), out)?;
println!("{} SNPs in {} bases", c.summary.n.snps, c.summary.n.callable);
```

The API docs are a guide to the library, with tested examples: [docs.rs/mmhap](https://docs.rs/mmhap).

## Output

`PREFIX.vcf.gz` is on haplotype 1's coordinates, with genotype `0|1`. Insertions and deletions of any
length have their sequence in REF and ALT, and `SVTYPE` and `SVLEN` from 50 bases. Inversions are
`<INV>`. Breakends (`BND`) are places where haplotype 2 joins two chromosomes of haplotype 1.
Its index is `PREFIX.vcf.gz.tbi`, or `.csi` where a sequence of haplotype 1 is longer than 512 Mb.

| INFO | Meaning |
|---|---|
| `H2NAME`, `H2POS`, `H2STRAND` | haplotype 2's sequence, position (from 1, forward strand) and strand for ALT |
| `BLOCK` | the alignment block, a line of `PREFIX.blocks.tsv` |
| `KC1`, `KC2` | with `--reads`: times the reads hold haplotype 1's and 2's allele |

| FILTER, with `--reads` | Meaning |
|---|---|
| `PASS` | the reads hold each allele at the depth of one copy |
| `unseen` | an allele is not in the reads: likely an assembly error |
| `multi` | an allele is there more than once: a repeat, or on both haplotypes |
| `nokmer` | no k-mer tells the alleles apart |

The tables count from 0, ends excluded, and start with a `#mm` line that records the command and its
inputs.

| File | Contents |
|---|---|
| `PREFIX.summary.tsv` | `measure value`: callable bases, SNP rate, ts/tv, SNP classes, CpG transitions, variants by size, tracts |
| `PREFIX.windows.tsv` | callable bases and differences in each window |
| `PREFIX.blocks.tsv` | each block: its place on both haplotypes, strand, chain rank and the same counts |
| `PREFIX.pairs.tsv` | the sequences that pair up, with aligned fractions, and those without a partner |
| `PREFIX.tracts.bed` | stretches where the haplotypes are the same, but for one SNP or long indel in 50 kb |
| `PREFIX.insertions.tsv.gz` | insertions and deletions from 50 bases: both places, target-site duplication, flank identity, sequence |

- **Callable** bases are haplotype 1's bases aligned with one of haplotype 2, both A, C, G or T. Rates
  are per callable base. Sequence without an alignment is never counted as identical.
- **Tracts:** with `--reads`, only differences the reads confirm count against a tract.
- **Complex** is a stretch replaced by another, at least one of them 2 bases or longer.
- **SNP classes** (`C>T`) go from haplotype 1 to haplotype 2. Neither is the ancestor.
- **`snps_per_kb_single_copy`** counts only confirmed SNPs, over the callable sequence that the shared
  k-mers show to be there once in each haplotype.

With `--paftools`, the text or VCF goes to stdout (or `-o FILE`) and the counts to stderr.

## Performance

Silver birch (*Betula pendula*) GCA_965285905.1 against GCA_965285875.1, 404 Mb, on LSF nodes.

| Task | Threads | mmhap | paftools.js 2.28 |
|---|---|---|---|
| `call --reads`, aligning too | 6 | 93 s, 9.4 GB | |
| `call --paf`, minimap2 `asm5` | 3 | 27 s, 0.3 GB | |
| `call --paftools`, VCF | 1 | 2.7 s, 144 MB | 9.8 s, 577 MB |

The first two rows are single runs. The last is the median of 3, both tools in one job.

- **`call`:** the VCF and haplotype 1 give back haplotype 2 in all 5,820 birch blocks (361.1 Mb). On 12
  simulated genomes, all 43,004 planted variants are found and nothing else is.
- **Inversions:** on birch mmhap has 81, SyRI 1.7.1 has 38 of 1 kb or more, and 24 are the same. Most of
  mmhap's others are where minimap2 aligned nothing, so SyRI could not confirm them.
- **`--paftools`:** byte-identical to paftools.js with its errors repaired, on birch and on 14,000
  comparisons of random PAFs. The original paftools.js differs on birch in `QSTRAND` (13,283 of
  734,937 records) and in 14 deletions it should not call.

The scripts are in [`dev/`](dev/README.md).

## Limitations

- The aligner decides much of the result. On birch, confirmed SNPs per kb of single-copy sequence are
  14.1 with mmat and 9.5 with minimap2 `asm5`, which leaves out more of the diverged sequence.
- Confirmed heterozygosity is of the single-copy part of a genome. Where most of it is repeats, the rate
  can differ much from GenomeScope's.
- Breakends join chromosomes only. A segment moved within its chromosome, or duplicated, is not called.
- Diploid assemblies only.
- An indel in a repeat at the very start of a block stays in its block, where `bcftools norm` would
  move it on (`indels_held_at_block_start` in the summary).
- Positions are limited to 2^31, as VCF's integers are.

## Citation and related tools

- [minimap2](https://github.com/lh3/minimap2) and its `paftools.js`: Li (2018),
  [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191).
- [mmat](https://github.com/ARU-life-sciences/mmat): genome alignment, and the one-to-one net.
- [mmvt](https://github.com/ARU-life-sciences/mmvt): VCF writing. [mmbt](https://github.com/ARU-life-sciences/mmbt): its index, and `mmbt query`.
- [mmft](https://github.com/ARU-life-sciences/mmft): FASTA reading.

## Licence

MIT.
