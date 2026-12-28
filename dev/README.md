# dev: test data

## The simulated pair: tests/data/sim

Two haplotypes with known differences and the true alignment between them (no aligner involved).
`tests/common/mod.rs` says what is planted; the tests make other seeds as they run. The committed
copy is seed 1, with what `paftools.js call` (minimap2 2.28) writes for it. To remake it:

```sh
cargo run --example simulate -- 1 DIR
module load minimap2/2.28--he4a0461_1
dev/fixtures/sim.sh DIR
```

- `hap1.fa.gz`, `hap2.fa.gz` (BGZF, indexed); `aln.paf.gz`, hap2 against hap1, `cg:Z:` (=/X) and `cs:Z:`
- `truth.tsv.gz`: each difference as planted, not normalised; `copy` is `paralog` for those in
  `h2_dup`, the second copy of h1_chr2:70,000-130,000, which should not be called
- `call.txt.gz`, `call.vcf.gz`, `call.err`: `paftools.js call`, without and with `-f hap1.fa -s hap2`

## The birch pair: on Lustre, not in the repository

`/lustre/scratch122/tol/teams/blaxter/users/mb39/mmhap/fixtures/birch`, made by
`dev/fixtures/birch.sh`: dhBetPend1 hap2 (GCA_965285905.1, 411.7 Mb) against hap1 (GCA_965285875.1,
404.4 Mb).

- `asm5.paf`: minimap2 2.28 `-cx asm5 --cs`, sorted as `paftools.js call` asks; 28,961 records
- `mmat.paf.gz`: `mmat align -F pafx`, 940,297 records
- `asm5.call.txt`, `asm5.call.vcf`, `asm5.call.err`: `paftools.js call` on `asm5.paf`; 734,937 VCF records
- `paftools.js`: the script that made them (2.28-r1209; its `call` is the same in 2.31-r1302)

# dev/paftools: `--paftools` against paftools.js

`fix.py` writes paftools.js with the bugs that mmhap does not copy put right (`src/paftools.rs` lists
them); `fuzz.py` compares `mmhap call --paftools` with it on random PAFs: text, VCF and stderr, byte
for byte. 2026-12-28, minimap2 2.28's script: seeds 1000-7999, 14,000 comparisons, 0 differ (about
40 s for 1,000 seeds). On birch's `asm5.paf` the output is identical too (758,559 lines of text,
734,953 of VCF); against the script as it comes, 14 deletions that are partly covered twice are left
out, and QSTRAND differs in 13,283 of 734,937 records.

```sh
module load minimap2/2.28--he4a0461_1
python3 dev/paftools/fix.py BIRCH/paftools.js fixed.js
python3 dev/paftools/fuzz.py target/release/mmhap $PWD/fixed.js 1000 1000
```

# dev/roundtrip.py: `mmhap call` against the haplotypes

Reads only the output files and the FASTAs. In every block, putting the VCF's alleles into haplotype
1 must give haplotype 2; H2POS and H2STRAND must point at the right bases; the tables must agree with
the VCF. 2026-12-28, birch: 0 of 27,079 blocks wrong from `asm5.paf` (3,136,234 records) and 0 of
47,118 from `mmat.paf.gz` (5,696,104 records). `bcftools norm -f` (1.20) moves none of the first and
159 of the second, the 159 that mmhap counts as held at the start of their block.

```sh
mmhap call --paf aln.paf hap1.fa.gz hap2.fa.gz -o out
python3 dev/roundtrip.py out hap1.fa.gz hap2.fa.gz
```
