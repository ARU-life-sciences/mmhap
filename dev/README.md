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
