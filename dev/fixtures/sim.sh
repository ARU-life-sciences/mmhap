#!/usr/bin/env bash
# Makes tests/data/sim: the simulated pair (examples/simulate.rs, seed 1) and what paftools.js call
# makes of its alignment. Needs the module minimap2/2.28--he4a0461_1 and mmft.
#   dev/fixtures/sim.sh SIMULATED_DIR     (cargo run --example simulate -- 1 SIMULATED_DIR)
set -euo pipefail
S=$(realpath "$1")
D=$(cd "$(dirname "$0")/../.." && pwd)/tests/data/sim
mkdir -p "$D"
paftools.js call "$S/aln.paf" > "$S/call.txt" 2> "$S/call.err"
paftools.js call -f "$S/hap1.fa" -s hap2 "$S/aln.paf" > "$S/call.vcf" 2> "$S/call.vcf.err"
cmp "$S/call.err" "$S/call.vcf.err"
for h in hap1 hap2; do
    mmft wrap --quiet "$S/$h.fa" -o "$D/$h.fa.gz"
    mmft faidx --quiet "$D/$h.fa.gz"
done
for f in aln.paf truth.tsv call.txt call.vcf; do gzip -9nc "$S/$f" > "$D/$f.gz"; done
cp "$S/call.err" "$D/call.err"
