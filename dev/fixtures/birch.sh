#!/usr/bin/env bash
# The birch fixture: dhBetPend1 hap2 (GCA_965285905.1) against hap1 (GCA_965285875.1), the two
# alignments mmhap is tested on, and what paftools.js call (the minimap2 2.28 module's) makes of
# the minimap2 one. Submit from the fixture folder on Lustre (compute nodes can't write /software):
#   bq -q yesterday -m 16G -n 1 -t 1h -J mmhap_birch -l minimap2/2.28--he4a0461_1 -- bash /software/team301/mmhap/dev/fixtures/birch.sh OUT PAFS
# PAFS holds birch_asm5.paf (minimap2 -cx asm5 --cs -t 8 hap1 hap2) and birch_mmat.paf
# (mmat align hap2 hap1 -F pafx -t 8, mmat 9c54bd2). mmat's bench/net_birch.sh makes both.
set -euo pipefail
OUT=$1 PAFS=$2
export TMPDIR=/tmp
R=/lustre/scratch122/tol/data/2/a/3/d/6/d/Betula_pendula/assembly/release
cd "$OUT"
for h in "hap1 GCA_965285875.1" "hap2 GCA_965285905.1"; do
    set -- $h
    for x in "" .fai .gzi; do ln -sfn "$R/dhBetPend1.$1.1/insdc/$2.fa.gz$x" "$1.fa.gz$x"; done
done
gzip -c "$PAFS/birch_mmat.paf" > mmat.paf.gz &
LC_ALL=C sort -k6,6 -k8,8n "$PAFS/birch_asm5.paf" > asm5.paf
paftools.js version > paftools.version
paftools.js call asm5.paf > asm5.call.txt 2> asm5.call.err &
paftools.js call -f hap1.fa.gz -s hap2 asm5.paf > asm5.call.vcf 2> asm5.call.vcf.err
wait
minimap2-exec cat /usr/local/bin/paftools.js > paftools.js
sha256sum asm5.paf asm5.call.txt asm5.call.vcf mmat.paf.gz > SHA256SUMS
wc -l asm5.paf asm5.call.txt asm5.call.vcf
cat paftools.version asm5.call.err
