#!/usr/bin/env bash
# One element of the array over species (list.py makes species.tsv):
#   run.sh MMHAP species.tsv SIZE CHUNK OUT
# For each species: OUT/tar/TOLID.tar (all mmhap's outputs but the VCF, and its log) and a line in
# OUT/rows/SIZE.CHUNK.tsv (row.py). Species whose tar is there are left alone, so a rerun of the
# array goes on where it stopped. Works in /tmp, or for haplotypes of 1.5 Gb and more in OUT/tmp, as
# mmat's temporary files are then too large for a node's /tmp.
set -uo pipefail
BIN=$1 LIST=$2 SIZE=$3 CHUNK=$4 OUT=$5
HERE=$(dirname "$(readlink -f "$0")")
mkdir -p "$OUT/tar" "$OUT/rows" "$OUT/tmp"
base=/tmp
[ "$SIZE" = s ] || base=$OUT/tmp
W=$(mktemp -d "$base/mmhap.XXXXXX")
trap 'rm -rf "$W"' EXIT
export TMPDIR=$W
failed=0
field() { head -1 "$LIST" | tr '\t' '\n' | grep -nx "$1" | cut -d: -f1; }
awk -F'\t' -v s="$SIZE" -v c="$CHUNK" -v a="$(field size)" -v b="$(field chunk)" \
    -v i="$(field tolid)" -v p="$(field path)" -v q="$(field hap2)" -v k="$(field ktab)" -v OFS='\t' \
    '$a==s && $b==c {print $i, $p, $q, $k}' "$LIST" > "$W/todo"
while IFS=$'\t' read -r id h1 h2 ktab; do
    [ -s "$OUT/tar/$id.tar" ] && continue
    d=$W/$id
    mkdir -p "$d/out"
    ok=1
    n=1
    for f in "$h1" "$h2"; do
        # plain gzip cannot be read at random
        if [ -e "$f.gzi" ] && [ -e "$f.fai" ]; then
            for x in "" .fai .gzi; do ln -s "$(readlink -f "$f$x")" "$d/hap$n.fa.gz$x"; done
        else mmft seq --quiet "$f" -o "$d/hap$n.fa.gz" < /dev/null || ok=0; fi
        n=$((n + 1))
    done
    reads=()
    [ "$ktab" = - ] || reads=(--reads "$ktab")
    if [ $ok = 1 ] && /usr/bin/time -o "$d/time" -f '%e %U %S %M' "$BIN" call -j "${LSB_DJOB_NUMPROC:-1}" -s "$id" "${reads[@]}" \
        "$d/hap1.fa.gz" "$d/hap2.fa.gz" -o "$d/out/$id" < /dev/null 2> "$d/out/$id.log"; then
        gzip "$d/out/$id.windows.tsv" "$d/out/$id.blocks.tsv"
        python3 "$HERE/row.py" "$LIST" "$id" "$d/out/$id" "$d/time" >> "$OUT/rows/$SIZE.$CHUNK.tsv" &&
            tar -C "$d/out" --exclude='*.vcf.gz' -cf "$W/$id.tar" . && cp "$W/$id.tar" "$OUT/tar/$id.tar.part" &&
            mv "$OUT/tar/$id.tar.part" "$OUT/tar/$id.tar" || { echo "$id: could not be saved" >&2; failed=1; }
    else
        echo "$id: failed" >&2
        tail -3 "$d/out/$id.log" >&2
        failed=1
    fi
    rm -rf "$d" "$W/$id.tar"
done < "$W/todo"
exit $failed
