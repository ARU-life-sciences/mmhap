#!/usr/bin/env python3
"""Checks `mmhap call`'s output against the haplotypes, from the files alone: in every block, putting
the VCF's alleles into haplotype 1 must give haplotype 2, and H2POS and H2STRAND must say where
haplotype 2 reads each ALT.

    roundtrip.py PREFIX hap1.fa[.gz] hap2.fa[.gz]

Bases that are not A, C, G or T in either haplotype match anything (nothing is called there).
Also checks windows.tsv, blocks.tsv and summary.tsv against the VCF. Exit 1 if anything is wrong.
"""
import collections, gzip, sys

import numpy as np

prefix, f1, f2 = sys.argv[1:4]
COMP = bytes.maketrans(b"ACGT", b"TGCA")


def fasta(p):
    raw = (gzip.open if p.endswith("gz") else open)(p, "rb").read()
    out = {}
    for rec in raw.split(b">")[1:]:
        h, _, s = rec.partition(b"\n")
        out[h.split()[0].decode()] = s.replace(b"\n", b"").upper()
    return out


def table(name):
    rows = [l.rstrip("\n").split("\t") for l in open(f"{prefix}.{name}.tsv") if not l.startswith("#")]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


h1, h2 = fasta(f1), fasta(f2)
recs = collections.defaultdict(list)
last, order = None, 0
kinds = collections.Counter()
seen = {}
others = collections.Counter()
for l in gzip.open(f"{prefix}.vcf.gz", "rt"):
    if l[0] == "#":
        continue
    c, pos, _, r, a, _, _, info, _, gt = l.rstrip("\n").split("\t")
    i = dict(x.split("=") for x in info.split(";"))
    if i.get("SVTYPE") in ("INV", "BND"):
        others[i["SVTYPE"]] += 1
        order += c == seen.get("c") and int(pos) - 1 < seen["p"]
        seen = {"c": c, "p": int(pos) - 1}
        continue
    pos = int(pos) - 1
    order += c == seen.get("c") and pos < seen["p"]
    seen = {"c": c, "p": pos}
    recs[int(i["BLOCK"])].append((pos, r, a, i))
    pad = len(r) != len(a) and r[0] == a[0]
    k = "snps" if len(r) == len(a) == 1 else "insertions" if pad and len(r) == 1 else "deletions" if pad and len(a) == 1 else "complex"
    kinds[k] += 1

ok = np.zeros(256, bool)
ok[list(b"ACGT")] = True
bad = badpos = 0
bases = 0
call = 0
for b in table("blocks"):
    n, c, s, e = int(b["block"]), b["sequence"], int(b["start"]), int(b["end"])
    t, q = h1[c], h2[b["h2_sequence"]]
    at, out = s, []
    for pos, r, a, i in recs.pop(n, []):
        r, a = r.encode(), a.encode()
        p = int(i["H2POS"]) - 1
        have = q[p : p + len(a)]
        if i["H2STRAND"] == "-":
            have = have.translate(COMP)[::-1]
        # the base before an indel is haplotype 1's, and a SNP there has its own record
        if len(r) != len(a) and r[0] == a[0]:
            have = a[:1] + have[1:]
        if have != a or t[pos : pos + len(r)] != r or i["H2NAME"] != b["h2_sequence"] or i["H2STRAND"] != b["strand"]:
            badpos += 1
        # an indel's first base is the one before it, and may hold a SNP written already
        if len(r) != len(a) and r[0] == a[0]:
            pos, r, a = pos + 1, r[1:], a[1:]
        if pos < at:
            print("overlap", n, pos, at, r[:30], a[:30])
            break
        out += [t[at:pos], a]
        at = pos + len(r)
    out = b"".join(out + [t[at:e]])
    want = q[int(b["h2_start"]) : int(b["h2_end"])]
    if b["strand"] == "-":
        want = want.translate(COMP)[::-1]
    x, y = np.frombuffer(out, np.uint8), np.frombuffer(want, np.uint8)
    if len(x) != len(y) or np.any((x != y) & ok[x] & ok[y]):
        bad += 1
        if bad <= 5:
            k = int(np.argmax(x[: min(len(x), len(y))] != y[: min(len(x), len(y))]))
            print("  first difference at", k, x[max(0, k - 20) : k + 20].tobytes(), y[max(0, k - 20) : k + 20].tobytes())
            print("block", n, c, s, e, b["strand"], "does not give haplotype 2", len(x), len(y))
    bases += len(want)
    call += int(b["callable"])

s = {r["measure"]: r["value"] for r in table("summary")}
w = collections.Counter()
for r in table("windows"):
    for k in ("callable", "snps", "insertions", "deletions", "complex"):
        w[k] += int(r[k])
wrong = [k for k in ("snps", "insertions", "deletions", "complex") if not kinds[k] == w[k] == int(s[k])]
wrong += ["inversions"] if others["INV"] != int(s["inversions"]) or others["BND"] != 2 * int(s["breakend_pairs"]) else []
wrong += ["callable"] if not call == w["callable"] == int(s["callable_bases"]) else []
print(f"{s['blocks']} blocks, {bases} haplotype 2 bases: {bad} blocks wrong; {sum(kinds.values())} records {dict(kinds)}: "
      f"{badpos} with a wrong H2POS, {order} out of order, {len(recs)} blocks unknown; tables that disagree: {wrong or 'none'}")
sys.exit(bool(bad or badpos or order or recs or wrong))
