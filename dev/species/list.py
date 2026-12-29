#!/usr/bin/env python3
"""The species to run and the jobs to run them in.

    tolasm --pairs --level chromosome --released -f species,tolid,project,group,class,order,family,\\
accession,ploidy,gs_haploid_mb,gs_het_pct,path,hap2,kmer_dir > pairs.list
    list.py pairs.list species.tsv [--pilot N]

species.tsv has a line for each species, with the haplotypes' sizes (from their .fai), its k-mer table
and `size` (s: haplotype 1 under 1.5 Gb; m: under 5 Gb; l) and `chunk`, the element of that size's job
array it runs in. --pilot N takes N species, spread over groups and sizes.
"""
import collections, csv, os, random, sys
from concurrent.futures import ThreadPoolExecutor

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
pilot = int(sys.argv[sys.argv.index("--pilot") + 1]) if "--pilot" in sys.argv else 0


def look(r):
    for k in ("path", "hap2"):
        try:
            with open(r[k] + ".fai") as f:
                n = sum(int(l.split("\t")[1]) for l in f)
        except OSError:
            # no index: a guess, about 0.27 bytes of gzip a base
            n = int(os.path.getsize(os.path.realpath(r[k])) / 0.27)
        r["hap1_size" if k == "path" else "hap2_size"] = n
    t = os.path.join(r["kmer_dir"], "fastk.ktab") if r["kmer_dir"] else ""
    r["ktab"] = t if t and os.path.exists(t) else "-"
    return r


with ThreadPoolExecutor(32) as ex:
    rows = list(ex.map(look, rows))
if pilot:
    random.seed(1)
    by = collections.defaultdict(list)
    for r in sorted(rows, key=lambda r: r["hap1_size"]):
        by[r["group"]].append(r)
    picked = []
    while len(picked) < pilot and any(by.values()):
        for g in sorted(by, key=lambda g: -len(by[g])):
            if by[g] and len(picked) < pilot:
                picked.append(by[g].pop(random.randrange(len(by[g]))))
    rows = picked
room = {"s": 3e9, "m": 1, "l": 1}
used, chunk = collections.Counter(), collections.Counter()
for r in sorted(rows, key=lambda r: r["hap1_size"]):
    s = r["size"] = "s" if r["hap1_size"] < 1.5e9 else "m" if r["hap1_size"] < 5e9 else "l"
    if chunk[s] == 0 or used[s] + r["hap1_size"] > room[s]:
        chunk[s] += 1
        used[s] = 0
    used[s] += r["hap1_size"]
    r["chunk"] = chunk[s]
with open(sys.argv[2], "w") as f:
    w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sorted(rows, key=lambda r: (r["size"], r["chunk"], r["hap1_size"])))
print(f"{len(rows)} species; chunks: {dict(chunk)}; {sum(r['ktab'] != '-' for r in rows)} with a k-mer table")
