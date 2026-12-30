#!/usr/bin/env python3
"""One species' line for the table over species: row.py species.tsv TOLID PREFIX TIMEFILE

The species' columns from species.tsv, every measure of summary.tsv, and:
  gs_kmercov              GenomeScope's depth of one copy, beside mmhap's kmer_depth_one_copy
  chromosome_pairs        pairs of sequences of 1 Mb or more, each half aligned or more
  pair_fraction           the share of haplotype 1 in them
  long_tsd_N, long_tsd_pass_N  insertions and deletions with a target-site duplication (class tsd), by
                          length (50-499, 500-30000), and those the reads confirm
  te_snp_ratio            confirmed long_tsd_500_30000 per 1,000 confirmed SNPs
  seconds, cpu_seconds, peak_mb
"""
import collections, csv, gzip, sys

# an insertion's sequence can be longer than the 131,072 characters csv allows
csv.field_size_limit(1 << 30)
lst, tolid, prefix, timefile = sys.argv[1:5]


def lines(p, opener=open):
    with opener(p, "rt") as f:
        yield from csv.DictReader((l for l in f if not l.startswith("#mm")), delimiter="\t")


row = next(r for r in csv.DictReader(open(lst), delimiter="\t") if r["tolid"] == tolid)
row["gs_kmercov"] = "NA"
if row["kmer_dir"]:
    try:
        model = open(row["kmer_dir"] + "/fastk_genomescope_model.txt").read().split("\n")
        row["gs_kmercov"] = next((f"{float(l.split()[1]):.1f}" for l in model if l.startswith("kmercov ")), "NA")
    except (OSError, ValueError):
        pass
for k in ("path", "hap2", "kmer_dir", "chunk", "ktab"):
    row.pop(k)
measures = {r["measure"]: r["value"] for r in lines(prefix + ".summary.tsv")}
for k in ("kmer_length", "kmer_depth_one_copy", *(f"{a}_{b}" for a in ("snps", "indels") for b in ("confirmed", "unseen", "multi", "unknown")),
          "shared_kmers", "shared_kmers_single_copy", "snps_per_kb_single_copy"):
    measures.setdefault(k, "NA")
row |= measures
pairs = [r for r in lines(prefix + ".pairs.tsv") if r["kind"] == "pair"]
pairs = [r for r in pairs if min(int(r["length"]), int(r["h2_length"])) >= 1e6 and min(float(r["aligned_fraction"]), float(r["h2_aligned_fraction"])) >= 0.5]
row["chromosome_pairs"] = len(pairs)
row["pair_fraction"] = f"{sum(int(r['length']) for r in pairs) / int(row['hap1_bases']):.4f}"
n = collections.Counter()
for r in lines(prefix + ".insertions.tsv.gz", gzip.open):
    if r["class"] == "tsd" and int(r["length"]) <= 30000:
        b = "50_499" if int(r["length"]) < 500 else "500_30000"
        n[b] += 1
        n["pass_" + b] += r["filter"] == "PASS"
reads = row["snps_confirmed"] != "NA"
for b in ("50_499", "500_30000"):
    row["long_tsd_" + b] = n[b]
    row["long_tsd_pass_" + b] = n["pass_" + b] if reads else "NA"
s = int(row["snps_confirmed"]) if reads else 0
row["te_snp_ratio"] = f"{1000 * n['pass_500_30000'] / s:.4f}" if s else "NA"
wall, user, system, kb = open(timefile).read().split()[-4:]
row |= {"seconds": wall, "cpu_seconds": f"{float(user) + float(system):.1f}", "peak_mb": int(kb) // 1024}
w = csv.DictWriter(sys.stdout, list(row), delimiter="\t", lineterminator="\n")
w.writeheader()
w.writerow(row)
