#!/usr/bin/env python3
"""Puts OUT/rows/*.tsv together: table.py species.tsv OUT > species_table.tsv; says what is missing."""
import csv, glob, sys

want = {r["tolid"] for r in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
rows, head = {}, None
for p in sorted(glob.glob(sys.argv[2] + "/rows/*.tsv")):
    for l in csv.reader(open(p), delimiter="\t"):
        if l[0] == "species":
            head = head or l
            if l != head:
                sys.exit(f"{p} has other columns: made by another version?")
        else:
            rows[l[head.index("tolid")]] = l
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(head)
w.writerows(sorted(rows.values()))
missing = sorted(want - rows.keys())
print(f"{len(rows)} of {len(want)} species" + (f"; missing: {' '.join(missing[:20])}{' ...' if len(missing) > 20 else ''}" if missing else ""), file=sys.stderr)
