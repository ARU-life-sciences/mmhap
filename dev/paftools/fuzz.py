#!/usr/bin/env python3
"""Random PAFs through `mmhap call --paftools` and the repaired paftools.js (fix.py): text, VCF and
stderr must be the same, byte for byte.

    fuzz.py MMHAP fixed.js SEED0 N      (module minimap2/2.28--he4a0461_1 loaded; TMPDIR on local disk)

Each seed makes a small reference (with Ns) and overlapping alignments of both strands on it, with
short and long cs, indels at their ends and at a sequence's first base, and records that do not count:
short, low MAPQ, secondary, unmapped, without cs. mmhap gets the lines shuffled, paftools.js sorted.
KEEP=1 keeps the folder. Exit 1 if anything differs.
"""
import os, random, shutil, subprocess, sys, tempfile

mmhap, js, seed0, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
w = tempfile.mkdtemp(prefix="mmhap_fuzz.")


def case(seed):
    rng = random.Random(seed)
    d = f"{w}/{seed}"
    os.mkdir(d)
    names = rng.sample(["chr1", "chr10", "chr2", "Z", "a_1"], rng.randint(1, 3))
    ref = {}
    for c in names:
        s = "".join(rng.choices("ACGTacgtN", [20] * 4 + [5] * 4 + [1], k=rng.randint(700, 4000)))
        ref[c] = s
    with open(f"{d}/ref.fa", "w") as f:
        for c, s in ref.items():
            f.write(f">{c}\n" + "".join(s[i : i + 60] + "\n" for i in range(0, len(s), 60)))
    lines = []
    near = {c: [0, len(ref[c])] for c in names}  # ends to share, so that alignments abut
    for k in range(rng.randint(1, 14)):
        c = rng.choice(names)
        s = ref[c]
        t0 = rng.choice(near[c]) if rng.random() < 0.4 else rng.randrange(len(s))
        t0 = min(t0, len(s) - 2)
        t1 = min(len(s), t0 + rng.choice([50, 200, 400, 1000, 3000]) + rng.randint(0, 60))
        x, ql, cs, m, cols = t0, 0, [], 0, 0
        long = rng.random() < 0.2
        gap_next = rng.random() < 0.15
        while x < t1:
            if not gap_next:
                l = min(t1 - x, rng.choice([1, 3, 20, 100]) + rng.randint(0, 20))
                cs.append("=" + s[x : x + l].upper().replace("N", "n") if long else f":{l}")
                x += l; ql += l; m += l; cols += l
            gap_next = False
            if x >= t1 and rng.random() < 0.9:
                break
            op = rng.random()
            if op < 0.5 and x < t1:
                r = s[x].lower()
                q = rng.choice([b for b in "acgtn" if b != r])
                cs.append(f"*{r}{q}"); x += 1; ql += 1; cols += 1
            elif op < 0.75:
                l = rng.choice([1, 1, 2, 5, 60, 1100])
                cs.append("+" + "".join(rng.choices("acgtn", [9, 9, 9, 9, 1], k=l))); ql += l; cols += l
            elif x < t1:
                l = min(t1 - x, rng.choice([1, 1, 2, 5, 60, 300, 1100]))
                if l == len(s): l -= 1  # nothing would be left to put the record beside
                cs.append("-" + s[x : x + l].lower()); x += l; cols += l
        near[c] += [t0, t1]
        q0 = rng.randint(0, 500)
        tags = [rng.choice(["tp:A:P"] * 9 + ["tp:A:S", "tp:A:I", "tp:A:i"])]
        if rng.random() < 0.8: tags += [f"cm:i:{k}", "s1:i:9"] + (["s2:i:3"] if rng.random() < 0.9 else [])
        if rng.random() < 0.9: tags.append("cs:Z:" + "".join(cs))
        if rng.random() < 0.2: tags.append("zd:i:1")
        mq = rng.choice([60, 60, 60, 60, 5, 4, 0])
        lines.append("\t".join(map(str, [f"q{rng.randint(1, 3)}", q0 + ql + 7, q0, q0 + ql, rng.choice("+-"), c, len(s), t0, t1, m, cols, mq] + tags)))
    if rng.random() < 0.2:
        lines.append("q9\t100\t0\t0\t*\t*\t0\t0\t0\t0\t0\t0")
    rng.shuffle(lines)
    open(f"{d}/in.paf", "w").write("".join(l + "\n" for l in lines))
    o = ["-l", rng.choice([50, 100, 300]), "-L", rng.choice([100, 300, 600]), "-q", rng.choice([0, 5]), "-g", rng.choice([10, 50, 100])]
    o = " ".join(map(str, o))
    open(f"{d}/run", "w").write(
        f"LC_ALL=C sort -k6,6 -k8,8n in.paf > s.paf; k8 {js} call {o} s.paf > js.txt 2> js.err || touch crash; k8 {js} call {o} -f ref.fa -s x s.paf > js.vcf 2> js.verr || touch crash\n"
    )
    return d, o


cases = [case(seed0 + i) for i in range(n)]
# one container for all of them: starting it is most of the time
subprocess.run(["minimap2-exec", "bash", "-c", f"for d in {w}/*/; do cd $d; . ./run; done; true"], check=True)
bad = called = 0
kinds = {}
for d, o in cases:
    if os.path.exists(f"{d}/crash"):
        bad += 1
        print("paftools.js crashed", d, o)
    a = [mmhap, "call", "--quiet", "--paftools", "--paf", f"{d}/in.paf", *o.split()]
    for ext, extra in (("txt", []), ("vcf", ["-f", f"{d}/ref.fa", "-s", "x"])):
        p = subprocess.run(a + extra, capture_output=True, text=True)
        err = "".join(l + "\n" for l in p.stderr.splitlines() if not l.startswith("mmhap: warning"))
        want, werr = open(f"{d}/js.{ext}").read(), open(f"{d}/js.{'err' if ext == 'txt' else 'verr'}").read()
        if p.returncode or p.stdout != want or err != werr:
            bad += 1
            if bad <= 5:
                print("DIFFERS", d, o, ext, p.returncode, p.stderr[:300] if p.returncode else "")
        called += sum(l[0] not in "#R" for l in want.splitlines())
    for l in open(f"{d}/js.txt"):
        f = l.split("\t")
        k = "R" if f[0] == "R" else ("cov1 " if f[4] == "1" else "cov>1 ") + ("ins" if f[6] == "-" else "del" if f[7] == "-" else "snp") + (" at 0" if f[2] == "0" else "")
        kinds[k] = kinds.get(k, 0) + 1
print(f"seeds {seed0}-{seed0 + n - 1}: {2 * n} comparisons, {bad} differ; {called} variants; {dict(sorted(kinds.items()))}")
if os.environ.get("KEEP") != "1":
    shutil.rmtree(w)
sys.exit(bad > 0)
