# each disagreement between mmhap's and SyRI's inversions, against minimap2's asm5 alignments and mmhap's blocks
import gzip,csv,collections
pair=dict(l.split('\t')[1:4:2] for l in open("own.pairs.tsv") if l.startswith("pair\t"))
S=[l.rstrip('\n').split('\t') for l in open("syri.sv.tsv")]
S=[(s[0],int(s[1]),int(s[2]),s[7]) for s in S if s[0]!='-' and s[1]!='-']
inv=[s for s in S if s[3]=="INV"]
M=[]
for l in gzip.open("own.vcf.gz","rt"):
    if l[0]!='#' and "SVTYPE=INV" in l:
        f=l.split('\t'); i=dict(x.split('=') for x in f[7].split(';') if '=' in x); M.append((f[0],int(f[1]),int(i['END'])))
P=collections.defaultdict(list)
for l in open("../fixtures/birch/asm5.paf"):
    f=l.split('\t')
    if pair.get(f[5])==f[0]: P[f[5]].append((int(f[7]),int(f[8]),f[4],int(f[11]),int(f[2]),int(f[3])))
BL=collections.defaultdict(list)
rows=[l for l in open("own.blocks.tsv") if not l.startswith("#mm")]
R=list(csv.DictReader(rows,delimiter="\t")); print("block columns:",list(R[0]))
sk=[k for k in R[0] if k in("sequence","seq")][0]
for r in R:
    if r["h2_sequence"]==pair.get(r[sk]): BL[r[sk]].append((int(r["start"]),int(r["end"]),r["strand"]))
def cov(X,c,a,b,st):
    iv=sorted((max(a,x[0]),min(b,x[1])) for x in X[c] if x[2]==st and x[0]<b and x[1]>a); t=0;e=a
    for s,f in iv: s=max(s,e); t+=max(0,f-s); e=max(e,f)
    return t/(b-a)
def ov(a,b): return a[0]==b[0] and min(a[2],b[2])-max(a[1],b[1])>0.5*max(a[2]-a[1],b[2]-b[1])
def touch(a,b): return a[0]==b[0] and min(a[2],b[2])>max(a[1],b[1])
print("\nmmhap's, not SyRI's: length | asm5 minus, plus cover | mmhap minus, plus | SyRI calls touching it")
for m in M:
    if not any(ov(m,s) for s in inv):
        c,a,b=m; t=collections.Counter(s[3] for s in S if touch(m,s))
        print(c,a,b-a,"| %.2f %.2f | %.2f %.2f |"%(cov(P,c,a,b,'-'),cov(P,c,a,b,'+'),cov(BL,c,a,b,'-'),cov(BL,c,a,b,'+')),dict(t))
print("\nSyRI's >=1 kb, not mmhap's")
for s in inv:
    if s[2]-s[1]>=1000 and not any(ov(m,s) for m in M):
        c,a,b,_=s
        print(c,a,b-a,"| %.2f %.2f | %.2f %.2f | mmhap touching"%(cov(P,c,a,b,'-'),cov(P,c,a,b,'+'),cov(BL,c,a,b,'-'),cov(BL,c,a,b,'+')),[(m[1],m[2]-m[1]) for m in M if touch(m,s)])
