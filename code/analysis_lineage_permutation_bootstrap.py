#!/usr/bin/env python3
"""Enrichment, confidence intervals, permutation test and bootstrap.

Computes the Tat counts per group, the Fisher exact tests and Katz
confidence intervals for each fold enrichment, the label-permutation test on
the Planctomycetota/other-phyla contrast, and the binomial bootstrap on the
Planctomycetota Tat share. Also tabulates provenance (isolate versus
metagenome-assembled genome) and the MNIO-adjacency subset.

Two inputs are hardcoded rather than recomputed from deposited files: the two
secretome background counts and the MNIO-adjacency counts. Both are listed in
docs/REPRODUCING_THE_NUMBERS.md section 7.

Outputs data/tables/stats.json.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import csv, json, math, collections, random, re
import numpy as np
D=DATA
rng = np.random.default_rng(20261129)
R={}

def rd(p,**kw): return list(csv.DictReader(open(D+p),delimiter="\t",**kw))
def istat(r): return (r.get("route") or "").upper()=="TAT"

p98 = rd("signalp/signalp_planct_buf2_98.tsv")
md  = {r["id"]:r for r in rd("tables/metadata.tsv")}
oth = rd("signalp/signalp_buf2_other_sample.tsv")
buf1= rd("signalp/signalp_buf1_sample.tsv")
pvc = rd("signalp/signalp_pvc.tsv")
p98ids={r["id"] for r in p98}
oth990=[r for r in oth if r["id"] not in p98ids]

# ---------- A. provenance / lineage ----------
RANK = re.compile(r"(aceae|ales|ineae|etes|etia|aerae|ota|bacteria|bacterium)$")
def genus(org):
    """Genus name, or None when the assembly is labelled only to rank."""
    o = org.replace("unclassified ", "").strip()
    if not o: return None
    t = o.split()[0]
    if RANK.search(t) or not t[:1].isupper(): return None
    return t
rows=[]
for r in p98:
    m=md[r["id"]]; org=m["organism"]; g=genus(org)
    rows.append(dict(id=r["id"], tat=istat(r), org=org, genus=g,
                     isolate=m["isolate"]=="1", length=int(m["length"]),
                     cassettes=int(m["cassettes"])))
by=collections.defaultdict(lambda:[0,0])
for x in rows:
    k = x["genus"] or "Unresolved MAG lineage"
    by[k][1]+=1; by[k][0]+=x["tat"]
R["lineage"]=sorted(([k,a,n] for k,(a,n) in by.items()), key=lambda z:(-z[2],z[0]))
R["named_genera"]=sorted({x["genus"] for x in rows if x["genus"]})
R["n_named_genera"]=len(R["named_genera"])
iso=[x for x in rows if x["isolate"]]; mag=[x for x in rows if not x["isolate"]]
R["isolate_split"]=dict(iso_tat=sum(x["tat"] for x in iso), iso_n=len(iso),
                        mag_tat=sum(x["tat"] for x in mag), mag_n=len(mag))
R["length"]=dict(tat=[x["length"] for x in rows if x["tat"]],
                 sec=[x["length"] for x in rows if not x["tat"]])
R["cassettes"]=dict(tat=[x["cassettes"] for x in rows if x["tat"]],
                    sec=[x["cassettes"] for x in rows if not x["tat"]])

# ---------- core counts ----------
C = {
 "Planctomycetota Buf2":      (sum(istat(r) for r in p98), len(p98)),
 "Buf2, other phyla":         (sum(istat(r) for r in oth990), len(oth990)),
 "Buf1, other phyla":         (sum(istat(r) for r in buf1), len(buf1)),
 "Acidobacteriota Buf2":      (sum(istat(r) for r in pvc if r["phylum"]=="Acidobacteriota"),
                               sum(1 for r in pvc if r["phylum"]=="Acidobacteriota")),
 "Verrucomicrobiota Buf2":    (sum(istat(r) for r in pvc if r["phylum"]=="Verrucomicrobiota"),
                               sum(1 for r in pvc if r["phylum"]=="Verrucomicrobiota")),
 "Planctomycetota secretome": (13,171),
 "Acidobacteriota secretome": (37,377),
}
R["counts"]={k:list(v) for k,v in C.items()}

# ---------- Fisher + Katz ----------
def lch(n,k): return math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
def fisher(a,b,c,d):
    n=a+b+c+d; p0=lch(a+b,a)+lch(c+d,c)-lch(n,a+c); t=0.0
    for i in range(max(0,a+c-(c+d)),min(a+b,a+c)+1):
        p=lch(a+b,i)+lch(c+d,a+c-i)-lch(n,a+c)
        if p<=p0+1e-9: t+=math.exp(p)
    return min(t,1.0)
def katz(a,n1,c,n2):
    r1,r2=a/n1,c/n2; rr=r1/r2; se=math.sqrt((1-r1)/a+(1-r2)/c)
    return rr, rr*math.exp(-1.96*se), rr*math.exp(1.96*se)

# ---------- F. bootstrap CIs for the forest plot ----------
def boot(a,n1,c,n2,B=20000):
    x=rng.binomial(n1,a/n1,B)/n1; y=rng.binomial(n2,c/n2,B)/n2
    with np.errstate(divide="ignore",invalid="ignore"):
        rr=np.where(y>0, x/np.where(y==0,np.nan,y), np.nan)
    rr=rr[np.isfinite(rr)]
    return float(np.percentile(rr,2.5)), float(np.percentile(rr,97.5))

CONTRASTS=[
 ("Planctomycetota Buf2 vs Buf2 other phyla","Planctomycetota Buf2","Buf2, other phyla"),
 ("Planctomycetota Buf2 vs own secretome","Planctomycetota Buf2","Planctomycetota secretome"),
 ("Cultured isolates vs own secretome",None,"Planctomycetota secretome"),
 ("Acidobacteriota Buf2 vs own secretome","Acidobacteriota Buf2","Acidobacteriota secretome"),
 ("Verrucomicrobiota Buf2 vs Planct secretome","Verrucomicrobiota Buf2","Planctomycetota secretome"),
 ("Buf2 other phyla vs Buf1 other phyla","Buf2, other phyla","Buf1, other phyla"),
]
fr=[]
for lab,k1,k2 in CONTRASTS:
    a,n1 = (R["isolate_split"]["iso_tat"],R["isolate_split"]["iso_n"]) if k1 is None else C[k1]
    c,n2 = C[k2]
    rr,lo,hi = katz(a,n1,c,n2); blo,bhi = boot(a,n1,c,n2)
    fr.append(dict(label=lab,a=a,n1=n1,c=c,n2=n2,fold=rr,katz=[lo,hi],
                   boot=[blo,bhi],p=fisher(a,n1-a,c,n2-c)))
R["forest"]=fr

# ---------- E. permutation null ----------
lab = np.array([1]*98 + [0]*990)
val = np.array([istat(r) for r in p98] + [istat(r) for r in oth990], dtype=int)
obs = val[lab==1].mean() - val[lab==0].mean()
B=50000; null=np.empty(B)
pool=val.copy()
for i in range(B):
    rng.shuffle(pool)
    null[i]=pool[:98].mean()-pool[98:].mean()
R["perm_taxon"]=dict(obs=float(obs), n_ge=int((null>=obs).sum()), B=B,
                     null_mean=float(null.mean()), null_sd=float(null.std()),
                     null_max=float(null.max()),
                     p_emp=float(max(1,(null>=obs).sum())/B),
                     null_hist=np.histogram(null,bins=60)[0].tolist(),
                     null_edges=np.histogram(null,bins=60)[1].tolist())

# ---------- D. MNIO co-occurrence ----------
# Hardcoded and not recheckable from this deposit. The locus-neighbourhood
# data behind these two counts was not retained: metadata.tsv records no
# MNIO-adjacency column. Declared as such in the manuscript's Reproducibility
# statement and in docs/REPRODUCING_THE_NUMBERS.md section 7, item 3.
mn_a,mn_n = 16,19
R["mnio"]=dict(a=mn_a,n=mn_n,
   vs_other=dict(**dict(zip(["fold","lo","hi"],katz(mn_a,mn_n,*C["Buf2, other phyla"]))),
                 p=fisher(mn_a,mn_n-mn_a,C["Buf2, other phyla"][0],C["Buf2, other phyla"][1]-C["Buf2, other phyla"][0])),
   vs_planct=dict(**dict(zip(["fold","lo","hi"],katz(mn_a,mn_n,*C["Planctomycetota Buf2"]))),
                 p=fisher(mn_a,mn_n-mn_a,C["Planctomycetota Buf2"][0],C["Planctomycetota Buf2"][1]-C["Planctomycetota Buf2"][0])))

json.dump(R, open(OUT+"stats.json","w"), indent=1)
print("counts:"); [print(f"  {k:32s} {v[0]:5d}/{v[1]:<5d} {100*v[0]/v[1]:6.2f}%") for k,v in C.items()]
print(f"\nnamed genera: {R['n_named_genera']}  ->", ", ".join(R["named_genera"]))
print(f"\npermutation: obs diff={obs:.4f}  null max={null.max():.4f}  exceedances={int((null>=obs).sum())}/{B}")
print("\nforest:")
for f in fr: print(f"  {f['label']:46s} {f['fold']:6.2f}  katz {f['katz'][0]:.2f}-{f['katz'][1]:.2f}  boot {f['boot'][0]:.2f}-{f['boot'][1]:.2f}  p={f['p']:.3g}")
print("\nMNIO:", json.dumps(R["mnio"],indent=1)[:300])
