#!/usr/bin/env python3
"""Position-weight matrices, hydropathy profiles and signal architecture.

Builds the residue-frequency matrix and information content for the aligned
twin-arginine region, the mean Kyte-Doolittle hydropathy profiles with
bootstrap bands, and the n/h/c segment lengths for each signal class.
Information content uses the small-sample correction e = 19 / (2 ln2 . n).

Outputs data/tables/seq.json.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import csv, json, re, collections
import numpy as np
D=DATA
rng=np.random.default_rng(7)
KD=dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,
        K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
def rdfa(p):
    d={};k=None
    for l in open(p):
        l=l.rstrip()
        if l.startswith(">"): k=l[1:].split()[0]; d[k]=""
        elif k: d[k]+=l.strip()
    return d
def rd(p): return list(csv.DictReader(open(D+p),delimiter="\t"))

p98=rd("signalp/signalp_planct_buf2_98.tsv"); p98ids={r["id"] for r in p98}
oth=[r for r in rd("signalp/signalp_buf2_other_sample.tsv") if r["id"] not in p98ids]
md={r["id"]:r for r in rd("tables/metadata.tsv")}
mot={r["id"]:r for r in rd("tables/motif_table_98.tsv")}
SP=rdfa(D+"sequences/planct_buf2_auth.faa"); SO=rdfa(D+"sequences/buf2_other_sample_1000.faa")
R={}

# ---------- proper genus resolution ----------
RANK=re.compile(r"(aceae|ales|ineae|etes|etia|aerae|ota|bacteria|bacterium)$")
def genus(org):
    o=org.replace("unclassified ","").strip()
    t=o.split()[0]
    if RANK.search(t): return None
    if not t[:1].isupper(): return None
    return t
lin=collections.defaultdict(lambda:[0,0,0])   # tat, n, isolates
for r in p98:
    g=genus(md[r["id"]]["organism"]) or "Rank-level label only (MAG)"
    lin[g][1]+=1; lin[g][0]+= (r["route"].upper()=="TAT"); lin[g][2]+= (md[r["id"]]["isolate"]=="1")
R["lineage"]=sorted(([k]+v for k,v in lin.items()), key=lambda z:(z[0]=="Rank-level label only (MAG)", -z[2], -z[2-0], z[0]))
R["n_genera"]=sum(1 for k in lin if k!="Rank-level label only (MAG)")

# ---------- groups ----------
def grp():
    g=collections.defaultdict(list)
    for r in p98:
        s=SP.get(r["id"])
        if s: g["P_TAT" if r["route"].upper()=="TAT" else "P_SEC"].append((r["id"],s))
    for r in oth:
        s=SO.get(r["id"])
        if s: g["O_TAT" if r["route"].upper()=="TAT" else "O_SEC"].append((r["id"],s))
    return g
G=grp(); R["group_n"]={k:len(v) for k,v in G.items()}

# ---------- averaged hydropathy profile, per position, bootstrap band ----------
L=40
def prof(seqs):
    M=np.full((len(seqs),L), np.nan)
    for i,(_,s) in enumerate(seqs):
        for j,c in enumerate(s[:L]): M[i,j]=KD.get(c,0.0)
    # 5-residue smoothing
    sm=np.full_like(M,np.nan)
    for j in range(L):
        a,b=max(0,j-2),min(L,j+3); sm[:,j]=np.nanmean(M[:,a:b],axis=1)
    mean=np.nanmean(sm,axis=0)
    B=2000; bs=np.empty((B,L))
    idx=np.arange(len(seqs))
    for b in range(B):
        pick=rng.choice(idx,len(idx),replace=True)
        bs[b]=np.nanmean(sm[pick],axis=0)
    return mean.tolist(), np.percentile(bs,2.5,axis=0).tolist(), np.percentile(bs,97.5,axis=0).tolist()
R["profile"]={k:dict(zip(["mean","lo","hi"],prof(v))) for k,v in G.items()}

# ---------- n/h/c architecture from the published method ----------
def arch(s,win=9,scan=40):
    v=[KD.get(c,0.0) for c in s[:scan]]
    if len(v)<win: return None
    best=-99;bi=0
    for i in range(len(v)-win+1):
        m=sum(v[i:i+win])/win
        if m>best: best=m;bi=i
    return dict(nlen=bi, hstart=bi, hend=bi+win, h=best)
A={k:[arch(s) for _,s in v] for k,v in G.items()}
A={k:[x for x in v if x] for k,v in A.items()}
R["arch"]={k:dict(nlen=[x["nlen"] for x in v], h=[x["h"] for x in v],
                  hstart=[x["hstart"] for x in v]) for k,v in A.items()}

# ---------- sequence logo matrices ----------
AAs="ACDEFGHIKLMNPQRSTVWY"
def logo(windows):
    n=len(windows); W=len(windows[0])
    M=np.zeros((W,20))
    for w in windows:
        for j,c in enumerate(w):
            if c in AAs: M[j,AAs.index(c)]+=1
    f=M/np.maximum(M.sum(1,keepdims=True),1)
    with np.errstate(divide="ignore",invalid="ignore"):
        H=-np.nansum(np.where(f>0,f*np.log2(f),0),axis=1)
    e=(20-1)/(2*np.log(2)*n)                 # small-sample correction
    Rb=np.maximum(np.log2(20)-(H+e),0)
    return (f*Rb[:,None]).tolist(), Rb.tolist(), n

# Tat logo: aligned on the twin-arginine, -6 .. +13
tw=[]
for r in p98:
    if r["route"].upper()!="TAT": continue
    m=mot.get(r["id"]); s=SP.get(r["id"])
    if not m or not s or m["rr_pos_0based"] in ("","NA"): continue
    p=int(m["rr_pos_0based"])
    if p-6<0 or p+14>len(s): continue
    tw.append(s[p-6:p+14])
R["logo_tat"]=dict(zip(["mat","bits","n"],logo(tw))); R["logo_tat"]["span"]=[-6,13]

# Sec logo: N-terminal 20 residues of the Planctomycetota Sec set
sw=[s[:20] for _,s in G["P_SEC"] if len(s)>=20]
R["logo_sec"]=dict(zip(["mat","bits","n"],logo(sw))); R["logo_sec"]["span"]=[1,20]
R["logo_osec"]=dict(zip(["mat","bits","n"],logo([s[:20] for _,s in G["O_SEC"] if len(s)>=20])))
R["logo_osec"]["span"]=[1,20]

json.dump(R,open(OUT+"seq.json","w"))
print("groups:",R["group_n"])
print("named genera:",R["n_genera"])
print("logo n: tat",R["logo_tat"]["n"]," planct sec",R["logo_sec"]["n"]," other sec",R["logo_osec"]["n"])
print("max bits tat:",round(max(R["logo_tat"]["bits"]),2)," at pos",int(np.argmax(R["logo_tat"]["bits"]))-6)
print("\nlineage (named genera first):")
for k,t,n,iso in R["lineage"][:25]: print(f"  {k:34s} {t:3d}/{n:<3d} isolates {iso}")
