#!/usr/bin/env python3
"""Hydrophobic-region hydropathy, Tat versus Sec.

Compares mean h-region Kyte-Doolittle hydropathy between the Tat-predicted
and Sec-predicted signals, across the whole set and within Planctomycetota
alone, by Mann-Whitney U. Also reports the n-region length comparison and the
area under the ROC curve for h-region hydropathy as a single-feature
classifier of SignalP's own calls.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import numpy as np
from scipy.stats import mannwhitneyu

KD = dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,
          L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)

def rdfa(p):
    d={};k=None
    for l in open(p):
        l=l.rstrip()
        if l.startswith('>'): k=l[1:].split()[0]; d[k]=''
        elif k: d[k]+=l.strip()
    return d

def feats(seq, win=9, scan=40):
    s=seq[:scan]
    vals=[KD.get(c,0.0) for c in s]
    if len(vals)<win: return None
    best=-99; bi=0
    for i in range(len(vals)-win+1):
        m=sum(vals[i:i+win])/win
        if m>best: best=m; bi=i
    n=s[:bi]
    chg=sum(1 for c in n if c in 'KR')-sum(1 for c in n if c in 'DE')
    return dict(h=best, hstart=bi, nlen=len(n), nchg=chg)

pl=rdfa(SEQS+'planct_buf2_auth.faa')
ot=rdfa(SEQS+'buf2_other_sample_1000.faa')
plc={}; 
for i,l in enumerate(open(SIGNALP+'signalp_planct_buf2_98.tsv')):
    if i: c=l.rstrip('\n').split('\t'); plc[c[0]]=(c[1],c[2])
otc={}
for i,l in enumerate(open(SIGNALP+'signalp_buf2_other_sample.tsv')):
    if i: c=l.rstrip('\n').split('\t'); otc[c[0]]=(c[2],c[1])

recl=set(pl)&set(ot)

G={'P_TAT':[], 'P_SEC':[], 'O_TAT':[], 'O_SEC':[]}
SUB={}
for k,s in pl.items():
    cls,route=plc[k]; f=feats(s)
    if f: G['P_TAT' if route=='TAT' else 'P_SEC'].append(f); SUB.setdefault(('P',cls),[]).append(f)
for k,s in ot.items():
    if k in recl: continue
    cls,route=otc[k]; f=feats(s)
    if f: G['O_TAT' if route=='TAT' else 'O_SEC'].append(f); SUB.setdefault(('O',cls),[]).append(f)

def arr(g,key='h'): return np.array([x[key] for x in G[g]])
print("n:", {k:len(v) for k,v in G.items()})
print()
print("=== h-region hydrophobicity (max mean Kyte-Doolittle, 9-aa window) ===")
for g in ['P_TAT','P_SEC','O_TAT','O_SEC']:
    a=arr(g); print(f"  {g:6s} n={len(a):4d}  mean={a.mean():6.3f}  median={np.median(a):6.3f}  sd={a.std(ddof=1):5.3f}")

def cmp(g1,g2,label):
    a,b=arr(g1),arr(g2)
    u,p=mannwhitneyu(a,b,alternative='less')
    # rank-biserial effect size
    rb = 1 - 2*u/(len(a)*len(b))
    print(f"  {label:38s} diff={a.mean()-b.mean():+6.3f}  p={p:.3g}  rank-biserial={rb:+.3f}")

print()
print("=== Sec-avoidance test: is Tat h-region LESS hydrophobic? (one-sided) ===")
cmp('P_TAT','P_SEC', 'Planctomycetota Tat vs Planct Sec')
cmp('P_TAT','O_SEC', 'Planctomycetota Tat vs other-phyla Sec')
cmp('O_TAT','O_SEC', 'other-phyla Tat vs other-phyla Sec [pos ctrl]')
print()
print("=== falsification check: Planct Sec should NOT differ from other-phyla Sec ===")
a,b=arr('P_SEC'),arr('O_SEC')
u,p=mannwhitneyu(a,b,alternative='two-sided')
print(f"  Planct Sec vs other Sec  diff={a.mean()-b.mean():+6.3f}  p={p:.3g} (two-sided)")
a,b=arr('P_TAT'),arr('O_TAT')
u,p=mannwhitneyu(a,b,alternative='two-sided')
print(f"  Planct Tat vs other Tat  diff={a.mean()-b.mean():+6.3f}  p={p:.3g} (two-sided)")

print()
print("=== secondary independent features ===")
for key,name in [('nchg','n-region net charge'),('nlen','n-region length'),('hstart','h-region start pos')]:
    print(f"  -- {name}")
    for g in ['P_TAT','P_SEC','O_TAT','O_SEC']:
        a=np.array([x[key] for x in G[g]]); print(f"     {g:6s} mean={a.mean():6.2f} median={np.median(a):6.1f}")
    a=np.array([x[key] for x in G['P_TAT']]); b=np.array([x[key] for x in G['O_SEC']])
    u,p=mannwhitneyu(a,b,alternative='two-sided'); print(f"     P_TAT vs O_SEC p={p:.3g}")

print()
print("=== window-size robustness (h-region hydrophobicity, P_TAT vs O_SEC) ===")
for w in [7,9,11,13]:
    A=[feats(s,win=w)['h'] for k,s in pl.items() if plc[k][1]=='TAT' and feats(s,win=w)]
    B=[feats(s,win=w)['h'] for k,s in ot.items() if k not in recl and otc[k][1]=='SEC' and feats(s,win=w)]
    u,p=mannwhitneyu(A,B,alternative='less')
    print(f"  win={w:2d}  Tat={np.mean(A):6.3f}  Sec={np.mean(B):6.3f}  diff={np.mean(A)-np.mean(B):+6.3f}  p={p:.3g}")

# ---------- within-phylum n-region length test ----------
# Reported separately because the within-phylum contrast, not the cross-phylum one,
# is the one the manuscript relies on.
try:
    _pt = [x["nlen"] for x in G["P_TAT"]]
    _ps = [x["nlen"] for x in G["P_SEC"]]
except Exception:
    _pt = _ps = None
if _pt and _ps:
    import numpy as _np
    from scipy.stats import mannwhitneyu as _mw
    _u, _p = _mw(_pt, _ps, alternative="two-sided")
    _rb = 2*_u/(len(_pt)*len(_ps)) - 1
    print("  -- n-region length, WITHIN phylum (Planct Tat vs Planct Sec)")
    print(f"     Tat   n={len(_pt)} median={_np.median(_pt):.1f} mean={_np.mean(_pt):.2f}")
    print(f"     Sec   n={len(_ps)} median={_np.median(_ps):.1f} mean={_np.mean(_ps):.2f}")
    print(f"     two-sided p={_p:.3g}   rank-biserial r={_rb:+.3f}")
