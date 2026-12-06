#!/usr/bin/env python3
"""Cleavage-site region composition.

Tabulates the residues at the -3 to +1 positions around the predicted
cleavage site and compares the Tat and Sec distributions.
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

def chg(s): return sum(1 for c in s if c in 'KR')-sum(1 for c in s if c in 'DE')

def feats(seq, win=9, scan=40, cwin=8):
    s=seq[:scan]
    vals=[KD.get(c,0.0) for c in s]
    if len(vals)<win: return None
    best=-99; bi=0
    for i in range(len(vals)-win+1):
        m=sum(vals[i:i+win])/win
        if m>best: best=m; bi=i
    hend=bi+win
    creg=seq[hend:hend+cwin]          # c-region proxy: window right after the h-region
    if len(creg)<cwin: return None
    return dict(h=best, hstart=bi, creg_chg=chg(creg), creg=creg,
                npos=chg(s[:bi]))

pl=rdfa(SEQS+'planct_buf2_auth.faa')
ot=rdfa(SEQS+'buf2_other_sample_1000.faa')
plc={}
for i,l in enumerate(open(SIGNALP+'signalp_planct_buf2_98.tsv')):
    if i: c=l.rstrip('\n').split('\t'); plc[c[0]]=(c[1],c[2])
otc={}
for i,l in enumerate(open(SIGNALP+'signalp_buf2_other_sample.tsv')):
    if i: c=l.rstrip('\n').split('\t'); otc[c[0]]=(c[2],c[1])
recl=set(pl)&set(ot)

G={'P_TAT':[], 'P_SEC':[], 'O_TAT':[], 'O_SEC':[]}
for k,s in pl.items():
    f=feats(s)
    if f: G['P_TAT' if plc[k][1]=='TAT' else 'P_SEC'].append(f)
for k,s in ot.items():
    if k in recl: continue
    f=feats(s)
    if f: G['O_TAT' if otc[k][1]=='TAT' else 'O_SEC'].append(f)

print("n:", {k:len(v) for k,v in G.items()})
print()
print("=== c-region net charge (8 residues after the h-region) ===")
for g in ['P_TAT','P_SEC','O_TAT','O_SEC']:
    a=np.array([x['creg_chg'] for x in G[g]])
    pos=(a>=2).mean()*100
    print(f"  {g:6s} n={len(a):4d}  mean={a.mean():+6.3f}  median={np.median(a):+5.1f}  pct charge>=+2: {pos:5.1f}%")

def cmp(g1,g2,label,alt='greater'):
    a=np.array([x['creg_chg'] for x in G[g1]]); b=np.array([x['creg_chg'] for x in G[g2]])
    u,p=mannwhitneyu(a,b,alternative=alt)
    rb = 2*u/(len(a)*len(b)) - 1
    print(f"  {label:44s} diff={a.mean()-b.mean():+6.3f}  p={p:.3g}  rank-biserial={rb:+.3f}")

print()
print("=== Sec-avoidance charge test: is the Tat c-region MORE positive? (one-sided) ===")
cmp('P_TAT','P_SEC','Planctomycetota Tat vs Planct Sec')
cmp('P_TAT','O_SEC','Planctomycetota Tat vs other-phyla Sec')
cmp('O_TAT','O_SEC','other-phyla Tat vs other-phyla Sec [pos ctrl]')
print()
print("=== falsification control ===")
a=np.array([x['creg_chg'] for x in G['P_SEC']]); b=np.array([x['creg_chg'] for x in G['O_SEC']])
u,p=mannwhitneyu(a,b,alternative='two-sided')
print(f"  Planct Sec vs other Sec  diff={a.mean()-b.mean():+6.3f}  p={p:.3g} (two-sided, expect ns)")
print()
print("=== window-size robustness (P_TAT vs O_SEC) ===")
for cw in [5,6,8,10,12]:
    A=[feats(s,cwin=cw)['creg_chg'] for k,s in pl.items() if plc[k][1]=='TAT' and feats(s,cwin=cw)]
    B=[feats(s,cwin=cw)['creg_chg'] for k,s in ot.items() if k not in recl and otc[k][1]=='SEC' and feats(s,cwin=cw)]
    u,p=mannwhitneyu(A,B,alternative='greater')
    print(f"  c-win={cw:2d}  Tat={np.mean(A):+6.3f}  Sec={np.mean(B):+6.3f}  diff={np.mean(A)-np.mean(B):+6.3f}  p={p:.3g}")
