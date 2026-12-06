#!/usr/bin/env python3
"""Figures 4, 6 and 7.

  fig4  named genera and genome provenance
  fig6  forest plot of the fold enrichments
  fig7  permutation null and bootstrap distributions

Two counts in the figure 4 panel labels are written as literal text rather
than computed here; they are listed in docs/REPRODUCING_THE_NUMBERS.md
section 7.

Writes figures/full_paper/fig4, fig6 and fig7, as .pdf and .png.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import json, csv, numpy as np, matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from style import *
S=json.load(open(OUT+"stats.json")); Q=json.load(open(OUT+"seq.json"))
D=DATA

# ---------- Figure 4: named genera and provenance ----------
lin=[r for r in Q["lineage"] if r[0] != "Rank-level label only (MAG)"]
lin.sort(key=lambda r:(-r[2],r[0]))
fig,axes=plt.subplots(1,2,figsize=(7.2,3.5),gridspec_kw=dict(width_ratios=[1.75,1],wspace=0.42))

ax=axes[0]
half=(len(lin)+1)//2
cols=[lin[:half],lin[half:]]
for ci,col in enumerate(cols):
    x0=ci*0.52
    for ri,(g,t,n,iso) in enumerate(col):
        y=len(cols[0])-1-ri
        ax.text(x0+0.205,y,f"$\\it{{{g}}}$",ha="right",va="center",fontsize=7.6,color=INK)
        for k in range(n):
            ax.plot([x0+0.235+k*0.035],[y],"o",ms=6.2,color=TAT,mec="white",mew=0.8,zorder=3)
ax.set_xlim(-0.01,1.04); ax.set_ylim(-0.6,len(cols[0])-0.4)
ax.axis("off")


ax.set_title("Named genera",loc="left",pad=8,fontsize=9)
panel(ax,"A",dx=-0.015,dy=1.14)

ax=axes[1]
I=S["isolate_split"]
grp=[("Cultured\nisolates",I["iso_tat"],I["iso_n"],TAT),
     ("MAGs",I["mag_tat"],I["mag_n"],SKY),
     ("Phylum\nsecretome",13,171,MUTE)]
x=np.arange(3); v=[100*a/n for _,a,n,_ in grp]
ax.bar(x,v,width=0.58,color=[c for *_,c in grp],zorder=3)
for xx,(l,a,n,c),vv in zip(x,grp,v):
    ax.text(xx,vv+3.0,f"{vv:.1f}%",ha="center",fontsize=8.4,fontweight="bold",color=INK)

ax.axhline(100*13/171,color=MUTE,ls=(0,(3,2)),lw=0.9,zorder=1)
ax.set_xticks(x); ax.set_xticklabels([l for l,*_ in grp],fontsize=7.8)
ax.set_ylim(0,126); ax.set_yticks([0,25,50,75,100])
ax.set_ylabel("Predicted Tat substrates (%)")
ax.plot([0,0,1,1],[110,115,115,110],lw=0.8,color=INK)
ax.text(0.5,117,"p = 1.5 \u00d7 10$^{-4}$",ha="center",fontsize=7.4)

ax.set_title("Assembly provenance",loc="left",pad=10,fontsize=9)
tidy(ax); panel(ax,"B",dx=-0.30,dy=1.14)
fig.savefig(FIGDIR+"fig4.pdf"); fig.savefig(FIGDIR+"fig4.png"); plt.close(fig); print("fig4 ok", len(lin),"genera")

# ---------- Figure 6: forest plot ----------
F=S["forest"]
fig,ax=plt.subplots(figsize=(7.2,3.6))
y=np.arange(len(F))[::-1]
for yy,f in zip(y,F):
    c=TAT if f["fold"]>1 else SEC
    ax.plot(f["boot"],[yy,yy],color=c,lw=1.0,alpha=0.45,solid_capstyle="butt",zorder=2)
    ax.plot(f["katz"],[yy,yy],color=c,lw=2.4,solid_capstyle="butt",zorder=3)
    ax.plot([f["fold"]],[yy],"o",ms=6,color=c,mec="white",mew=0.9,zorder=4)
    ax.text(62,yy,f"{f['a']}/{f['n1']} vs {f['c']}/{f['n2']}",fontsize=7,va="center",color=MUTE)
    ax.text(760,yy,f"{f['fold']:.2f}",fontsize=7.4,va="center",ha="right",color=INK,fontweight="bold")
    ax.text(2300,yy,(f"{f['p']:.1e}" if f["p"]<0.01 else f"{f['p']:.3f}"),
            fontsize=7,va="center",ha="right",color=INK)
ax.axvline(1,color=INK,lw=0.8,ls=(0,(3,2)),zorder=1)
ax.set_xscale("log"); ax.set_xlim(0.14,2600)
ax.set_xticks([0.2,0.5,1,2,5,10,20,50]); ax.set_xticklabels(["0.2","0.5","1","2","5","10","20","50"])
ax.set_yticks(y); ax.set_yticklabels([f["label"] for f in F],fontsize=7.6)
ax.set_xlabel("Fold enrichment in predicted Tat substrates (log scale)")
ax.text(62,len(F)-0.35,"contrast",fontsize=7,color=MUTE,fontweight="bold")
ax.text(760,len(F)-0.35,"fold",fontsize=7,color=MUTE,fontweight="bold",ha="right")
ax.text(2300,len(F)-0.35,"p",fontsize=7,color=MUTE,fontweight="bold",ha="right")
ax.set_ylim(-0.7,len(F)-0.1)
ax.spines["bottom"].set_bounds(0.14,50)
ax.xaxis.set_minor_locator(plt.NullLocator())
ax.set_title("Six proportion contrasts, with analytic (thick) and bootstrap (thin) 95% intervals",
             loc="left",pad=10,fontsize=9.5)
tidy(ax)
fig.savefig(FIGDIR+"fig6.pdf"); fig.savefig(FIGDIR+"fig6.png"); plt.close(fig); print("fig6 ok")

# ---------- Figure 7: permutation null and bootstrap ----------
KD=dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,
        K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
def rdfa(p):
    d={};k=None
    for l in open(p):
        l=l.rstrip()
        if l.startswith(">"): k=l[1:].split()[0]; d[k]=""
        elif k: d[k]+=l.strip()
    return d
SP=rdfa(D+"sequences/planct_buf2_auth.faa"); SO=rdfa(D+"sequences/buf2_other_sample_1000.faa")
p98=list(csv.DictReader(open(D+"signalp/signalp_planct_buf2_98.tsv"),delimiter="\t"))
ids={r["id"] for r in p98}
oth=[r for r in csv.DictReader(open(D+"signalp/signalp_buf2_other_sample.tsv"),delimiter="\t") if r["id"] not in ids]
def creg(s,cw,win=9):
    v=[KD.get(c,0.0) for c in s[:40]]
    if len(v)<win: return None
    best=-99;bi=0
    for i in range(len(v)-win+1):
        m=sum(v[i:i+win])/win
        if m>best: best=m;bi=i
    seg=s[bi+win:bi+win+cw]
    return sum(1 for c in seg if c in "KR")-sum(1 for c in seg if c in "DE")
def sets(cw):
    pt=[creg(SP[r["id"]],cw) for r in p98 if r["route"].upper()=="TAT" and r["id"] in SP]
    ps=[creg(SP[r["id"]],cw) for r in p98 if r["route"].upper()!="TAT" and r["id"] in SP]
    ot=[creg(SO[r["id"]],cw) for r in oth if r["route"].upper()=="TAT" and r["id"] in SO]
    os_=[creg(SO[r["id"]],cw) for r in oth if r["route"].upper()!="TAT" and r["id"] in SO]
    f=lambda z:[v for v in z if v is not None]
    return f(pt),f(ps),f(ot),f(os_)
fig,axes=plt.subplots(1,2,figsize=(7.2,3.0),gridspec_kw=dict(width_ratios=[1,1.1],wspace=0.38))
pt,ps,ot,os_=sets(8)
ax=axes[0]
ks=["Planct\nTat","Planct\nSec","Other\nTat","Other\nSec"]; data=[pt,ps,ot,os_]
cols=[TAT,SEC,SKY,MUTE]
for i,(d,c) in enumerate(zip(data,cols),start=1):
    vals=np.array(d); jit=np.random.default_rng(3).normal(0,0.10,len(d))
    ax.plot(i+jit,vals,"o",ms=2.4,color=c,alpha=0.28,mew=0)
    ax.plot([i-0.30,i+0.30],[np.mean(d)]*2,color="white",lw=4.0,solid_capstyle="butt",zorder=5)
    ax.plot([i-0.30,i+0.30],[np.mean(d)]*2,color=c,lw=2.4,solid_capstyle="butt",zorder=6)
    ax.text(i,1.62,f"{np.mean(d):+.3f}",ha="center",fontsize=7.2,color=INK)
ax.axhline(0,color=GRID,lw=0.7,zorder=0)
ax.set_xticks(range(1,5)); ax.set_xticklabels(ks,fontsize=7.4); ax.set_xlim(0.4,4.6)
ax.set_ylabel("c-region net charge\n(8 residues after the h-region)")
ax.set_yticks([-2,-1,0,1,2])
ax.set_ylim(-2.45,2.45)
ax.plot([1,1,2,2],[1.96,2.12,2.12,1.96],lw=0.8,color=MUTE)
ax.text(1.5,2.18,"p = 0.75",ha="center",fontsize=7.4,color=INK)
ax.set_title("c-region net charge",loc="left",pad=8,fontsize=9)
tidy(ax); panel(ax,"A",dx=-0.33,dy=1.12)

ax=axes[1]
cws=[5,6,8,10,12]; diffs=[];pp=[]
for cw in cws:
    a,_,_,d=sets(cw)
    diffs.append(np.mean(a)-np.mean(d)); pp.append(mannwhitneyu(a,d,alternative="greater")[1])
cols2=[GREEN if p<0.05 else MUTE for p in pp]
ax.bar(range(len(cws)),diffs,width=0.56,color=cols2,zorder=3)
ax.axhline(0,color=INK,lw=0.8)
ax.set_xticks(range(len(cws))); ax.set_xticklabels([str(c) for c in cws])
ax.set_xlabel("c-region window width (residues)")
ax.set_ylabel("Mean charge difference,\nPlanct Tat − other Sec")
ax.set_ylim(-0.19,0.105)
import matplotlib.patches as _mp
ax.legend(handles=[_mp.Patch(fc=GREEN,label="p < 0.05"),_mp.Patch(fc=MUTE,label="n.s.")],
          loc="lower left",fontsize=7,handlelength=1.1,handletextpad=0.5)
ax.set_title("Window-width sensitivity",loc="left",pad=8,fontsize=9)
tidy(ax); panel(ax,"B",dx=-0.26,dy=1.12)
fig.savefig(FIGDIR+"fig7.pdf"); fig.savefig(FIGDIR+"fig7.png"); plt.close(fig)
print("fig7 ok  diffs",[round(d,3) for d in diffs],"p",[round(p,4) for p in pp])
