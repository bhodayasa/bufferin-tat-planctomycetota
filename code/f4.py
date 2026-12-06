#!/usr/bin/env python3
"""Figure 5: hydrophobic-region hydropathy distributions.

Writes figures/full_paper/fig5.pdf and .png. The file name and the figure
number differ because the figures were renumbered after the scripts were
written.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import json, csv, numpy as np, matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from style import *
Q=json.load(open(OUT+"seq.json"))
D=DATA
KD=dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,
        K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
GN={"P_TAT":"Planctomycetota Tat","P_SEC":"Planctomycetota Sec",
    "O_TAT":"Other phyla Tat","O_SEC":"Other phyla Sec"}
GC={"P_TAT":TAT,"P_SEC":SEC,"O_TAT":SKY,"O_SEC":MUTE}

fig=plt.figure(figsize=(7.2,5.0))
gs=fig.add_gridspec(2,2,height_ratios=[1,0.92],hspace=0.58,wspace=0.34)

# ---------- A: averaged profiles ----------
ax=fig.add_subplot(gs[0,:])
x=np.arange(1,41)
for k in ["O_SEC","P_SEC","O_TAT","P_TAT"]:
    p=Q["profile"][k]
    ax.fill_between(x,p["lo"],p["hi"],color=GC[k],alpha=0.16,lw=0)
    ax.plot(x,p["mean"],color=GC[k],lw=1.8 if k=="P_TAT" else 1.2,
            label=f"{GN[k].replace('Planctomycetota','Planct.').replace('Other phyla','Other')} ({Q['group_n'][k]})",zorder=3 if k=="P_TAT" else 2)
ax.axhline(0,color=GRID,lw=0.7,zorder=0)
ax.set_xlim(1,40); ax.set_xlabel("Residue position from the N-terminus")
ax.set_ylabel("Kyte–Doolittle hydropathy\n(5-residue mean)")
ax.set_title("Averaged hydropathy profile, bands are bootstrap 95% CI",loc="left",pad=22)
ax.legend(ncol=4,loc="lower left",bbox_to_anchor=(0,1.005),fontsize=7.2,
          handlelength=1.5,columnspacing=1.6,handletextpad=0.5)
ax.set_ylim(-2.75,2.6)
tidy(ax); panel(ax,"A",dx=-0.075,dy=1.26)

# ---------- B: violins of max h ----------
ax=fig.add_subplot(gs[1,0])
ks=["P_TAT","P_SEC","O_TAT","O_SEC"]
data=[Q["arch"][k]["h"] for k in ks]
vp=ax.violinplot(data,showextrema=False,widths=0.8)
for b,k in zip(vp["bodies"],ks):
    b.set_facecolor(GC[k]); b.set_alpha(0.30); b.set_edgecolor(GC[k]); b.set_linewidth(0.9)
bp=ax.boxplot(data,widths=0.13,patch_artist=True,showfliers=False,
              medianprops=dict(color="white",lw=1.1),
              boxprops=dict(lw=0),whiskerprops=dict(lw=0.8,color=INK),capprops=dict(lw=0))
for p,k in zip(bp["boxes"],ks): p.set_facecolor(INK)
ax.set_xticks(range(1,5)); ax.set_xticklabels(["Planct\nTat","Planct\nSec","Other\nTat","Other\nSec"],fontsize=7.4)
ax.set_ylabel("Max h-region hydropathy")
u,p1=mannwhitneyu(data[0],data[3],alternative='less')
u,p2=mannwhitneyu(data[1],data[3],alternative='two-sided')
ax.plot([1,1,4,4],[5.0,5.25,5.25,5.0],lw=0.8,color=INK)
ax.text(2.5,5.33,f"p = {p1:.1e}",ha="center",fontsize=7.2,fontweight="bold")
ax.plot([2,2,4,4],[4.3,4.5,4.5,4.3],lw=0.8,color=MUTE)
ax.text(3,4.56,f"p = {p2:.2f}",ha="center",fontsize=7.2,color=MUTE)
ax.set_ylim(None,5.9)
ax.set_title("Sec-avoidance signature",loc="left",pad=10)
tidy(ax); panel(ax,"B",dx=-0.22,dy=1.17)

# ---------- C: window robustness ----------
ax=fig.add_subplot(gs[1,1])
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
def maxh(s,w):
    v=[KD.get(c,0.0) for c in s[:40]]
    if len(v)<w: return None
    return max(sum(v[i:i+w])/w for i in range(len(v)-w+1))
wins=[7,9,11,13]; tatm=[];secm=[];ps=[]
for w in wins:
    a=[maxh(SP[r["id"]],w) for r in p98 if r["route"].upper()=="TAT" and r["id"] in SP]
    b=[maxh(SO[r["id"]],w) for r in oth if r["route"].upper()!="TAT" and r["id"] in SO]
    a=[v for v in a if v]; b=[v for v in b if v]
    tatm.append(np.mean(a)); secm.append(np.mean(b)); ps.append(mannwhitneyu(a,b,alternative='less')[1])
ax.plot(wins,tatm,"o-",color=TAT,lw=1.6,ms=5,label="Planctomycetota Tat")
ax.plot(wins,secm,"s-",color=MUTE,lw=1.4,ms=4.6,label="Other phyla Sec")

ax.set_xticks(wins); ax.set_xlabel("Sliding-window width (residues)")
ax.set_ylabel("Mean max hydropathy")
ax.set_ylim(1.5,2.75)
ax.set_title("Robust to window width",loc="left",pad=8)
ax.legend(fontsize=7,loc="lower left")
tidy(ax); panel(ax,"C",dx=-0.22,dy=1.17)
fig.savefig(FIGDIR+"fig5.pdf"); fig.savefig(FIGDIR+"fig5.png"); print("fig5 ok",[f"{p:.1e}" for p in ps])
