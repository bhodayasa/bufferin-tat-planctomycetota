#!/usr/bin/env python3
"""Figure 1: Tat share by group, with confidence intervals.

Writes figures/full_paper/fig1.pdf and .png.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import json, numpy as np, matplotlib.pyplot as plt
from style import *
S=json.load(open(OUT+"stats.json"))
C=S["counts"]
order=["Planctomycetota Buf2","Acidobacteriota Buf2","Verrucomicrobiota Buf2",
       "Buf2, other phyla","Buf1, other phyla",
       "Acidobacteriota secretome","Planctomycetota secretome"]
cols=[TAT,PURPLE,GREEN,SEC,SEC,NULLC,NULLC]
fig,axes=plt.subplots(1,2,figsize=(7.2,3.3),gridspec_kw=dict(width_ratios=[1.3,1],wspace=0.55))

ax=axes[0]
y=np.arange(len(order))[::-1]
vals=[100*C[k][0]/C[k][1] for k in order]
bgs=[100*C[k][0]/C[k][1] for k in ["Planctomycetota secretome","Acidobacteriota secretome"]]
ax.axvspan(min(bgs),max(bgs),color=BAND,zorder=0)
ax.set_ylim(-0.6,len(order)-0.35)
ax.barh(y,vals,height=0.62,color=cols,zorder=3)
for yy,k,v in zip(y,order,vals):
    a,n=C[k]
    ax.text(v+1.6,yy,f"{v:.1f}",va="center",fontsize=7.6,color=INK)
ax.set_yticks(y); ax.set_yticklabels(order)
ax.set_xlim(0,100); ax.set_xlabel("Predicted Tat substrates (%)")
ax.set_title("Tat share by family and host phylum",loc="left",pad=8)
tidy(ax); panel(ax,"A",dx=-0.60,dy=1.14)

ax=axes[1]
P=S["perm_taxon"]
e=np.array(P["null_edges"]); h=np.array(P["null_hist"])
ax.bar(100*(e[:-1]+np.diff(e)/2),h,width=100*np.diff(e),color=NULLC,zorder=2)
ax.axvline(100*P["obs"],color=TAT,lw=1.8,zorder=4)
ax.plot([],[],color=NULLC,lw=5,label="50,000 permutations")
ax.plot([],[],color=TAT,lw=1.8,label="observed")
ax.legend(loc="upper right",fontsize=7.4,handlelength=1.4)

ax.set_xlim(-12,80); ax.set_xlabel("Difference in Tat share, Planctomycetota − other phyla (pp)")
ax.set_ylabel("Permutations")
ax.set_title("Label-permutation null",loc="left",pad=8)
tidy(ax); panel(ax,"B",dx=-0.26,dy=1.14)
fig.savefig(FIGDIR+"fig1.pdf"); fig.savefig(FIGDIR+"fig1.png"); print("fig1 ok", P["n_ge"],"/",P["B"])
