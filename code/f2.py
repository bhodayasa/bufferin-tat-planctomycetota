#!/usr/bin/env python3
"""Figure 2: schematic of Sec and Tat export of a bufferin-2 precursor.

Writes figures/full_paper/fig2.pdf and .png.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import json, numpy as np, matplotlib.pyplot as plt
import matplotlib.patches as mp
from style import *
Q=json.load(open(OUT+"seq.json"))
MEM="#e8e2d6"; MEMED="#c9bfa9"

def membrane(ax,x0,x1,y0=0.0,h=1.0,label=True):
    ax.add_patch(mp.Rectangle((x0,y0),x1-x0,h,fc=MEM,ec=MEMED,lw=0.8,zorder=1))
    if label:
        ax.text(x0+0.12,y0+h/2,"inner\nmembrane",ha="left",va="center",fontsize=6.4,
                color="#8a7f68",linespacing=1.1,zorder=2)

def chain(ax,pts,color,lw=1.5,**kw):
    p=np.array(pts); ax.plot(p[:,0],p[:,1],color=color,lw=lw,solid_capstyle="round",**kw)

fig=plt.figure(figsize=(7.2,2.05))
gs=fig.add_gridspec(1,1)

# Panels A and B (Sec/Tat cartoons) were cut from the manuscript; their code
# has been removed. This script now renders the architecture panel only.
ax=fig.add_subplot(gs[0,0]); ax.set_xlim(-11.5,34); ax.set_ylim(-0.55,2.6); ax.axis("off")
def arch_bar(y,label,nlen,hlen,col,rrpos=None,sub=""):
    ax.add_patch(mp.Rectangle((0,y),nlen,0.46,fc="#f2f2f2",ec="#cccccc",lw=0.7))
    ax.add_patch(mp.Rectangle((nlen,y),hlen,0.46,fc=col,ec="none",alpha=0.85))
    ax.add_patch(mp.Rectangle((nlen+hlen,y),8,0.46,fc="#f2f2f2",ec="#cccccc",lw=0.7))
    ax.text(-0.5,y+0.23,label,ha="right",va="center",fontsize=8,fontweight="bold",color=INK)
    ax.text(-0.5,y-0.03,sub,ha="right",va="top",fontsize=6.4,color=MUTE)
    ax.text(nlen/2,y+0.23,"n",ha="center",va="center",fontsize=7,color=MUTE)
    ax.text(nlen+hlen/2,y+0.23,"h",ha="center",va="center",fontsize=7.4,color="white",fontweight="bold")
    ax.text(nlen+hlen+4,y+0.23,"c",ha="center",va="center",fontsize=7,color=MUTE)
    if rrpos is not None:
        ax.plot([rrpos],[y+0.57],"v",ms=6,color=TAT)
        ax.text(rrpos,y+0.68,"RR",ha="center",fontsize=7,fontweight="bold",color=TAT)
A=Q["arch"]
nt=float(np.median(A["P_TAT"]["nlen"])); ns=float(np.median(A["P_SEC"]["nlen"]))
RRMED = 8.0   # measured median residue of the first arginine, 53 of 69 at exactly 8
arch_bar(1.35,"Planctomycetota Tat",nt,9,TAT,rrpos=RRMED,
         sub=f"median n-region {nt:.0f} aa, max h {np.median(A['P_TAT']['h']):.2f}")
arch_bar(0.42,"Planctomycetota Sec",ns,9,MUTE,
         sub=f"median n-region {ns:.0f} aa, max h {np.median(A['P_SEC']['h']):.2f}")
for x in range(0,34,5):
    ax.plot([x,x],[0.10,0.18],color="#cccccc",lw=0.7); ax.text(x,0.02,str(x),ha="center",fontsize=6.3,color=MUTE)
ax.text(16,-0.33,"residues from the N-terminus",ha="center",fontsize=7,color=MUTE)
ax.set_title("Signal-peptide architecture, drawn to the measured medians",loc="left",pad=4,fontsize=9.2)
fig.savefig(FIGDIR+"fig2.pdf"); fig.savefig(FIGDIR+"fig2.png")
print("fig2 ok  n-region medians: PlanctTat",nt," PlanctSec",ns," RR marker at",RRMED)
