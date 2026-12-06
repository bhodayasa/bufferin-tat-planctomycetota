#!/usr/bin/env python3
"""Figure 3: sequence logos for the twin-arginine region.

Writes figures/full_paper/fig3.pdf and .png.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR
import json, numpy as np, matplotlib.pyplot as plt
from matplotlib.textpath import TextPath
from matplotlib.patches import PathPatch
from matplotlib.transforms import Affine2D
from style import *
Q=json.load(open(OUT+"seq.json"))
AAs="ACDEFGHIKLMNPQRSTVWY"
# chemistry colouring, CVD-safe set
CHEM={**{c:"#0072B2" for c in "RKH"}, **{c:"#D55E00" for c in "DE"},
      **{c:"#009E73" for c in "STNQCY"}, **{c:"#444444" for c in "AVLIPWFMG"}}
def draw_logo(ax, mat, bits, span, title, ymax):
    mat=np.array(mat)
    for j in range(mat.shape[0]):
        order=np.argsort(mat[j]); y0=0.0
        for k in order:
            hgt=mat[j,k]
            if hgt<0.012: continue
            ch=AAs[k]
            tp=TextPath((0,0),ch,size=1,prop=dict(family="DejaVu Sans",weight="bold"))
            bb=tp.get_extents()
            if bb.width<=0 or bb.height<=0: continue
            tr=(Affine2D().translate(-bb.x0,-bb.y0)
                .scale(0.86/bb.width, hgt/bb.height)
                .translate(j+0.07, y0))
            ax.add_patch(PathPatch(tr.transform_path(tp),fc=CHEM.get(ch,"#444444"),ec="none"))
            y0+=hgt
    ax.set_xlim(0,mat.shape[0]); ax.set_ylim(0,ymax)
    ax.set_ylabel("bits"); ax.set_title(title,loc="left",pad=7,fontsize=8.8)
    pos=list(range(span[0],span[0]+mat.shape[0])) if span[0]<0 else list(range(span[0],span[0]+mat.shape[0]))
    # positions are numbered from the first arginine of the pair, which is position 0
    ax.set_xticks(np.arange(mat.shape[0])+0.5)
    ax.set_xticklabels([str(p) for p in pos],fontsize=7.0)
    tidy(ax)

fig,axes=plt.subplots(3,1,figsize=(7.2,5.0),gridspec_kw=dict(hspace=0.70,height_ratios=[1.35,1,1]))
L=Q["logo_tat"]; ymax=max(max(L["bits"]),max(Q["logo_sec"]["bits"]),max(Q["logo_osec"]["bits"]))*1.08
draw_logo(axes[0],L["mat"],L["bits"],L["span"],
          f"Planctomycetota Buf2, Tat-assigned (n = {L['n']}), aligned on the twin-arginine",ymax)
axes[0].axvspan(6,8,color="#eef4fa",zorder=0)

S=Q["logo_sec"]; draw_logo(axes[1],S["mat"],S["bits"],S["span"],
          f"Planctomycetota Buf2, Sec-assigned (n = {S['n']}), aligned on the initiator methionine",ymax)
O=Q["logo_osec"]; draw_logo(axes[2],O["mat"],O["bits"],O["span"],
          f"Buf2 from other phyla, Sec-assigned (n = {O['n']}), aligned on the initiator methionine",ymax)
axes[2].set_xlabel("Residue position")
for a,l in zip(axes,"ABC"): panel(a,l,dx=-0.075,dy=1.40)
import matplotlib.patches as mp
h=[mp.Patch(fc="#0072B2",label="basic (R K H)"),mp.Patch(fc="#D55E00",label="acidic (D E)"),
   mp.Patch(fc="#009E73",label="polar (S T N Q C Y)"),mp.Patch(fc="#444444",label="hydrophobic / G P")]
axes[0].legend(handles=h,ncol=4,loc="lower left",bbox_to_anchor=(0,1.30),fontsize=7.2,
               handlelength=1.1,columnspacing=1.3,handletextpad=0.5)
fig.savefig(FIGDIR+"fig3.pdf"); fig.savefig(FIGDIR+"fig3.png"); print("fig3 ok")
