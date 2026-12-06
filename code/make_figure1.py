#!/usr/bin/env python3
"""Figure 1 of the short report: Tat share by group, and hydropathy profiles.

Writes figures/figure1.pdf and figures/figure1.png.
"""
import os,sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _paths import DATA, SIGNALP, SEQS, TABLES, OUT, FIGDIR, FIGROOT
import csv, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.linewidth':0.8,
                 'xtick.direction':'out','ytick.direction':'out','savefig.dpi':300})

KD = dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,
          L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
def rdfa(p):
    d={};k=None
    for l in open(p):
        l=l.rstrip()
        if l.startswith('>'): k=l[1:].split()[0]; d[k]=''
        elif k: d[k]+=l.strip()
    return d
def hreg(seq,win=9,scan=40):
    s=seq[:scan]; v=[KD.get(c,0.0) for c in s]
    if len(v)<win: return None
    return max(sum(v[i:i+win])/win for i in range(len(v)-win+1))

pl=rdfa(SEQS+'planct_buf2_auth.faa')
ot=rdfa(SEQS+'buf2_other_sample_1000.faa')
plc={}
for i,l in enumerate(open(SIGNALP+'signalp_planct_buf2_98.tsv')):
    if i: c=l.rstrip('\n').split('\t'); plc[c[0]]=c[2]
otc={}
for i,l in enumerate(open(SIGNALP+'signalp_buf2_other_sample.tsv')):
    if i: c=l.rstrip('\n').split('\t'); otc[c[0]]=c[1]
recl=set(pl)&set(ot)
meta={r['id']:r for r in csv.DictReader(open(TABLES+'metadata.tsv'),delimiter='\t')}

fig=plt.figure(figsize=(7.2,6.9))
gs=fig.add_gridspec(2,2,hspace=0.78,wspace=0.32,height_ratios=[1,1])

# ---------- A: enrichment across arms ----------
axA=fig.add_subplot(gs[0,:])
arms=[("Buf2\nPlanctomycetota",98,69),("Buf2\nAcidobacteriota",83,17),
      ("Buf2\nVerrucomicrobiota",49,4),("Buf2\nother phyla",990,33),
      ("Buf1\nother phyla",1000,13),("background\nPlanctomycetota",171,13),
      ("background\nAcidobacteriota",377,37)]
pct=[100*t/n for _,n,t in arms]
cols=['#1b4965']+['#8d99ae']*4+['#c9cbd3']*2
b=axA.bar(range(len(arms)),pct,color=cols,edgecolor='black',linewidth=0.6,width=0.68)
axA.set_xticks(range(len(arms)))
axA.set_xticklabels([a[0].replace('\n',' ') for a in arms],fontsize=6.6,rotation=28,ha='right',rotation_mode='anchor')
axA.set_ylabel('Tat signal peptides (%)')
axA.set_ylim(0,80)
for i,(lab,n,t) in enumerate(arms):
    axA.text(i,pct[i]+1.6,f"{pct[i]:.1f}\n$n$={n}",ha='center',fontsize=6.2,linespacing=1.25)
axA.axhspan(7.6,9.81,color='#d8a657',alpha=0.22,zorder=0)
axA.text(-0.62,13.0,'background range',fontsize=6,va='center',ha='left',color='#8a6a22')
axA.set_title('A   Tat share by protein family and phylum',loc='left',fontsize=9.5,fontweight='bold')
axA.spines[['top','right']].set_visible(False)

# ---------- B: h-region hydrophobicity ----------
axB=fig.add_subplot(gs[1,0])
g={'Planct\nTat':[],'Planct\nSec':[],'other phyla\nSec':[]}
for k,s in pl.items():
    h=hreg(s)
    if h is not None: g['Planct\nTat' if plc[k]=='TAT' else 'Planct\nSec'].append(h)
for k,s in ot.items():
    if k in recl or otc[k]!='SEC': continue
    h=hreg(s)
    if h is not None: g['other phyla\nSec'].append(h)
data=[g['Planct\nTat'],g['Planct\nSec'],g['other phyla\nSec']]
parts=axB.violinplot(data,showextrema=False,widths=0.8)
for pc,c in zip(parts['bodies'],['#1b4965','#8d99ae','#c9cbd3']):
    pc.set_facecolor(c); pc.set_alpha(0.75); pc.set_edgecolor('black'); pc.set_linewidth(0.6)
bp=axB.boxplot(data,widths=0.12,showfliers=False,patch_artist=True,
               medianprops=dict(color='white',linewidth=1.3),
               boxprops=dict(facecolor='black',edgecolor='black'),
               whiskerprops=dict(color='black',linewidth=0.8),capprops=dict(linewidth=0.8))
axB.set_xticks([1,2,3]); axB.set_xticklabels(list(g),fontsize=6.8)
axB.set_ylabel('h-region hydrophobicity\n(max mean Kyte-Doolittle)')
axB.set_title('B   Sec-avoidance signature',loc='left',fontsize=9.5,fontweight='bold')
axB.spines[['top','right']].set_visible(False)
axB.plot([1,1,3,3],[2.95,3.02,3.02,2.95],lw=0.8,c='black')
axB.text(2,3.05,'$p$ = 4.7×10$^{-20}$',ha='center',fontsize=6.8)
axB.plot([2,2,3,3],[2.72,2.78,2.78,2.72],lw=0.8,c='black')
axB.text(2.5,2.80,'n.s. ($p$ = 0.95)',ha='center',fontsize=6.4)
axB.set_ylim(1.1,3.25)

# ---------- C: isolate vs MAG ----------
axC=fig.add_subplot(gs[1,1])
it=ist=mt=ms=0
for k in pl:
    iso=meta[k]['isolate']=='1'; tat=plc[k]=='TAT'
    if iso:
        it+= tat; ist+= (not tat)
    else:
        mt+= tat; ms+= (not tat)
x=[0,1]
axC.bar(x,[100*it/(it+ist),100*mt/(mt+ms)],color=['#1b4965','#8d99ae'],
        edgecolor='black',linewidth=0.6,width=0.5)
axC.set_xticks(x); axC.set_xticklabels([f'cultured\nisolates\n($n$={it+ist})',f'MAGs\n($n$={mt+ms})'],fontsize=7)
axC.set_ylabel('Tat signal peptides (%)'); axC.set_ylim(0,132)
axC.text(0,101.5,f'{it}/{it+ist}  (100%)',ha='center',fontsize=7)
axC.text(1,100*mt/(mt+ms)+3,f'{mt}/{mt+ms}  ({100*mt/(mt+ms):.1f}%)',ha='center',fontsize=7)
axC.axhline(7.60,ls='--',lw=0.8,c='#8a6a22')
axC.text(-0.33,12.5,'phylum background (7.6%)',fontsize=6,color='#8a6a22',ha='left')
axC.plot([0,0,1,1],[118,122,122,118],lw=0.8,c='black')
axC.text(0.5,123.5,'$p$ = 1.5×10$^{-4}$',ha='center',fontsize=6.8)
axC.set_title('C   Assembly quality control',loc='left',fontsize=9.5,fontweight='bold')
axC.spines[['top','right']].set_visible(False)

fig.savefig(FIGROOT+'figure1.png',bbox_inches='tight')
fig.savefig(FIGROOT+'figure1.pdf',bbox_inches='tight')
print("wrote figure1.png / figure1.pdf")
print("panel B n:", [len(d) for d in data])
print("panel C:", it,ist,mt,ms)
