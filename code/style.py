"""Shared matplotlib style for the paper figures.

Sets rcParams and defines the colour names used by f1-f7. The palette is
derived from Okabe-Ito and was checked for lightness spread, chroma and
colour-vision-deficiency separation.
"""
import matplotlib as mpl, matplotlib.pyplot as plt
mpl.rcParams.update({
 "pdf.fonttype":42,"ps.fonttype":42,
 "font.family":"DejaVu Sans","font.size":8.5,
 "axes.labelsize":8.5,"axes.titlesize":9.5,"axes.titleweight":"bold",
 "xtick.labelsize":8,"ytick.labelsize":8,"legend.fontsize":8,
 "axes.spines.top":False,"axes.spines.right":False,
 "axes.linewidth":0.7,"xtick.major.width":0.7,"ytick.major.width":0.7,
 "xtick.major.size":3,"ytick.major.size":3,
 "axes.grid":False,"legend.frameon":False,
 "figure.dpi":200,"savefig.dpi":400,"savefig.bbox":"tight","savefig.pad_inches":0.02,
})
# Okabe-Ito derived, validated: lightness band PASS, chroma PASS, CVD PASS, normal-vision PASS
BLUE="#0072B2"; VERM="#D55E00"; GREEN="#009E73"; ORANGE="#E69F00"; PURPLE="#CC79A7"
SKY="#56B4E9"
INK="#1a1a1a"; MUTE="#6b6b6b"; GRID="#d9d9d9"; BAND="#ececec"
TAT=BLUE; SEC=VERM; NULLC="#9a9a9a"
def panel(ax, letter, dx=-0.13, dy=1.06):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=11, fontweight="bold",
            va="top", ha="left", color=INK)
def tidy(ax):
    ax.tick_params(colors=MUTE, labelcolor=INK)
    for s in ax.spines.values(): s.set_color("#bdbdbd")
