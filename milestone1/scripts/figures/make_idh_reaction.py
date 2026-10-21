"""IDH normal vs mutant reaction panel for the background slide."""
import sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
out=sys.argv[1]
BG="#F6F4EF";INK="#1B2A41";MUT="#5B6676";PUR="#6B4C9A";PURF="#ECE5F5";GRN="#2E7D5B";GRNF="#E0F0E8";WHITE="#FFFFFF";EDGE="#C9C4B8"
plt.rcParams["font.family"]="DejaVu Sans"
fig=plt.figure(figsize=(16,6.4),facecolor=BG);ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,160);ax.set_ylim(0,64);ax.axis("off")
def panel(x,y,w,h,fc,ec,title,sub):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0,rounding_size=1.8",fc=fc,ec=ec,lw=2))
    ax.text(x+2.5,y+h-2.5,title,ha="left",va="top",fontsize=17,fontweight="bold",color=ec)
    ax.text(x+2.5,y+h-7.4,sub,ha="left",va="top",fontsize=12.5,color=MUT)
def chip(x,y,txt,w=17,fc=WHITE,ec=EDGE,c=INK,bold=True):
    ax.add_patch(FancyBboxPatch((x-w/2,y-3.2),w,6.4,boxstyle="round,pad=0,rounding_size=1.2",fc=fc,ec=ec,lw=1.4))
    ax.text(x,y,txt,ha="center",va="center",fontsize=15,fontweight="bold" if bold else "normal",color=c)
def arr(x1,y1,x2,y2,c,ls="-",lw=2.6):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=22,color=c,lw=lw,ls=ls,shrinkA=0,shrinkB=0))
# Normal panel
panel(3,30,74,31,GRNF,GRN,"Normal IDH1 / IDH2","IDH1 in the cytoplasm, IDH2 in the mitochondria")
chip(16,42,"isocitrate",w=20);arr(27,42,49,42,GRN);chip(62,42,"α-KG",w=16,ec=GRN,c=GRN)
ax.text(38,46.3,"NADP⁺ → NADPH",ha="center",fontsize=12.5,color=GRN)
ax.text(40,34,"α-KG feeds enzymes that remove methyl marks (TET, KDMs)",ha="center",fontsize=12,color=INK)
# Mutant panel
panel(83,30,74,31,PURF,PUR,"Mutant IDH1 R132H / IDH2 R172","New activity gained by the mutant enzyme")
chip(96,42,"α-KG",w=16);arr(105,42,127,42,PUR);chip(141,42,"2-HG",w=16,fc=PUR,ec=PUR,c=WHITE)
ax.text(116,46.3,"NADPH → NADP⁺",ha="center",fontsize=12.5,color=PUR)
ax.text(120,34,"2-HG builds up to very high levels in the tumor",ha="center",fontsize=12,color=INK)
# Consequences
ax.add_patch(FancyBboxPatch((83,4),74,20,boxstyle="round,pad=0,rounding_size=1.8",fc=WHITE,ec=PUR,lw=1.6,ls="--"))
arr(141,38.8,141,24.6,PUR)
ax.text(86,20.5,"2-HG mimics α-KG and blocks:",ha="left",va="top",fontsize=13.5,fontweight="bold",color=PUR)
ax.text(86,15,"• TET enzymes → DNA hypermethylation (G-CIMP)\n• Histone demethylases (KDMs) → histone methylation ↑\n• NADPH used up → redox and metabolism shift",ha="left",va="top",fontsize=12.5,color=INK,linespacing=1.5)
ax.text(3,20,"Why this matters for p53:",ha="left",va="top",fontsize=13.5,fontweight="bold",color=INK)
ax.text(3,14.5,"These are the two candidate routes we test —\nmethylation of p53 target promoters (Route B)\nor altered acetylation capacity (Route A).",ha="left",va="top",fontsize=12.5,color=INK,linespacing=1.5)
fig.savefig(out,dpi=150,facecolor=BG);print("saved")
