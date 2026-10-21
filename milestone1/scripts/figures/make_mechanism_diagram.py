"""Mechanism diagram for the background slide: p53's two arms, the acetylation requirement, and the two candidate IDH routes."""
import sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
out=sys.argv[1]
BG="#F6F4EF";INK="#1B2A41";MUT="#5B6676";ORG="#C2611C";ORGF="#FBE7D6";BLU="#2A6FB5";BLUF="#DCE8F5";GRY="#FFFFFF";EDGE="#C9C4B8";PUR="#6B4C9A";PURF="#ECE5F5"
plt.rcParams["font.family"]="DejaVu Sans"
fig=plt.figure(figsize=(16,7.6),facecolor=BG);ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,160);ax.set_ylim(-4,72);ax.axis("off")
def box(x,y,w,h,title,body,fc=GRY,ec=EDGE,tc=INK,lw=1.5,ls="-"):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0,rounding_size=1.6",fc=fc,ec=ec,lw=lw,ls=ls))
    ax.text(x+w/2,y+h-2.6,title,ha="center",va="top",fontsize=15.5,fontweight="bold",color=tc)
    if body: ax.text(x+w/2,y+h-7.2,body,ha="center",va="top",fontsize=12.5,color=INK,linespacing=1.35)
def arrow(x1,y1,x2,y2,c=INK,ls="-",lw=2.2,rad=0):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=20,color=c,lw=lw,ls=ls,connectionstyle=f"arc3,rad={rad}",shrinkA=2,shrinkB=2))
# column 1: IDH
box(3,26,28,22,"IDH1/2 mutation","Common in\nlower-grade glioma\n\nmakes 2-HG\n(α-KG ↓)",fc=PURF,ec=PUR,tc=PUR,lw=2)
# column 2: two routes
box(42,47,32,18,"Route A: acetylation?","Less acetyl-CoA /\nacetyltransferase activity\n→ less acetylated p53",fc=GRY,ec=PUR,tc=PUR,ls="--")
box(42,9,32,18,"Route B: methylation?","2-HG blocks TET enzymes\n→ hypermethylated\npromoters (G-CIMP)",fc=GRY,ec=PUR,tc=PUR,ls="--")
arrow(31,42,42,55,c=PUR,ls="--");arrow(31,32,42,18,c=PUR,ls="--")
# column 3: p53
box(84,34,22,16,"p53","Acetylated by\np300/CBP, Tip60\n(acetyl-CoA donor)")
arrow(74,56,84,46,c=PUR,ls="--");ax.text(78,54,"?",fontsize=20,fontweight="bold",color=PUR)
# column 4: two arms
box(117,42,40,26,"Canonical arm","needs acetylation\n\np21 (CDKN1A), PUMA (BBC3)\nNOXA (PMAIP1)\n\n→ cell-cycle arrest, apoptosis",fc=ORGF,ec=ORG,tc=ORG,lw=2)
box(117,6,40,26,"Metabolic arm","acetylation not needed\n\nTIGAR, GLS2, SLC7A11\nSESN1/2 …\n\n→ ROS control, metabolism",fc=BLUF,ec=BLU,tc=BLU,lw=2)
arrow(106,44,117,55,c=ORG,lw=2.6);arrow(106,40,117,19,c=BLU,lw=2.6)
arrow(74,16,119,42,c=PUR,ls="--",rad=0.35);ax.text(103,15,"?",fontsize=20,fontweight="bold",color=PUR)
# 3KR evidence strip
ax.text(137,37,"3KR mouse (p53 can’t be acetylated):\ncanonical lost, metabolic kept",ha="center",va="center",fontsize=11.5,color=MUT,style="italic")
ax.text(3,1.5,"Solid = established biology · dashed = what we test (Route A vs Route B is Milestone 2)",fontsize=12,color=MUT)
ax.text(3,-2.5,"Based on Li et al., Cell 2012; Wang et al., Cell Rep 2016; Xu et al., Cancer Cell 2011; Turcan et al., Nature 2012",fontsize=10.5,color=MUT,ha="left")
fig.savefig(out,dpi=150,facecolor=BG);print("saved")
