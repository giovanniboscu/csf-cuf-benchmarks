"""Generate dimensioned explanatory drawings for the I-section benchmark.
All dimensions are in mm; Young's modulus is in GPa for visualization.
Run from the benchmark root; output goes to img/ only.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Polygon, Rectangle, FancyArrowPatch, Circle
from matplotlib.collections import PolyCollection
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D

OUT = Path("img")
OUT.mkdir(exist_ok=True)
INK = "#263646"
GRAY = "#617483"
BLUE = "#236b96"
RED = "#b64237"
CMAP = LinearSegmentedColormap.from_list("modulus", ["#376aa4","#80b9c9","#f5d69a","#bd5144"])
NORM = Normalize(43.02,71.7)
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":INK,"axes.labelcolor":INK,"savefig.facecolor":"white"})

def color(e): return CMAP(NORM(e))
def modulus(s,case):
    s = np.asarray(s)
    if case=="PC": return [71.7+0*s]*3
    return [71.7*(1-.4*s**3),71.7*(1-.28*s**2),71.7*(1-1.2*s*(1-s))]
def h(s,case): return 150-30*np.asarray(s) if case=="TV" else 150+0*np.asarray(s)
def line(ax,x,y,**kw): ax.plot(x,y,color=kw.pop("color",INK),lw=kw.pop("lw",.9),**kw)
def arrow(ax,a,b,color=INK,lw=.9,scale=10,style="-|>"):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle=style,mutation_scale=scale,lw=lw,color=color,shrinkA=0,shrinkB=0,zorder=8))
def dimx(ax,a,b,y,refa,refb,label):
    for x,ref in [(a,refa),(b,refb)]: line(ax,[x,x],[ref,y+(-4 if y<ref else 4)],color=GRAY,lw=.65)
    arrow(ax,(a,y),(b,y),style="<->",scale=8)
    ax.text((a+b)/2,y+5,label,ha="center",va="bottom",fontsize=10,bbox=dict(facecolor="white",edgecolor="none",pad=1.3),zorder=10)
def dimy(ax,a,b,x,ref,label,side="right"):
    for y in [a,b]: line(ax,[ref,x+(4 if x>ref else -4)],[y,y],color=GRAY,lw=.65)
    arrow(ax,(x,a),(x,b),style="<->",scale=8)
    ax.text(x+(5 if side=="right" else -5),(a+b)/2,label,ha="left" if side=="right" else "right",va="center",fontsize=10,rotation=90,bbox=dict(facecolor="white",edgecolor="none",pad=1.0),zorder=10)
def blank(ax,limx,limy):
    ax.set(xlim=limx,ylim=limy,aspect="equal")
    ax.axis("off")
def section(ax,case,s):
    depth=float(h(s,case)); w=200/3; a=depth-50
    for (x,y,ww,hh),e in zip([(-w/2,depth/2-25,w,25),(-12.5,-a/2,25,a),(-w/2,-depth/2,w,25)],modulus(s,case)):
        ax.add_patch(Rectangle((x,y),ww,hh,facecolor=color(float(e)),edgecolor=INK,lw=1.0))
    line(ax,[-42,42],[0,0],color=GRAY,lw=.65,ls=(0,(7,3,1,3)))
    line(ax,[0,0],[-depth/2-5,depth/2+5],color=GRAY,lw=.65,ls=(0,(7,3,1,3)))
    dimx(ax,-w/2,w/2,depth/2+20,depth/2,depth/2,"66.67")
    dimy(ax,-depth/2,depth/2,62,w/2,f"{depth:.0f}")
    dimy(ax,-a/2,a/2,-63,-w/2,f"{a:.0f}","left")
    # wall thickness, indicated by dimension line and offset label
    dimx(ax,-12.5,12.5,-18,-a/2,-a/2,"25")
    dimy(ax,depth/2-25,depth/2,47,w/2,"25")
    dimy(ax,-depth/2,-depth/2+25,47,w/2,"25")
    blank(ax,(-85,85),(-91,108))

def elevation(ax,case):
    x=np.linspace(0,1000,401); s=x/1000; H=h(s,case)
    bounds=[(H/2-25,H/2),(-H/2+25,H/2-25),(-H/2,-H/2+25)]
    for (lo,hi),E in zip(bounds,modulus(s,case)):
        polys=[[(x[i],lo[i]),(x[i+1],lo[i+1]),(x[i+1],hi[i+1]),(x[i],hi[i])] for i in range(len(x)-1)]
        ax.add_collection(PolyCollection(polys,facecolors=CMAP(NORM((E[:-1]+E[1:])/2)),edgecolors="none",linewidths=0,antialiaseds=False))
        line(ax,x,lo);line(ax,x,hi)
    for end,depth in [(0,H[0]),(1000,H[-1])]:
        line(ax,[end,end],[-depth/2,depth/2])
    line(ax,[-38,1040],[0,0],color=GRAY,lw=.75,ls=(0,(9,4,2,4)),zorder=6)
    dimx(ax,0,1000,-140,-H[0]/2,-H[-1]/2,"1000")
    dimy(ax,-H[0]/2,H[0]/2,-42,0,f"{H[0]:.0f}","left")
    dimy(ax,-H[-1]/2,H[-1]/2,1042,1000,f"{H[-1]:.0f}")
    for xx,lab in [(0,"A"),(1000,"B")]:
        ax.text(xx,120,lab,ha="center",fontsize=12,fontweight="bold")
        line(ax,[xx,xx],[112,H[0]/2+5 if xx==0 else H[-1]/2+5],color=GRAY,ls="--",lw=.8)
    blank(ax,(-100,1100),(-175,148))

def export(fig,name):
    f=OUT/name
    fig.savefig(f,format="webp",dpi=220,pil_kwargs={"lossless":True,"method":6})
    plt.close(fig)

def model(case,title,subtitle):
    fig=plt.figure(figsize=(14,5.1),facecolor="white")
    fig.text(.045,.94,case+"  |  "+title,fontsize=23,fontweight="medium",va="top")
    fig.text(.045,.855,subtitle,fontsize=12,color=GRAY,va="top")
    ax=fig.add_axes([.035,.23,.64,.50]); elevation(ax,case)
    fig.text(.355,.74,"LONGITUDINAL ELEVATION",ha="center",fontsize=10,fontweight="bold",color=GRAY)
    for xpos,s,lab in [(.69,0,"SECTION A–A"),(.845,1,"SECTION B–B")]:
        ax=fig.add_axes([xpos,.17,.145,.57]);section(ax,case,s)
        fig.text(xpos+.0725,.74,lab,ha="center",fontsize=10,fontweight="bold",color=GRAY)
    cbax=fig.add_axes([.12,.11,.44,.03])
    cb=fig.colorbar(ScalarMappable(norm=NORM,cmap=CMAP),cax=cbax,orientation="horizontal",ticks=[43.02,50,60,71.7])
    cb.ax.set_xticklabels(["43.02","50","60","71.7"]); cb.ax.tick_params(labelsize=9,length=3)
    cb.set_label("Young's modulus E (GPa)",fontsize=10,labelpad=2)
    fig.text(.965,.055,"Dimensions in mm • sections enlarged relative to elevation",ha="right",color=GRAY,fontsize=9)
    export(fig,f"model_{case}.webp")

def support(ax,x,depth=75):
    # Conventional transverse support symbol, not a clamp.
    y=-depth
    line(ax,[x,x],[y,y-7],color=BLUE,lw=1.2)
    tri=Polygon([(x,y-7),(x-22,y-35),(x+22,y-35)],closed=True,facecolor="white",edgecolor=BLUE,lw=1.2,zorder=7)
    ax.add_patch(tri)
    for xx in (x-12,x+12): ax.add_patch(Circle((xx,y-41),5,edgecolor=BLUE,facecolor="white",lw=1.0,zorder=7))
    line(ax,[x-32,x+32],[y-47,y-47],color=BLUE,lw=1.2)
    for xx in np.linspace(x-29,x+29,6): line(ax,[xx,xx-7],[y-47,y-55],color=BLUE,lw=.7)
def static_section(ax,torsion):
    w=200/3; dep=150
    for x,y,ww,hh in [(-w/2,50,w,25),(-12.5,-50,25,100),(-w/2,-75,w,25)]:
        ax.add_patch(Rectangle((x,y),ww,hh,facecolor="#e2e8ef",edgecolor=INK,lw=1.2))
    line(ax,[-45,45],[0,0],color=GRAY,lw=.65,ls="--")
    line(ax,[0,0],[-80,85],color=GRAY,lw=.65,ls="--")
    if torsion:
        arrow(ax,(-w/2,75),(-w/2,110),color=RED,lw=1.5,scale=13)
        arrow(ax,(w/2,-75),(w/2,-110),color=RED,lw=1.5,scale=13)
        ax.scatter([-w/2,w/2],[75,-75],s=20,color=RED,zorder=10)
        ax.text(-w/2-8,101,"+",color=RED,ha="right",fontsize=13)
        ax.text(w/2+8,-103,"−",color=RED,ha="left",fontsize=13)
    else:
        for xx in np.linspace(-w/2,w/2,7):
            arrow(ax,(xx,-75),(xx,-112),color=RED,lw=1.2,scale=9)
        line(ax,[-w/2,w/2],[-112,-112],color=RED,lw=1.0)
    # Solver coordinate directions, shown apart from the section.
    arrow(ax,(50,35),(72,35),color=GRAY,scale=8)
    arrow(ax,(50,35),(50,57),color=GRAY,scale=8)
    ax.text(75,35,"y",fontsize=10,va="center")
    ax.text(50,60,"z",fontsize=10,ha="center")
    blank(ax,(-70,83),(-125,125))

def loading(torsion):
    title="Torsion" if torsion else "Bending"
    fig=plt.figure(figsize=(13,5.5),facecolor="white")
    fig.text(.045,.94,title+"  |  Loading and boundary conditions",fontsize=22,va="top")
    fig.text(.045,.855,"Longitudinal half-wave loading • common support conditions",fontsize=12,color=GRAY,va="top")
    ax=fig.add_axes([.035,.23,.71,.50]); blank(ax,(-90,1090),(-225,184))
    # representative prismatic elevation
    for y,hh in [(-75,25),(-50,100),(50,25)]:
        ax.add_patch(Rectangle((0,y),1000,hh,facecolor="#e2e8ef",edgecolor=INK,lw=1.0,zorder=2))
    line(ax,[-45,1045],[0,0],color=GRAY,lw=.7,ls=(0,(9,4,2,4)),zorder=3)
    arrow(ax,(1045,0),(1070,0),color=GRAY,scale=9)
    ax.text(1078,0,"x",ha="left",va="center",fontsize=11)
    x=np.linspace(0,1000,301); wave=78*np.sin(np.pi*x/1000)
    if torsion:
        line(ax,x,75+wave,color=RED,lw=1.05)
    line(ax,x,-75-wave,color=RED,lw=1.05)
    for xx in np.linspace(50,950,19):
        d=78*np.sin(np.pi*xx/1000)
        if torsion: arrow(ax,(xx,75),(xx,75+d),color=RED,lw=1.1,scale=8)
        arrow(ax,(xx,-75),(xx,-75-d),color=RED,lw=1.1,scale=8)
    for xx in (0,1000):
        support(ax,xx)
        ax.text(xx,-147,"A" if xx==0 else "B",ha="center",va="top",fontweight="bold",color=BLUE)
    dimx(ax,0,1000,-200,-132,-132,"1000 mm")
    if torsion:
        ax.text(500,166,"+q(x)",color=RED,ha="center",fontsize=12)
        ax.text(500,-35,"−q(x)",color=RED,ha="center",fontsize=12)
    else:
        ax.text(500,-35,"p(x), downward",color=RED,ha="center",fontsize=12)
    fig.text(.39,.75,"LONGITUDINAL ELEVATION",ha="center",fontsize=10,fontweight="bold",color=GRAY)
    sa=fig.add_axes([.77,.23,.19,.50]);static_section(sa,torsion)
    fig.text(.865,.75,"SECTION AT MIDSPAN",ha="center",fontsize=10,fontweight="bold",color=GRAY)
    fig.text(.045,.152,("Line loads on opposite longitudinal edges. Peak intensity: 1 N/mm of axial coordinate." if torsion else "Surface traction on the external bottom flange. Peak traction magnitude: 1 N/mm²."),fontsize=11,color=RED)
    fig.text(.045,.105,"Both end sections: transverse displacements restrained; axial motion and end warping not clamped.",fontsize=11,color=BLUE)
    fig.text(.045,.060,"Rigid axial translation removed by imposing zero mean axial displacement along the centroid line.",fontsize=10,color=GRAY)
    fig.text(.965,.018,"Prismatic geometry shown for clarity; same load definitions apply to the tapered model.",fontsize=9,ha="right",color=GRAY)
    export(fig,"static_torsion.webp" if torsion else "static_bending.webp")

if __name__=="__main__":
    model("PC","Prismatic constant material","Reference geometry and constant Young's modulus")
    model("PV","Prismatic variable material","Original geometry; three independent longitudinal material laws")
    model("TV","Tapered variable material","Same material laws as PV; clear web height decreases from 100 to 70 mm")
    loading(False)
    loading(True)
