"""Generate explanatory geometry/material figures for the documented benchmark.
Run from any directory; figures are written beside this script.
Dimensions and laws are those documented in the benchmark model YAMLs.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import MultipleLocator

out = Path(__file__).parent
colors = ['#4278ae','#8598aa','#d18b55']
fig, axes = plt.subplots(3, 3, figsize=(10, 7.5), gridspec_kw={'width_ratios':[1, 3.2, 1]})
x = np.linspace(0,1000,201)
for i,(case,he,caption) in enumerate([('PC',100,'Constant geometry and material'),('PV',100,'Constant geometry, variable material'),('TV',70,'Variable geometry and material')]):
    h=100+(he-100)*x/1000
    ax=axes[i,1]
    ax.fill_between(x,h/2,h/2+25,facecolor=colors[0],edgecolor='k',linewidth=.65)
    ax.fill_between(x,-h/2,h/2,facecolor=colors[1],edgecolor='k',linewidth=.65)
    ax.fill_between(x,-h/2-25,-h/2,facecolor=colors[2],edgecolor='k',linewidth=.65)
    ax.set(xlim=(0,1000),ylim=(-83,83),title=f'{case}: {caption}',ylabel='Height [mm]')
    ax.set_xticks([0,500,1000])
    if i==2: ax.set_xlabel('Longitudinal coordinate [mm]')
    for j,height in [(0,100),(2,he)]:
        a=axes[i,j]
        for x0,y0,w,hh,c in [(-100/3,height/2,200/3,25,colors[0]),(-12.5,-height/2,25,height,colors[1]),(-100/3,-height/2-25,200/3,25,colors[2])]:
            a.add_patch(Rectangle((x0,y0),w,hh,facecolor=c,edgecolor='k',lw=.65))
        a.set(xlim=(-42,42),ylim=(-83,83),aspect='equal',title=('S0' if j==0 else 'S1'))
        a.set_xticks([]);a.set_yticks([])
        a.set_xlabel(f'{height+50:g} mm', fontsize=9, labelpad=3)
        for spine in a.spines.values(): spine.set_visible(False)
fig.legend([Rectangle((0,0),1,1,fc=c) for c in colors],['Top flange','Web','Bottom flange'],loc='lower center',ncol=3,frameon=False)
fig.tight_layout(rect=(0,.06,1,1))
fig.savefig(out/'geometry.png',dpi=180,bbox_inches='tight');plt.close(fig)

s=np.linspace(0,1,401)
fig,ax=plt.subplots(figsize=(8,4.6))
ax.plot(s,np.full_like(s,71.7),ls=':',lw=2,color='black',label='PC - all domains')
for c,y,label in zip(colors,[71.7*(1-.4*s**3),71.7*(1-.28*s**2),71.7*(1-1.2*s*(1-s))],['PV/TV - top flange','PV/TV - web','PV/TV - bottom flange']):
    ax.plot(s,y,color=c,lw=2,label=label)
ax.set(xlim=(0,1),ylim=(40,75),xlabel='Normalized longitudinal coordinate x/L',ylabel="Young’s modulus E [GPa]")
ax.grid(alpha=.22);ax.legend(loc='lower left',frameon=False);fig.tight_layout()
fig.savefig(out/'material_laws.png',dpi=180);plt.close(fig)
