"""Rebuild the three quantitative figures from the accompanying CSV files."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

root = Path(__file__).resolve().parents[1]
src = root / 'data'
out = root / 'img'
out.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':11, 'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlepad':10})
def save(fig, name):
    fig.savefig(out / (name+'.webp'), dpi=180, pil_kwargs={'lossless':True})
    plt.close(fig)

# Retain the native grid of each solution. No smoothing or nodal averaging.
names = ['LE22','L150-L100','P4 h28','OpenSees H20 S50']
files = ['LE_h1','LE_h1_p66_local_web1_corner_p4_L150_L100','P4_h28','H20_S50']
colors = ['#b52f42','#2255bb','#85369d','#007753']
profiles = [np.genfromtxt(src/(s+'.csv'),names=True,delimiter=',') for s in files]
for p,n in zip(profiles,names):
    assert np.all(np.diff(p['x_m'])>0)
    i = np.argmin(abs(p['x_m']-.5))
    assert abs(p['x_m'][i]-.5)<1e-10
    print(n, p['w_mm'][i],p['sigma_left_MPa'][i])
for ends in (False,True):
    fig,axes = plt.subplots(1,2,figsize=(11.6,4.6),sharey=ends)
    fig.subplots_adjust(left=.085,right=.975,bottom=.16,top=.75,wspace=.13 if ends else .24)
    for j,ax in enumerate(axes):
        field = 'sigma_left_MPa' if ends or j else 'w_mm'
        lo,hi = [(0,.1),(.9,1)][j] if ends else ((.485,.515) if j else (.4,.6))
        ax.set_title((['Left clamp','Right clamp'] if ends else ['Vertical displacement','Axial stress'])[j])
        ax.set_xlim(lo,hi)
        ax.set_xticks(np.linspace(lo,hi,6))
        ax.xaxis.set_major_formatter(FormatStrFormatter('%.3f' if j and not ends else '%.2f'))
        ax.set_xlabel('Longitudinal coordinate x [m]')
        if not ends or not j:
            ax.set_ylabel(r'$\sigma_{xx}$ [MPa], left limit' if field!='w_mm' else r'$u_z$ [mm]')
        ax.grid(ls=':',alpha=.5)
        for k,p in enumerate(profiles):
            x = p['x_m']
            sel = (x>=lo-1e-10)&(x<=hi+1e-10)
            ax.plot(x[sel],p[field][sel],label=names[k],color=colors[k],
                    ls=['-','none','-','--'][k],lw=[2,1,1.45,1.65][k],
                    marker=[None,'o','^',None][k],ms=5,mfc='none',mew=1.1,
                    markevery=[1,2,10,1][k],zorder=[3,6,4,5][k])
        if ends:
            ax.set_ylim(-37.5,-9)
            ax.axvline((lo+hi)/2,ls=':',color='.35',label='50 mm from clamp')
    fig.suptitle('Free-edge axial stress near the clamps' if ends else 'Free-edge response beneath the load',fontsize=16)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.91),ncol=5,frameon=False)
    save(fig,'clamps' if ends else 'midspan')

# Each percentage uses the reference norm in its own integration region.
with (src/'volume_metrics.csv').open() as f:
    rows=list(csv.DictReader(f))
models=list(dict.fromkeys(r['model'] for r in rows))
fig,axes=plt.subplots(1,2,figsize=(11,4.2))
fig.subplots_adjust(left=.13,right=.975,bottom=.18,top=.77,wspace=.2)
for j,ax in enumerate(axes):
    field=['displacement_vector','stress_tensor'][j]
    vals=[float(r['relative_L2_pct']) for r in rows if r['field']==field and r['region']=='A - left clamp']
    assert len(vals)==len(models)==5
    bars=ax.barh(range(5),vals,color=[colors[0],colors[1],'#687990','#44536b',colors[2]],height=.58)
    ax.set_yticks(range(5),[m.replace('Clamps P4 h28','P4 h28') for m in models] if not j else ['']*5)
    ax.invert_yaxis()
    ax.set_xlim(0,[3.25,14][j])
    ax.set_title(['Displacement vector','Stress tensor'][j])
    ax.bar_label(bars,fmt='%.3f',padding=5)
    ax.set_xlabel(r'Relative $L^2$ error [%]')
    ax.set_axisbelow(True)
    ax.grid(axis='x',ls=':',alpha=.6)
fig.suptitle('Errors over the first 100 mm of the beam',fontsize=16)
save(fig,'regional_errors')
