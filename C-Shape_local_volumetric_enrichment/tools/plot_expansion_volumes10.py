#!/usr/bin/env python3
"""Visualize configured CSF-CUF kinematics by longitudinal element and polygon."""
import argparse
from pathlib import Path
from collections import Counter
import numpy as np
import yaml


def assignments(cuf, n):
    opts = cuf.get('basis_options') or {}
    exps = opts.get('expansions')
    if exps is None:
        if 'node_groups' in opts or 'node_bases' in opts:
            raise ValueError('This nodal schema requires explicit expansions and node_groups')
        name = Path(str(cuf['basis'])).stem
        return {name: dict(opts, order=cuf['order'])}, [name]*n
    labels = [None]*n
    for g in opts['node_groups']:
        a,b = g['nodes']; name = g['expansion']
        if not (0 <= a <= b < n) or name not in exps or any(v is not None for v in labels[a:b+1]):
            raise ValueError(f'Invalid or overlapping node group: {g}')
        labels[a:b+1] = [name]*(b-a+1)
    if None in labels:
        raise ValueError('Node groups do not cover the longitudinal mesh')
    return exps, labels


def describe(name, exp, polygon):
    if 'default_order' in exp or 'polygon_orders' in exp:
        p = exp.get('polygon_orders', {}).get(polygon, exp.get('default_order', exp.get('order')))
        if p is None:
            raise ValueError(f'Missing default order in {name}')
        return 'LE9' if p == 2 else f'LE9 + interior p={p}'
    return f'{name} (p={exp["order"]})'


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', type=Path)
    p.add_argument('--csf-yaml', type=Path, help='Override model path from problem YAML')
    p.add_argument('--output', type=Path, default=Path('expansion_volumes.png'))
    p.add_argument('--samples', type=int, default=5, help='Geometry stations per element')
    p.add_argument('--explode', type=float, default=0.0, help='Transverse separation fraction')
    p.add_argument('--alpha', type=float, default=.85)
    p.add_argument('--show', action='store_true')
    args = p.parse_args()
    if args.samples < 2 or args.explode < 0 or not 0 < args.alpha <= 1:
        p.error('Require samples >= 2, explode >= 0 and 0 < alpha <= 1')
    import matplotlib
    if not args.show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from csf.cuf.csf_bridge import CSFCUFModelBridge
    case = yaml.safe_load(args.case.read_text())
    model = args.csf_yaml
    if model is None:
        problem = args.case.parent / case['problem']['yaml']
        model = problem.parent / yaml.safe_load(problem.read_text())['model']['csf_yaml']
    bridge = CSFCUFModelBridge.from_yaml(model.resolve())
    provider = bridge.section_provider
    x0,x1 = map(float,provider.longitudinal_domain())
    long = case['longitudinal']
    if long['method'] != 'finite_element':
        raise ValueError('Only longitudinal finite_element is supported')
    edges = np.asarray(long['element_boundaries'],float)
    degree = int(long['order'])
    if degree < 1 or len(edges)<2 or not np.all(np.diff(edges)>0) or not np.allclose(edges[[0,-1]],[x0,x1]):
        raise ValueError('Invalid longitudinal mesh or mismatch with CSF interval')
    exps, labels = assignments(case['cuf'], (len(edges)-1)*degree+1)
    first = tuple(provider.domains(x0))
    inspect = getattr(provider,'inspect_section_entities',None)
    names = ({int(e['idx'])+1:e['s0_name'] for e in inspect(x0)} if callable(inspect)
             else {int(d.domain_id):d.name for d in first})
    for exp in exps.values():
        unknown = set(exp.get('polygon_orders',{}))-set(names.values())
        if unknown:
            raise ValueError(f'Unknown polygon names: {unknown}')
    fig = plt.figure(figsize=(14,8),layout='constrained')
    ax = fig.add_subplot(projection='3d')
    colors = {}; counts = Counter(); all_xyz=[]
    cmap = plt.get_cmap('tab20')
    for i,(a,b) in enumerate(zip(edges,edges[1:])):
        nodal = labels[i*degree:i*degree+degree+1]
        stations = np.linspace(a,b,args.samples)
        sections = [{int(d.domain_id):d for d in provider.domains(float(x))} for x in stations]
        if any(set(s)!=set(names) for s in sections):
            raise ValueError('Changing domain topology is not supported')
        for k,name in names.items():
            domains = [s[k] for s in sections]
            weights = [float(bridge.field.section(float(x)).polygons[k-1].weightabs) for x in stations]
            if all(w==0 for w in weights):
                continue
            if any(w<=0 for w in weights):
                raise ValueError(f'Changing active material status: {name}')
            rings = [np.asarray(d.vertices,float) for d in domains]
            if any(r.shape != rings[0].shape for r in rings):
                raise ValueError(f'Changing vertex count: {name}')
            # Preserve the actual set of nodal expansions, including mixed elements.
            kinds = tuple(dict.fromkeys(describe(t,exps[t],name) for t in nodal))
            key = ' + '.join(kinds) if len(kinds)==1 else 'Mixed: ' + ' / '.join(kinds)
            if key not in colors:
                colors[key] = cmap(len(colors)%20)
            xyz=[]
            for x,r,s in zip(stations,rings,sections):
                center = np.concatenate([np.asarray(d.vertices,float) for d in s.values()]).mean(axis=0)
                r = r + args.explode*(r.mean(axis=0)-center)
                xyz.append(np.column_stack([np.full(len(r),x),r]))
            faces=[xyz[0],xyz[-1]]
            for r,t in zip(xyz,xyz[1:]):
                for j in range(len(r)):
                    h=(j+1)%len(r)
                    faces.append([r[j],r[h],t[h],t[j]])
            # The first two faces are the actual longitudinal FE sections.
            # Highlight their contours without adding any overlaid wireframe.
            fem_edges = ['0.10', '0.10'] + ['0.25']*(len(faces)-2)
            fem_widths = [1.2, 1.2] + [.25]*(len(faces)-2)
            ax.add_collection3d(Poly3DCollection(faces,facecolor=colors[key],edgecolors=fem_edges,linewidths=fem_widths,alpha=args.alpha))
            all_xyz.extend(xyz); counts[key]+=1
    if not all_xyz:
        raise ValueError('No active volumes')
    xyz=np.concatenate(all_xyz); lo=xyz.min(axis=0); hi=xyz.max(axis=0)
    for setter,l,h in zip((ax.set_xlim,ax.set_ylim,ax.set_zlim),lo,hi):
        setter(l,h)
    ax.set_box_aspect(np.maximum(hi-lo,1e-12))
    ax.set(xlabel='x [m]',ylabel='y [m]',zlabel='z [m]',title=case.get('case',{}).get('name',args.case.stem))
    ax.view_init(elev=25,azim=-65)
    ax.legend(handles=[Patch(facecolor=c,label=f'{k} ({counts[k]} volumes)') for k,c in colors.items()],loc='upper left',bbox_to_anchor=(0,1),fontsize=8)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.output,dpi=220)
    print(f'Saved {args.output}')
    for k,n in counts.items(): print(f'{n:5d}  {k}')
    if args.show: plt.show()
    plt.close(fig)

if __name__ == '__main__':
    main()
