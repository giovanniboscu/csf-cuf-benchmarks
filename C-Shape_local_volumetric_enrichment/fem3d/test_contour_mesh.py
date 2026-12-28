"""Audit the H20 mesh-only checkpoint for this specific Fig. 9 C-section."""
import argparse
from collections import Counter
import numpy as np

def audit(path):
    with np.load(path,allow_pickle=False) as d:
        assert d['status'].item() == 'mesh_only'
        assert d['element_type'].item() == 'H20'
        assert d['units'].item() == 'SI'
        n,c=d['nodes'],d['elements']
        assert c.ndim==2 and c.shape[1]==20 and len(c)>0
        assert np.isfinite(n).all() and c.min()>=0 and c.max()<len(n)
        assert np.unique(c).size==len(n), 'Unused nodes'
        assert np.all(np.diff(np.sort(c,axis=1),axis=1)>0), 'Repeated element node'
        assert len(np.unique(n,axis=0))==len(n), 'Duplicate coordinates'
        assert np.all(d['element_region']==0)
        # Standard OpenSees H20 ordering. Rectangular corner map must be affine.
        p=n[c]; a,b,e=p[:,1]-p[:,0],p[:,3]-p[:,0],p[:,4]-p[:,0]
        np.testing.assert_allclose(p[:,:8],p[:,0,None,:]+np.stack(
            [np.zeros_like(a),a,a+b,b,e,a+e,a+b+e,b+e],axis=1),atol=1e-12,rtol=0.)
        local=((0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7))
        for i,(j,k) in enumerate(local):
            np.testing.assert_allclose(p[:,8+i],(p[:,j]+p[:,k])/2,atol=1e-12,rtol=0.)
        vol=np.einsum('ij,ij->i',a,np.cross(b,e))
        assert np.all(vol>0.)
        np.testing.assert_allclose(d['element_volume'],vol,rtol=1e-9,atol=1e-16)
        np.testing.assert_allclose(vol.sum(),.00145,rtol=1e-10)
        # H20 interior face ownership must include all four midside nodes.
        corners=((0,1,2,3),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7))
        mids={tuple(sorted(edge)):8+i for i,edge in enumerate(local)}
        face_map=[f+tuple(mids[tuple(sorted((j,k)))] for j,k in zip(f,f[1:]+f[:1])) for f in corners]
        counts=Counter(tuple(sorted(row)) for f in face_map for row in c[:,f])
        assert max(counts.values())==2
        # Boundary faces must lie on the true eight-edge extruded perimeter or ends.
        V=np.array([[0,-.05],[.1,-.05],[.1,-.045],[.005,-.045],[.005,.045],[.1,.045],[.1,.05],[0,.05]])
        outside=[k for k,v in counts.items() if v==1]
        for f in outside:
            q=n[list(f)]
            if np.allclose(q[:,0],0.,atol=1e-12,rtol=0.) or np.allclose(q[:,0],1.,atol=1e-12,rtol=0.):
                continue
            assert any(np.allclose(q[:,1+int(a[0]!=b[0])],a[int(a[0]!=b[0])],atol=1e-12,rtol=0.) and
                np.all(q[:,1+int(a[0]==b[0])]>=min(a[int(a[0]==b[0])],b[int(a[0]==b[0])])-1e-12) and
                np.all(q[:,1+int(a[0]==b[0])]<=max(a[int(a[0]==b[0])],b[int(a[0]==b[0])])+1e-12)
                for a,b in zip(V,np.roll(V,-1,axis=0))), f'Unexpected exterior/crack face: {f}'
        np.testing.assert_allclose(d['element_E'],71.7e9,rtol=1e-10)
        np.testing.assert_allclose(d['element_nu'],.3,rtol=1e-10)
        np.testing.assert_allclose(d['nodal_loads'].sum(axis=0),[0,0,-1000],atol=1e-8)
        np.testing.assert_allclose(np.cross(n,d['nodal_loads']).sum(axis=0),[-100,500,0],atol=1e-8)
        expected=np.broadcast_to((np.isclose(n[:,0],0.,atol=1e-12,rtol=0.)|np.isclose(n[:,0],1.,atol=1e-12,rtol=0.))[:,None],n.shape)
        np.testing.assert_array_equal(d['fixed_dof_mask'],expected)
        print(f'H20 elements: {len(c)}; nodes: {len(n)}; total DOFs: {3*len(n)}; free DOFs: {3*len(n)-expected.sum()}')
        print(f'Volume: {vol.sum():.12g} m^3; min detJ: {vol.min()/8:.12g}; exterior faces: {len(outside)}')
        ratios=np.max(np.stack([np.linalg.norm(a,axis=1),np.linalg.norm(b,axis=1),np.linalg.norm(e,axis=1)]),axis=0)/np.min(np.stack([np.linalg.norm(a,axis=1),np.linalg.norm(b,axis=1),np.linalg.norm(e,axis=1)]),axis=0)
        print(f'Max aspect ratio: {ratios.max():.6g}')
        print('PASS: geometry, H20 ordering, conformity, volume, material, loads and clamps')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkpoint')
    audit(parser.parse_args().checkpoint)
