"""Numerical H8 point location and interpolation; no physical-model dependency."""
import numpy as np
SIGNS=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]],float)
GAUSS=np.array([(r,s,t) for r in (-1,1) for s in (-1,1) for t in (-1,1)])/np.sqrt(3)

def shapes(q, nnode=8):
    if nnode==20:
        from h20 import shapes as h20_shapes
        return h20_shapes(q)
    if nnode!=8: raise ValueError("Expected H8 or H20")
    f=1+SIGNS*q
    N=np.prod(f,axis=1)/8
    D=np.column_stack([SIGNS[:,i]*np.prod(f[:,[j for j in range(3) if j!=i]],axis=1)/8 for i in range(3)])
    return N,D

def locate(nodes,elements,point,side="left",boxes=None):
    p=np.asarray(point,float)
    nnode=elements.shape[1]
    if boxes is None:
        boxes=bounding_boxes(nodes,elements)
    lo,hi=boxes
    tol=1e-10*max(1.,np.max(np.abs(nodes)))
    candidates=np.flatnonzero(np.all((p>=lo-tol)&(p<=hi+tol),axis=1))
    # At axial interfaces select the requested one-sided limit.
    candidates=candidates[np.argsort(nodes[elements[candidates,0],0],kind="stable")]
    if side=="right": candidates=candidates[::-1]
    for e in candidates:
        X=nodes[elements[e]]
        q=np.zeros(3)
        for _ in range(30):
            N,D=shapes(q,nnode)
            residual=N@X-p
            if np.linalg.norm(residual)<=tol: break
            try: q-=np.linalg.solve(X.T@D,residual)
            except np.linalg.LinAlgError: break
            if not np.isfinite(q).all() or np.max(abs(q))>1e5: break
        if np.max(abs(q))<=1+1e-8 and np.linalg.norm(shapes(q,nnode)[0]@X-p)<=tol:
            q=np.clip(q,-1,1)
            q[np.abs(q-1)<1e-10]=1.
            q[np.abs(q+1)<1e-10]=-1.
            return int(e),q,shapes(q,nnode)[0]
    raise ValueError(f"Physical point {p} outside discrete brick mesh")

def recover_gauss(stresses,q):
    # Polynomial in natural coordinates through native 2x2x2 Gauss samples.
    # Extrapolation to a surface is explicit, not native surface stress.
    weights=np.prod(1+3*q*GAUSS,axis=1)/8
    return weights@stresses

def bounding_boxes(nodes,elements):
    X=nodes[elements]
    lo,hi=X.min(axis=1),X.max(axis=1)
    if elements.shape[1]==20:
        from h20 import EDGES
        # Serendipity map = trilinear corner map + edge bubbles times
        # midside offsets. Each edge bubble lies in [0,1].
        delta=X[:,8:]-np.array([(X[:,i]+X[:,j])/2 for i,j in EDGES]).transpose(1,0,2)
        lo=np.minimum(lo,X[:,:8].min(axis=1)+np.minimum(delta,0).sum(axis=1))
        hi=np.maximum(hi,X[:,:8].max(axis=1)+np.maximum(delta,0).sum(axis=1))
    return lo,hi

def stress_from_field(X,U,q,C):
    """Exact FE displacement derivative and stored CSF-derived material matrix."""
    N,D=shapes(q,len(X))
    J=X.T@D
    if np.linalg.det(J)<=0: raise ValueError("Invalid brick Jacobian")
    g=U.T@np.linalg.solve(J.T,D.T).T
    eps=np.array([g[0,0],g[1,1],g[2,2],g[1,2]+g[2,1],g[0,2]+g[2,0],g[0,1]+g[1,0]])
    return C@eps
