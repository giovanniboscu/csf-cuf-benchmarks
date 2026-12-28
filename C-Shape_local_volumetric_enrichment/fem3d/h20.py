"""Twenty-node serendipity geometry/kinematics; OpenSees local numbering."""
import numpy as np
from dataclasses import replace

CORNERS=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                  [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]],float)
EDGES=((0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),
       (0,4),(1,5),(2,6),(3,7))
NATURAL=np.vstack((CORNERS,[(CORNERS[i]+CORNERS[j])/2 for i,j in EDGES]))
MID=NATURAL[8:]

def shapes(q):
    q=np.asarray(q,float)
    f=1+CORNERS*q
    p=np.prod(f,axis=1)
    g=CORNERS@q-2
    N=np.empty(20); D=np.empty((20,3))
    N[:8]=p*g/8
    for i in range(3):
        others=[j for j in range(3) if j!=i]
        D[:8,i]=(CORNERS[:,i]*np.prod(f[:,others],axis=1)*g+p*CORNERS[:,i])/8
    for a in range(3):
        ids=np.flatnonzero(MID[:,a]==0)
        b,c=[j for j in range(3) if j!=a]
        m=MID[ids]
        fb,fc=1+m[:,b]*q[b],1+m[:,c]*q[c]
        N[8+ids]=(1-q[a]**2)*fb*fc/4
        D[8+ids,a]=-2*q[a]*fb*fc/4
        D[8+ids,b]=(1-q[a]**2)*m[:,b]*fc/4
        D[8+ids,c]=(1-q[a]**2)*fb*m[:,c]/4
    return N,D

def upgrade_axial_half_mesh(fine, nx):
    """Combine pairs of axial H8 cells sampled from CSF at half spacing.
    Axial midside nodes are actual CSF-meshed nodes, not endpoint averages.
    Transverse midsides lie on straight numerical section edges.
    """
    if len(fine.elements)%(2*nx): raise ValueError("Invalid half-step mesh")
    n=len(fine.elements)//(2*nx)
    E=fine.elements.reshape(2*nx,n,8)
    R=fine.element_region.reshape(2*nx,n)
    nodes=list(fine.nodes.copy()); cache={}; conn=[]; regions=[]
    for k in range(nx):
        for i in range(n):
            a,b=E[2*k,i],E[2*k+1,i]
            if R[2*k,i]!=R[2*k+1,i] or not np.array_equal(a[[1,2,5,6]],b[[0,3,4,7]]):
                raise ValueError("Nonmatching axial half-cell topology")
            corners=np.array([a[0],b[1],b[2],a[3],a[4],b[5],b[6],a[7]])
            axial={0:int(a[1]),2:int(a[2]),4:int(a[5]),6:int(a[6])}
            mids=[]
            for j,(p,q) in enumerate(EDGES):
                key=tuple(sorted((int(corners[p]),int(corners[q]))))
                if j in axial:
                    m=axial[j]
                    if key in cache and cache[key]!=m: raise ValueError("Nonconforming H20 axial edge")
                    cache[key]=m
                elif key not in cache:
                    cache[key]=len(nodes);nodes.append((fine.nodes[key[0]]+fine.nodes[key[1]])/2)
                mids.append(cache[key])
            conn.append([*corners,*mids]);regions.append(R[2*k,i])
    X=np.asarray(nodes); E=np.asarray(conn,dtype=np.int64)
    if len(np.unique(E))!=len(X): raise ValueError("Unconnected H20 nodes")
    x0,x1=X[:,0].min(),X[:,0].max()
    ends=lambda x:np.flatnonzero(np.isclose(X[:,0],x,rtol=0,atol=1e-10*max(1.,x1-x0)))
    return replace(fine,nodes=X,elements=E,element_region=np.asarray(regions),
                   element_xmid=(X[E[:,0],0]+X[E[:,1],0])/2,
                   end0_nodes=ends(x0),end1_nodes=ends(x1))

def centroid(xyz):
    # 5-point rule integrates the polynomial H20 volume and first moment.
    return _centroid(np.asarray(xyz,float))

def _quadrature():
    q,w=np.polynomial.legendre.leggauss(5)
    pts=[(shapes((r,s,t)),wr*ws*wt) for r,wr in zip(q,w)
         for s,ws in zip(q,w) for t,wt in zip(q,w)]
    return (np.array([a[0][0] for a in pts]),np.array([a[0][1] for a in pts]),
            np.array([a[1] for a in pts]))

QN,QD,QW=_quadrature()
def _centroid(X):
    J=np.einsum('na,qnb->qab',X,QD)
    det=np.linalg.det(J)
    if not np.all(np.isfinite(det)) or np.any(det<=0): raise ValueError("Invalid H20 Jacobian")
    dv=det*QW
    return dv@(QN@X)/dv.sum(),float(dv.sum())
