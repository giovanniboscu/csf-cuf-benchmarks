"""Solve a versioned FEM3D NPZ; requires NumPy and OpenSeesPy only."""
import argparse
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from opensees_solver import solve_opensees

def run(model,output,system=None):
    if Path(model).resolve()==Path(output).resolve(): raise ValueError("Keep model and solution separate")
    with np.load(model,allow_pickle=False) as z: d={k:z[k] for k in z.files}
    if str(d["schema_version"]) not in ("fem3d-2.3.0","fem3d-2.4.0") or str(d["status"])!="mesh_only":
        raise ValueError("Expected unsolved FEM3D model")
    mesh=SimpleNamespace(nodes=d["nodes"],elements=d["elements"])
    plan=SimpleNamespace(fixity=d["fixed_dof_mask"],gauge_weights=d["axial_gauge_weights"],gauge_anchor=int(d["gauge_node"]))
    nn=len(mesh.nodes); ne=len(mesh.elements)
    nnode=8 if str(d["schema_version"])=="fem3d-2.3.0" else 20
    if str(d.get("element_type","H8"))!=f"H{nnode}": raise ValueError("Checkpoint element type/schema mismatch")
    if mesh.nodes.shape!=(nn,3) or mesh.elements.shape!=(ne,nnode) or not np.isfinite(mesh.nodes).all() or nn==0 or ne==0:
        raise ValueError("Invalid checkpoint mesh")
    if mesh.elements.min()<0 or mesh.elements.max()>=nn or not np.issubdtype(mesh.elements.dtype,np.integer):
        raise ValueError("Invalid checkpoint connectivity")
    if plan.fixity.shape!=(nn,3) or d["nodal_loads"].shape!=(nn,3) or not np.isfinite(d["nodal_loads"]).all():
        raise ValueError("Invalid checkpoint boundary/load array")
    if not np.array_equal(np.flatnonzero(plan.fixity.any(axis=1)),d["support_nodes"]):
        raise ValueError("Inconsistent support node list")
    if len(d["element_material_kind"])!=ne or len(d["element_material_args"])!=ne or len(d["element_material_nargs"])!=ne:
        raise ValueError("Inconsistent material list")
    mats=[]
    for name,args,n in zip(d["element_material_kind"],d["element_material_args"],d["element_material_nargs"]):
        if (str(name),int(n)) not in (("ElasticIsotropic",2),("ElasticOrthotropic",9)):
            raise ValueError("Invalid material in checkpoint")
        if not np.isfinite(args[:n]).all(): raise ValueError("Nonfinite material parameters")
        mats.append((str(name),tuple(args[:n])))
    system=system or str(d["solver_system"])
    u,tags,R,stress,shift=solve_opensees(mesh,mats,d["nodal_loads"],plan,system=system)
    if not np.isfinite(u).all(): raise RuntimeError("Nonfinite solution")
    support=d["support_nodes"]
    rforce=R.sum(axis=0)
    rmoment=np.cross(mesh.nodes[support],R).sum(axis=0)*float(d["length_to_m"])*1000
    d.update(displacement=u,element_material_tag=tags,support_reactions=R,gauss_stress=stress,
        axial_gauge_shift=np.asarray(shift),
        axial_gauge_residual=np.asarray(plan.gauge_weights@u[:,0] if plan.gauge_anchor>=0 else np.nan),
        support_reaction_force_N=rforce,support_reaction_moment_Nmm=rmoment,
        global_force_balance_N=d["force_resultant_N"]+rforce,
        global_moment_balance_Nmm=d["moment_resultant_Nmm"]+rmoment,
        status=np.asarray("solved_opensees"),solver_system=np.asarray(system))
    output=Path(output); output.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(output,**d)
    print(f"Saved {output}; force balance {d['global_force_balance_N']} N; moment balance {d['global_moment_balance_Nmm']} Nmm")
    return d

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("model");p.add_argument("output")
    p.add_argument("--system",choices=["SparseGeneral","UmfPack","Mumps","ProfileSPD",'SparseSYM'])
    a=p.parse_args(); run(a.model,a.output,a.system)
