"""Independent OpenSees numerical kernel. No CSF or CUF imports."""
import numpy as np

def capture_native_stdbrick_stresses(ops, element_count: int) -> np.ndarray:
    """Read native OpenSees stresses, without reconstructing a material law.

    Each stdBrick supplies 8 Gauss points and 6 stress components:
    xx, yy, zz, xy, yz, xz.  Element tags start at 1.
    """
    result = np.empty((element_count, 8, 6), dtype=np.float64)
    for element_id in range(1, element_count + 1):
        raw = np.asarray(ops.eleResponse(element_id, 'stresses'), dtype=float)
        if raw.size != 48 or not np.isfinite(raw).all():
            raise RuntimeError(
                f'OpenSees stdBrick {element_id}: expected 48 finite native '
                f'Gauss stress values, received {raw.size}'
            )
        # Keep the native order of the eight Gauss points and six components per point.
        result[element_id - 1] = raw.reshape(8, 6)
    return result


def solve_opensees(mesh, material_definitions, nodal_loads: np.ndarray, boundary, *, system="SparseGeneral"):
    """Build and solve native OpenSees H8/H20; no independent FEM solver."""
    try:
        import openseespy.opensees as ops
    except ImportError as exc:
        raise RuntimeError('OpenSeesPy is required (openseespy).') from exc
    ops.wipe()
    ops.model('basic', '-ndm', 3, '-ndf', 3)
    for idx, (x, y, z) in enumerate(mesh.nodes, start=1):
        ops.node(idx, float(x), float(y), float(z))
    tags = {}
    mat = np.empty(len(mesh.elements), dtype=np.int64)
    # Reuse material tags only when the model name and all solver parameters match.
    for i, (name, args) in enumerate(material_definitions):
        key = (name, *map(float, args))
        if key not in tags:
            tag = len(tags) + 1
            tags[key] = tag
            ops.nDMaterial(name, tag, *map(float, args))
        mat[i] = tags[key]
    nnode=mesh.elements.shape[1]
    if nnode not in (8,20): raise ValueError('Expected H8 or H20 connectivity')
    # Convert zero-based mesh connectivity to the one-based node tags created above.
    for eid, (conn, tag) in enumerate(zip(mesh.elements, mat), start=1):
        args=[eid,*[int(a)+1 for a in conn],int(tag)]
        if nnode==8:
            ops.element('stdBrick',*args)
        else:
            try:
                ops.element('20NodeBrick',*args)
            except Exception:
                # The older command documentation requires explicit zero
                # body forces and mass density instead of optional arguments.
                if eid in ops.getEleTags(): raise
                ops.element('20NodeBrick',*args,0.,0.,0.,0.)
    support_nodes=np.flatnonzero(boundary.fixity.any(axis=1))
    for idx in support_nodes:
        ops.fix(int(idx) + 1, *map(int,boundary.fixity[idx]))
    ops.timeSeries('Linear', 1)
    ops.pattern('Plain', 1, 1)
    for i, force in enumerate(nodal_loads, start=1):
        if np.any(force != 0):
            ops.load(i, *map(float, force))
    if system not in ("SparseGeneral", "UmfPack", "Mumps", "ProfileSPD", "SparseSYM"):
        raise ValueError(f"Unsupported OpenSees system: {system}")
    if system == "SparseGeneral":
        ops.system(system, "-piv")
    else:
        ops.system(system)
    ops.numberer("RCM")
    ops.constraints("Plain")
    ops.integrator("LoadControl", 1.0)
    ops.algorithm("Linear")
    ops.analysis("Static")
    status = ops.analyze(1)
    if status != 0:
        raise RuntimeError(f'OpenSees static analysis failed: code {status}')
    u = np.asarray([ops.nodeDisp(i) for i in range(1, len(mesh.nodes) + 1)], dtype=float)
    ops.reactions()
    reactions = np.asarray([ops.nodeReaction(int(i) + 1) for i in support_nodes], dtype=float)
    # Free DOF residuals are audited separately; reactions are constrained components only.
    reactions=np.where(boundary.fixity[support_nodes],reactions,0.0)
    shift=0.0
    if boundary.gauge_anchor>=0:
        shift=float(boundary.gauge_weights @ u[:,0])
        u[:,0]-=shift  # pure translation, so strain and native stresses are unchanged
        # A significant axial reaction would mean the temporary pin carries physical load.
        anchor_reaction=reactions[np.where(support_nodes==boundary.gauge_anchor)[0][0],0]
        if abs(anchor_reaction)>1e-7*max(1.0,float(np.sum(np.abs(nodal_loads)))):
            raise RuntimeError(f'Nonzero artificial axial anchor reaction: {anchor_reaction:g} N')
    if nnode==8:
        stresses = capture_native_stdbrick_stresses(ops, len(mesh.elements))
    else:
        stresses=np.empty((len(mesh.elements),27,6))
        for eid in range(1,len(mesh.elements)+1):
            raw=np.asarray(ops.eleResponse(eid,'stress'),dtype=float)
            if raw.size==0: raw=np.asarray(ops.eleResponse(eid,'stresses'),dtype=float)
            if raw.size!=162 or not np.isfinite(raw).all():
                raise RuntimeError(f"20NodeBrick {eid}: expected 162 finite native stress values, got {raw.size}")
            stresses[eid-1]=raw.reshape(27,6)
    return u, mat, reactions, stresses, shift


