# 5. Verify the problem, adapter and numerical result

[Previous: custom adapters](04_custom_adapters.md) · [Reading guide](README.md) · [Next: benchmark map](06_benchmark_map.md)

The Continuous Section Field (CSF; campo continuo di sezione) defines the physical object. The Carrera Unified Formulation (CUF; formulazione unificata di Carrera) approximates its displacement. An adapter error can change the physical conditions even when a solution converges numerically. Verify the physical problem before assessing numerical accuracy.

## 5.1 Physical checks before solving

- [ ] The geometry and material file is the intended one and its end stations and polygons match the physical beam.
- [ ] The coordinates are expressed in the solver's longitudinal $x$ and transverse $y,z$ convention, and every position is in the material or on its intended physical boundary.
- [ ] Each force vector has the intended sign and units; a point force, an intensity per length, an intensity per area and a torque are different quantities.
- [ ] For an inclined geometry, specify whether an intensity is per actual length/area or per projected coordinate.
- [ ] Document each permitted and forbidden displacement, including the distinction between axial translation and sectional warping.
- [ ] Ensure the selected installed module actually implements those laws and supports the physical geometry and approximation. Similar module names do not guarantee identical conditions.
- [ ] Check that input paths resolve from the declaring file and that the installed software accepts the adapter interface. Save the actual run environment separately with its results.

For a new load or constraint, establish an independently understandable physical example, such as a single point force on a cantilever, before implementing a complex distributed action.

## 5.2 Verify the algebraic load vector

Define $\mathbf q_v$ as an arbitrarily prescribed virtual coefficient vector, $H(P)$ as the interpolation matrix at the physical force point $P$, and $\mathbf p$ as the applied physical force vector. The virtual-work test is derived in [Section 2.2](02_loads_and_constraints.md#22-concentrated-force-scalar-to-vector):

$$
\mathbf q_v^T\mathbf f = (H(P)\mathbf q_v)^T\mathbf p .
$$

Check the equality for several vectors, including a virtual rigid translation and, if representable, rigid rotation. For distributed loads the independently integrated physical work replaces the right-hand side. Agreement tests the projection and indexing, not the structural stiffness.

For a point at a shared longitudinal node, verify that it is not counted twice. For varying nodal approximation, use a test where active catalogue term numbers differ from their local positions. The [tutorial tests](examples/tests/test_adapters.py) include both cases and an explicit virtual-work check.

### Force and moment resultants

Let $\mathbf r$ be the position of a force relative to a stated reference point and let $\mathbf p$ be the force. The vector cross product $\mathbf r\times\mathbf p$ is its moment about that point. For distributed physical forces, integrate all force components and their moments over the prescribed measure. For discrete forces, sum them.

Examples:

- Square axial problem: one 100-newton force along positive $x$, applied on the longitudinal axis; net moment about that axis is zero.
- Square end-face torsion: zero net force and the specified torque in the longitudinal direction. The torque adapter performs a resultant check at its integration points.
- I-section surface loading: verify the actual section edge and slope, intensity at the midpoint and vanishing half-wave intensity at both ends.
- I-section line-pair loading: two signed opposing force intensities; net transverse force is zero, but their moment does not vanish.
- C-section concentrated force: 1,000 newtons in negative solver $z$ at the specified point; check the physical moment relative to the same reference point in both solvers.

Do not simply sum the coefficients of the generalized load vector and interpret the result as a force resultant. Those coefficients are conjugate to the particular approximation coordinates.

## 5.3 Verify the constraints

Let $A_c$ denote the constraint matrix, $\mathbf b_c$ its prescribed right-hand sides, and $\mathbf q$ the solved displacement coefficients. The algebraic residual is the vector

$$
\mathbf r_c=A_c\mathbf q-\mathbf b_c.
$$

Examine its largest absolute component using a meaningful tolerance in the context of the constraint row scaling. Also reconstruct the physical displacements at many positions on the constrained section, not just at the points used to prescribe the equations.

Check that:

- zero displacement holds in exactly the prescribed directions and locations;
- constraints remove rigid-body motion without inadvertently suppressing deformational modes;
- independent constraint equations are used; linearly dependent rows can make the augmented system singular;
- the number of rows is appropriate for the active endpoint basis, not the size of the common catalogue at all longitudinal nodes;
- the intended unconstrained displacement or warping remains free.

For the square tutorial's two different initial clamp implementations, compare the **space of admissible displacements** (the coefficient vectors satisfying the homogeneous constraint equations), not equality of their matrix entries. For an independent nine-function endpoint basis, the physical trace and full coefficient clamp should both remove 27 displacement coefficients. The sampled clamp may use different scaled rows but impose the same zero trace. Test the physical trace and compare the final solution.

## 5.4 Verify equilibrium and an independent physical model

Let $K$ denote the assembled stiffness matrix, $\boldsymbol\lambda$ the constraint multipliers, and $\mathbf f$ the load vector. For the augmentation convention in [Section 2.6](02_loads_and_constraints.md#26-where-the-adapter-enters-the-solver), calculate

$$
\mathbf r_e=K\mathbf q+A_c^T\boldsymbol\lambda-\mathbf f.
$$

A small algebraic residual verifies the solved equations but does not establish that the model is physically appropriate. Check the physical force and moment reactions as well. If the solver provides equilibrated matrices or scaled variables, use the matching unscaled or scaled quantities consistently.

The independent three-dimensional finite-element method represents the volume by solid elements. To compare it with the beam formulation, ensure that both analyses use:

1. the same outer geometry and material fields;
2. the same physical load law, point/line/surface locations, units, signs and integration measures;
3. the same physical supports;
4. consistent physical output locations and component conventions;
5. adequate independent resolution of the reference mesh and of the beam approximation.

The installed I-section adapters expose solver-neutral descriptions such as `physical_surface_tractions`, `physical_line_loads` and `physical_boundary_condition`. The benchmark's [solid driver](../../I-Shape_variable_geometry_material/fem_driver_v2_2_0.py) can use compatible descriptors without copying the beam projection. Writing a custom adapter does not by itself extend all external drivers; verify what descriptors each one supports.

A concentrated force and an ideal clamp may create localized stress concentrations or singular behavior. A point value immediately at such a position may be sensitive to discretization and should not be the only validation metric. Compare displacement profiles, stresses on defined physical lines or volumes, section resultants and equilibrium measures where appropriate. Where a derivative has different left and right values at an element boundary, define which limit is compared.

## 5.5 Separate convergence studies

A convergence study changes numerical approximation while preserving the physical problem.

- For the square beam, transverse domain subdivision and approximation order can be examined with the same outer square, material laws, load and clamp.
- In the I-section, compare the longitudinal trigonometric and polynomial representations with the same physical problem; see [longitudinal basis study](../../I-Shape_variable_geometry_material/docs/PV_longitudinal_basis.md).
- In the C-section, keep the physical load and constraints fixed while selecting regions of enhanced kinematic resolution close to the load or the clamps. The [benchmark map](06_benchmark_map.md) links to the studies.

Report the chosen quantity, comparison locations, numerical tolerances, refinement sequence, reference, and all relevant solver settings. Do not equate convergence of a displacement with convergence of a local stress.

## 5.6 Status of the teaching package

The tutorial's three local Python modules were compiled and exercised through eight focused algebraic tests with small test doubles (synthetic objects implementing only the relevant interface). The tests check physical point descriptors, virtual work, one-time assembly at a shared node, endpoint and interior assembly with nonconsecutive catalogue terms, start-clamp row construction, equivalence of the two custom factory routes, and invalid input handling.

The two custom tutorial routes were solved and their saved numerical fields compared successfully. Repeat both checks in your own environment; the [software interface and verification guide](Release_and_validation.md) explains the commands, including how to verify the installed-adapter baseline independently. This tests tutorial implementations and their configuration equivalence; it is not a validation of the article benchmark. No published output is changed.

See [run and verify the examples](examples/README.md) for the commands.
