# 2. From physical loads and constraints to numerical equations

[Previous: model, problem and case](01_model_problem_case.md) · [Reading guide](README.md) · [Next: existing adapters](03_existing_adapters.md)

The Continuous Section Field (CSF; campo continuo di sezione) supplies physical geometry and materials. The Carrera Unified Formulation (CUF; formulazione unificata di Carrera) supplies the displacement approximation. A **problem adapter** translates a physical force and/or prescribed displacement into algebraic data compatible with that approximation. It does not merely forward the original force value to an arbitrary numerical node.

## 2.1 Coordinate and notation convention

Let $x$ be the solver coordinate along the beam and $y,z$ the two physical transverse coordinates. Let $x_0,x_1$ be the endpoints, with positive length $L=x_1-x_0$. Let $u_c(x,y,z)$ denote a displacement component, where $c$ is one of the directions $x$, $y$ or $z$.

Use the following symbols:

- $a$: local longitudinal node number within an element; $n$ denotes the corresponding global node number.
- $N_a(x)$: longitudinal interpolation function of local node $a$, nonzero only on its support.
- $\tau$: index of a transverse function in the common catalogue (a catalogue is the ordered collection of all available scalar transverse functions).
- $F_\tau(x,y,z)$: transverse function evaluated at a physical position. The explicit $x$ argument allows changing geometry and bases that depend on the longitudinal position.
- $\mathcal S_n$: set of catalogue indices active at global node $n$.
- $q_{n\tau c}$: unknown generalized displacement coefficient at node $n$, for catalogue term $\tau$ and component $c$. A generalized coefficient multiplies a function; it is not necessarily a physical point displacement.

For one element, the scalar displacement is approximated by

$$
u_c(x,y,z)=\sum_a N_a(x)\sum_{\tau\in\mathcal S_{n(a)}} F_\tau(x,y,z)q_{n(a)\tau c}.
$$

Here $n(a)$ maps the local node to its global node. The same scalar functions represent each of the three displacement components, with different coefficients. Stacking the components gives the displacement vector $\mathbf u=(u_x,u_y,u_z)^T$, where superscript $T$ means transpose (column and row orientation are exchanged).

Stack all active generalized displacement coefficients in a column vector $\mathbf q$. A **degree of freedom** is one independent unknown coefficient in this vector prior to imposing constraints. Let $D$ be its total length. Define $H(x,y,z)$ as the three-row interpolation matrix which maps $\mathbf q$ to the physical displacement vector. Each row, associated with one component, has the product $N_a F_\tau$ in the column of its active coefficient, and zero in columns for other components. Thus

$$
\mathbf u(x,y,z)=H(x,y,z)\mathbf q.
$$

This matrix is a mathematical explanation, not a required dense matrix in code. The adapter can assemble its contributions directly into the appropriate columns. See the [foundation of the displacement approximation](https://github.com/giovanniboscu/continuous-section-field/blob/main/docs/cuf/readme.md) and the [distributed load assembly helper](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/_load_vector.py).

## 2.2 Concentrated force: scalar to vector

Let $P=(x_p,y_p,z_p)$ be the physical point where the force acts, and let $\mathbf p=(p_x,p_y,p_z)^T$ be its three force components. A **virtual displacement** is an arbitrary infinitesimal test variation of the approximate displacement; use $\delta$ to denote that variation. The force's virtual work is

$$
\delta W_{\mathrm{ext}}=\mathbf p^T\delta\mathbf u(P).
$$

Substitute $\delta\mathbf u(P)=H(P)\delta\mathbf q$:

$$
\delta W_{\mathrm{ext}}=\mathbf p^TH(P)\delta\mathbf q
                     =\delta\mathbf q^T H(P)^T\mathbf p.
$$

The last equality transposes a scalar, which leaves it unchanged. Define $\mathbf f$ as the global algebraic load vector, satisfying $\delta W_{\mathrm{ext}}=\delta\mathbf q^T\mathbf f$. Matching the coefficient of every arbitrary test variation gives

$$
\mathbf f=H(P)^T\mathbf p.
$$

Expanding one entry before assembly gives

$$
f_{n(a)\tau c}\mathrel{+}=N_a(x_p)F_\tau(x_p,y_p,z_p)p_c.
$$

The symbol $\mathrel{+}=$ means add a contribution to an existing entry, rather than replace it. The adapter locates the element containing $x_p$, evaluates both sets of functions, and adds each contribution to the correct global coefficient. A point on a shared longitudinal node must be assigned once, not loaded twice by its adjacent elements.

**Worked scalar example.** Suppose a two-node linear longitudinal element has $N_1=0.25$ and $N_2=0.75$ at the force point; one active transverse term has value $0.4$, and the physical force component is 100 newtons. Its two generalized force contributions are

- $0.25\times0.4\times100=10$;
- $0.75\times0.4\times100=30$.

Their sum is 40, not the physical force of 100: this is one term of an expansion, not a physical force balance over all coefficients. To verify the actual force, apply the load vector to the generalized coefficients representing a unit virtual rigid translation and check its virtual work. Do not blindly sum the entries of a generalized load vector.

See the implemented [concentrated physical force](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_point_load.py).

## 2.3 Distributed force: what measure is being integrated?

A **line load** gives force per unit specified length. A **surface traction** gives force per unit actual surface area. A total force or torque gives a resultant, not an intensity.

Let $\ell$ denote a loaded physical line, $\Gamma$ a loaded surface, $d\ell$ an infinitesimal length and $dA$ an infinitesimal area. Let $\mathbf b_\ell$ be the vector of line-force intensities and $\mathbf t$ the traction vector. Replacing the point work with its integral gives

$$
\mathbf f_{\ell}=\int_\ell H^T\mathbf b_\ell\,d\ell,\qquad
\mathbf f_{\Gamma}=\int_\Gamma H^T\mathbf t\,dA.
$$

When intensity is defined per unit longitudinal coordinate, the first integral instead uses $dx$. A sloping line has a different actual length from its projected longitudinal length. Likewise, a tapered surface may have an actual area greater than its projected area. The choice is part of the physical load law, not a detail to change for convenience.

The I-section provides a concrete contrast:

- [Surface half-wave loading](../../I-Shape_variable_geometry_material/docs/Loads_and_constraints.md#bending-surface-traction): intensity varies sinusoidally in $x$ and is defined per actual surface area. The source evaluates the changing section edge, its width and longitudinal inclination.
- [Torsional half-wave loading](../../I-Shape_variable_geometry_material/docs/Loads_and_constraints.md#torsion-two-line-loads): two opposite force intensities are defined per unit $dx$, not per actual sloping line length.

For a distributed force, numerical integration combines the sectional projection with longitudinal interpolation. Let $g_{\tau c}(x)$ denote the force intensity already projected onto transverse term $\tau$ and direction $c$. In one element extending from $x_e$ to $x_{e+1}$, the contribution is

$$
f_{n(a)\tau c}\mathrel{+}=\int_{x_e}^{x_{e+1}}N_a(x)g_{\tau c}(x)\,dx .
$$

The source [assembly helper](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/_load_vector.py) calls `longitudinal_integrator.integrate_linear` for that scalar field. It then maps catalogue terms to the active unknowns of each node; the same catalogue term need not occupy the same local column at different nodes.

## 2.4 Torque as a distributed physical traction

A **torque** about the longitudinal axis is a moment of force that tends to twist the beam. A prescribed torque on an end face does not by itself uniquely specify the traction distribution over that face. The square benchmark selects one explicit distribution.

Let $A$ denote the loaded end-section area, $(y_c,z_c)$ its geometric centroid (area-weighted mean position), and $r_y=y-y_c$, $r_z=z-z_c$ the relative coordinates. Define the geometrical polar second moment

$$
J_p=\int_A(r_y^2+r_z^2)\,dA .
$$

Let $M_x$ be the prescribed torque about the positive longitudinal axis. The adapter defines transverse tractions

$$
t_y=-\frac{M_x}{J_p}r_z,\qquad
t_z= \frac{M_x}{J_p}r_y,\qquad t_x=0.
$$

Why does this give the desired net torque? First the resultant force in direction $y$ is

$$
\int_A t_y\,dA=-\frac{M_x}{J_p}\int_A r_z\,dA=0,
$$

because the centroid makes the last integral zero. The same reasoning gives zero resultant force in direction $z$. Next the torque about the centroid is

$$
\begin{aligned}
\int_A(r_y t_z-r_z t_y)\,dA
&=\int_A\left(r_y\frac{M_x}{J_p}r_y-r_z\left(-\frac{M_x}{J_p}r_z\right)\right)dA\\
&=\frac{M_x}{J_p}\int_A(r_y^2+r_z^2)\,dA\\
&=\frac{M_x}{J_p}J_p=M_x.
\end{aligned}
$$

This $J_p$ is **not** generally the Saint-Venant torsion constant (the section-dependent measure entering classical uniform-torsion stiffness). It is only the geometrical normalization for the chosen end-face traction. The implemented [end-section torque adapter](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_end_section_torque.py) checks net force and moment numerically; it supports non-overlapping convex quadrilateral domains without cut-outs and uses no material weighting.

## 2.5 Boundary conditions: from displacement to algebra

A **kinematic constraint** is an imposed restriction on admissible displacement. For example, prescribe component $c$ to be a value $\bar u_c$ at a physical point $P$. The numerical equation is obtained by taking the row $h_c(P)$ of the interpolation matrix $H(P)$:

$$
h_c(P)\mathbf q=\bar u_c .
$$

A single equation restricts one linear combination of coefficients; it does not necessarily prescribe one coefficient. Stack all independent constraint rows into matrix $A_c$ with $R$ rows and $D$ columns; $R$ is the number of equations. Stack the prescribed right-hand sides into a column vector $\mathbf b_c$ of length $R$. The complete constraint system is

$$
A_c\mathbf q=\mathbf b_c.
$$

The [constraint object](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/point_bc.py) represents these objects as `matrix`, `rhs` and constraint metadata. A zero value on an entire section is different from zero at one point.

A **full clamp** prevents all three physical displacement components over a section. A **transverse end support** prevents only the two transverse components over an end section and may leave longitudinal motion and sectional warping (nonuniform longitudinal displacement over the section) allowed. A **rigid-body mode** is motion that creates no strain energy. For the I-section supports, a separate mean axial-displacement condition removes the remaining axial rigid translation without clamping the axial motion at either end.

### Two implemented clamp realizations

The C-section [node-dependent full clamp](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/full_clamp_node_dependent.py) sets every active coefficient of all three components to zero at each selected end node. For interpolatory longitudinal bases with independent endpoint transverse functions this imposes the full physical clamp.

The square [physical start-section clamp](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py) instead samples the transverse functions on the first physical section, then extracts independent trace equations. A **trace** is the restriction of a displacement function to a boundary.

For one displacement component, let $B$ be the matrix whose row at each sample point contains the transverse function values at that point. The endpoint coefficient vector is $\mathbf q_0$; zero displacement at the sample points gives $B\mathbf q_0=0$.

The implementation scales each column by its nonzero Euclidean norm (square root of the sum of its squared entries). Let $s_j$ be the scale of column $j$ (one if that column is zero) and $D_s$ the diagonal matrix of those scales. The scaled matrix is $B_s=BD_s^{-1}$, where superscript $-1$ denotes the inverse.

**Singular Value Decomposition (SVD; decomposizione ai valori singolari)** factors $B_s$ as $U\Sigma V^T$: $U,V$ contain orthogonal directions and $\Sigma$ contains nonnegative singular values measuring their contribution. Use $r$ for the numerical rank, the number of singular values above the implemented tolerance. Let $V_r^T$ be the first $r$ rows of $V^T$. Because $B=B_sD_s$, zero trace is equivalent, at the retained numerical rank, to

$$
V_r^TD_s\mathbf q_0=0.
$$

This explains why the source multiplies the retained right-singular-vector entries by the original column scales when constructing the constraint rows. It avoids keeping dependent trace equations. The implementation uses interior sample points of finite, counterclockwise quadrilateral domains without cut-outs. Its sampled rank approximates the full physical trace rank; verify it for the chosen expansion. The current implementation addresses the first longitudinal node using the full basis catalogue and should not be assumed valid for arbitrary node-dependent endpoint catalogues.

## 2.6 Where the adapter enters the solver

Let $K$ be the global stiffness matrix obtained by integrating the elastic response of the physical model with the displacement functions. The unconstrained equilibrium equation is $K\mathbf q=\mathbf f$. With prescribed linear constraints, one formulation introduces a vector $\boldsymbol\lambda$ of Lagrange multipliers, additional unknowns enforcing the constraint equations. Its algebraic system is

$$
\begin{bmatrix}K&A_c^T\\A_c&0\end{bmatrix}
\begin{bmatrix}\mathbf q\\\boldsymbol\lambda\end{bmatrix}
=
\begin{bmatrix}\mathbf f\\\mathbf b_c\end{bmatrix}.
$$

The first block row is $K\mathbf q+A_c^T\boldsymbol\lambda=\mathbf f$; the second is $A_c\mathbf q=\mathbf b_c$. The constraint contribution has a sign convention; the physical reaction consistent with the first row is $-A_c^T\boldsymbol\lambda$ in generalized coordinates.

The solver builds $K$; the problem adapter builds $\mathbf f$ and the constraint system. The solver handles the constrained equations. See the [solver engine](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/solver/engine.py) and [constraint solver](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/solver/augmented_solver.py).

The next guide shows how to request each load/constraint implementation in the input files.
