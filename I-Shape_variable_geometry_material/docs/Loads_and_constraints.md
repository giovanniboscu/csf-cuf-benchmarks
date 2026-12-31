# I-section beam — distributed loads and transverse end support

[I-section benchmark](../README.md) · [General guide](../../docs/structural_modeling/README.md) · [Existing adapter configuration](../../docs/structural_modeling/03_existing_adapters.md)

The Continuous Section Field (CSF; campo continuo di sezione) provides the physical model; the Carrera Unified Formulation (CUF; formulazione unificata di Carrera) represents displacement. A **combined problem adapter** is a module selected by the numerical case which provides both the load vector and the displacement-constraint equations.

This benchmark progressively varies geometry and material while preserving the physical load and support law. The three model names are:

- **Prismatic Constant (PC):** constant shape and material, [model](../models/double_t_PC.yaml).
- **Prismatic Variable (PV):** constant shape and continuously varying material, [model](../models/double_t_PV.yaml).
- **Tapered Variable (TV):** continuously varying shape and material, [model](../models/double_t_TV.yaml).

A prismatic beam has the same cross-sectional geometry along its length. A tapered beam changes cross-sectional dimensions along its length. Each model retains the same three physical domains: the two flanges (horizontal portions) and the web (connecting portion).

## 1. Coordinates and units

The solver longitudinal coordinate is $x$, transverse coordinates are $y,z$. The interval is from 0 to 1,000 millimetres. Forces use newtons; surface traction uses newtons per square millimetre; line intensity uses newtons per millimetre of longitudinal coordinate. The latter two intensities are different physical quantities.

The visualizations and article may label the axes differently. Inspect the benchmark output convention and transform physical vector directions as well as coordinates when comparing results.

## Bending: surface traction

![Surface half-wave load and end supports](../img/static_bending.webp)

A half-wave is the positive part of one sinusoidal cycle between two successive zeros; the signed amplitude decides the force direction. The load acts in the negative solver $z$ direction on the exterior surface of the bottom flange.

The [constant-material problem](../problem/bending_PC.yaml) contains:

```yaml
model:
  csf_yaml: ../models/double_t_PC.yaml
problem:
  type: surface_halfwave_transverse_supported
  surfaces:
    - polygon_name: bottom_flange
      edge_start_point_id: 0
  amplitude: -1.0
```

The [numerical case](../cases/bending_PC.yaml) selects:

```yaml
problem:
  yaml: ../problem/bending_PC.yaml
  adapter: csf.cuf.adapters.problem.surface_halfwave_transverse_supported
```

This one module supplies both functions. The other models use the same structure with their respective model files: [prismatic variable bending](../problem/bending_PV.yaml) and [tapered variable bending](../problem/bending_TV.yaml).

### Step 1 — identify the physical surface

`polygon_name` is the name of the physical polygon at the start section. `edge_start_point_id` is the zero-based index of the first vertex; the second is the succeeding vertex (wrap to the first at the end of the list). In the constant model `bottom_flange`, edge 0 connects the transverse vertices ((-33.3333,-75)) and ((33.3333,-75)) millimetres. In the tapered model at its final section the same edge lies at transverse $z=-60$ millimetres. Both ends are horizontal (constant $z$ along the edge). The section provider identifies the corresponding domain and returns the actual edge at each longitudinal station.

### Step 2 — define the signed traction law

Let $x_0,x_1$ be the physical endpoints, $A$ the signed peak traction and $t_z(x)$ the traction in direction $z$ per actual surface area. The law is

$$
t_z(x)=A\sin\left(\pi\frac{x-x_0}{x_1-x_0}\right).
$$

Here $\pi$ is the circle constant and $\sin$ is the sine function. With $A=-1$ newton per square millimetre, at $x=x_0$ and $x=x_1$ the force intensity is zero; at the midpoint the sine is one and the traction equals minus one newton per square millimetre.

### Step 3 — use actual surface area

Let $w(x)$ be the physical width of the selected edge and $z_e(x)$ its transverse elevation. Let $s$ be the slope of that elevation along the beam, which is constant for this linearly ruled surface. Here

$$
s=\frac{-60-(-75)}{1000}=0.015
$$

for the tapered bottom face, whereas the prismatic bottom face has $s=0$. The surface measure for this geometry is

$$
dA=\sqrt{1+s^2}\,|dy|\,dx .
$$

The square-root factor accounts for the sloping surface. The same signed traction amplitude remains a force per actual area even when geometry changes. The physical load resultant per unit longitudinal coordinate is $t_z(x)w(x)\sqrt{1+s^2}$; in the prismatic model the slope factor is exactly one.

### Step 4 — project and assemble

The source [surface_halfwave_transverse_supported.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/surface_halfwave_transverse_supported.py) implements the steps with these objects:

| Code object | Responsibility |
|---|---|
| `SurfaceSelector` | Validate the named polygon and starting edge number |
| `HorizontalRuledSurface` | Resolve actual endpoint geometry and longitudinal slope; evaluate each edge |
| `HalfWavePhysicalSurfaceProjector` | Integrate the transverse functions along one actual edge and apply its traction/inclination factor |
| `SumOfSurfaceProjectors` | Add all individually selected edge contributions |
| `_ModeField` | Expose the projected intensity of a single catalogue term as a function of $x$ |
| `SurfaceHalfWaveMultipleEdges` | Assemble the global load vector and transverse-support constraints |

The longitudinal projection uses [the distributed load helper](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/_load_vector.py). The source also exposes the underlying physical surface and traction law to compatible solid-model drivers.

The adapter requires the selected edge to have constant solver $z$ at each endpoint. Different elevations between endpoints are allowed. The `surfaces` list may contain multiple independent edges, all with the same signed amplitude; repeating a selector intentionally adds that load again. Do not select an internal polygon interface if the intended load acts on an exterior face. For arbitrary sloping section edges, a different physical integration law is required.

## Torsion: two line loads

![Opposite half-wave line loads on the I-section](../img/static_torsion.webp)

The [prismatic constant torsion problem](../problem/torsion_PC.yaml) is:

```yaml
model:
  csf_yaml: ../models/double_t_PC.yaml
problem:
  type: torsion_halfwave_transverse_supported
  amplitude: 1.0
```

The [case](../cases/torsion_PC.yaml) declares:

```yaml
problem:
  yaml: ../problem/torsion_PC.yaml
  adapter: csf.cuf.adapters.problem.torsion_halfwave_transverse_supported
```

The other two configurations are [prismatic variable](../problem/torsion_PV.yaml) and [tapered variable](../problem/torsion_TV.yaml).

A pair of equal and opposite vertical force intensities has zero net transverse force but produces a moment when applied at different transverse coordinates. The [torsion adapter](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/torsion_halfwave_transverse_supported.py) selects, at each end section, the leftmost vertex of maximum transverse $z$ and the rightmost vertex of minimum transverse $z$. Its two straight physical trajectories join the corresponding start and end vertices. The same half-wave formula as above is used for intensity, but the specified measure is **per unit longitudinal coordinate** $dx$. One trajectory receives the positive intensity and the other the negative intensity, both in solver $z$.

Let $y_+(x)$ and $y_-(x)$ be the transverse $y$ coordinates of the positive and negative force lines, respectively, and $p(x)$ the positive signed half-wave intensity. The force resultant per longitudinal length is $p(x)-p(x)=0$. The longitudinal moment intensity about the solver origin is

$$
m_x(x)=y_+(x)p(x)-y_-(x)p(x)
      =[y_+(x)-y_-(x)]p(x).
$$

It is nonzero because the lever arm differs. The sign follows the right-handed coordinate convention and the signed amplitude. A changing lever arm can change moment intensity even if the peak line intensity stays the same.

This is not the end-face torque of the square beam. It is a pair of line loads along the full member. The installed module inherits the physical load projection from [torsion_halfwave.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/torsion_halfwave.py) while replacing its support conditions with [transverse_supported_integrated_axial.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/transverse_supported_integrated_axial.py).

## 4. The common support conditions

The two combined modules fix the two transverse displacement components at both longitudinal end sections; the longitudinal component is not clamped there.

Let $u_x,u_y,u_z$ be the physical displacement components. The intended restrictions are

$$
u_y(x_0,y,z)=u_z(x_0,y,z)=0,\qquad
u_y(x_1,y,z)=u_z(x_1,y,z)=0.
$$

Axial rigid translation is removed by a single mean-value condition. Let $L=x_1-x_0$ be the length. The point $(y,z)=(0,0)$ lies on the transverse reference axis. The condition is

$$
\frac{1}{L}\int_{x_0}^{x_1}u_x(x,0,0)\,dx=0.
$$

A gauge is a reference condition removing an otherwise free rigid motion. This gauge is not a restriction that every value of $u_x$ must vanish. The end-section axial deformation and warping (nonuniform axial displacement over the section) remain free, except for the one rigid-translation constraint.

In the surface source, for a uniform catalogue with $M$ active functions at each end, the first two components at two endpoints create $4M$ rows, then one integrated axial row makes $4M+1$. The numerical integrator computes the contribution of the actual basis at the reference point along the beam. Do not reuse this fixed-catalogue constraint implementation for a mixed endpoint layout without checking its indexing assumptions.

## 5. The same problem with different approximations

The main [introduction](CSF_CUF_introduction.md) and the [longitudinal approximation study](PV_longitudinal_basis.md) explain the effect of moving beyond a single nodal trigonometric element. The case selects the expansion order, interpolation, mesh, numerical integration and output adapter. The physical load and support definitions remain unchanged.

| Physical model | Bending case | Torsion case |
|---|---|---|
| Prismatic constant | [case](../cases/bending_PC.yaml) | [case](../cases/torsion_PC.yaml) |
| Prismatic variable | [case](../cases/bending_PV.yaml) | [case](../cases/torsion_PV.yaml) |
| Tapered variable | [case](../cases/bending_TV.yaml) | [case](../cases/torsion_TV.yaml) |

Use the [reproducibility instructions](CSF_CUF_reproducibility.md) to choose the documented refinement cases; these links point to the named baseline files, not a claim that they are the final selected configuration of every model. The uploaded input also contains two top-level copies with paths explicitly intended for the nested longitudinal-case directory; use the nested versions documented in that study rather than interpreting the copies as portable cases.

For more complex loading or support schemes, see [writing a custom adapter](../../docs/structural_modeling/04_custom_adapters.md) and [physical/numerical verification](../../docs/structural_modeling/05_verification.md).
