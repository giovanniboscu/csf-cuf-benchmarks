# 1. Physical model, physical problem and numerical case

[Return to the reading guide](README.md) · [Next: physical loads and constraints](02_loads_and_constraints.md)

## 1.1 Start from the structure, not the solver

A **physical model** describes what exists: the longitudinal length, the shape of the section, the regions occupied by material, and the elastic properties. A **physical problem** describes what is done to that structure: loads and boundary conditions. A **numerical case** states how to approximate and solve that problem.

The Continuous Section Field (CSF; campo continuo di sezione) supplies the physical model. The Carrera Unified Formulation (CUF; formulazione unificata di Carrera) supplies a mathematical framework for approximating three-dimensional displacement without prescribing a conventional fixed beam theory.

The configuration files use YAML (YAML Ain't Markup Language; Italian: non è un linguaggio di marcatura; a human-readable data format). Indentation identifies a nested group of data, a colon separates a key from its value, and a hyphen introduces a list item. A key such as `model.csf_yaml` means the `csf_yaml` entry located inside the `model` group, not a literal key with a dot.

| File role | Usual directory | What belongs there |
|---|---|---|
| Physical model | `models/` | Section stations, polygon vertices, material and participation laws |
| Physical problem | `problem/` or `problems/` | Model reference, physical load and displacement restrictions, and adapter-specific options |
| Numerical case | `cases/` | Problem reference, numerical approximation, integration, solver settings, result generation; adapter references in the applicable configuration form |
| Independent physical inspection | Model action file, typically `actions.yaml` | Section plots, volume and material/section properties; no structural solution |
| Calculated results | `output/` | Displacements, stresses and solution files, not input data |

For example, the square-section axial case has the existing chain:

```text
Square-Shape_variable_geometry_material/
    cases/axial.yaml
        -> ../problems/axial.yaml
            -> ../models/geometry.yaml
```

The paths are resolved relative to the file which declares them, not relative to the working directory. The [case loader](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/case.py) resolves `problem.yaml`; the [problem loader](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/problem_api.py) resolves `model.csf_yaml`.

## 1.2 Coordinate convention: the same position, two names

Use a right-handed coordinate system for the structural problem. The coordinate $x$ is along the member and the coordinates $y$ and $z$ describe its cross-section. Let $x_0$ and $x_1$ be the physical endpoints of the longitudinal domain and let $L=x_1-x_0$ be its positive length.

The geometry file uses a historical section-station key called `z`. Inside the geometry file, that key and the variable `z` in a longitudinal material law denote the **longitudinal station**; they are not the transverse solver coordinate $z$. The solver bridge presents the longitudinal position as $x$. The stored two coordinates of each polygon vertex are presented to the solver as $(y,z)$.

| Context | Longitudinal coordinate | Transverse coordinates |
|---|---|---|
| Geometry file | `sections.S0.z`, `sections.S1.z`; `z` inside a longitudinal law | Two entries in each vertex |
| Problem adapter and structural solver | `x`, `x0`, `x1` | `y`, `z` |
| Reference article or solid mesh | Check the specific convention | Transform coordinates, vector components and signs consistently |

This distinction is implemented by the [model bridge](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/csf_bridge.py). Do not use the geometry-file variable name to infer the load direction.

## 1.3 The square beam as a first physical model

Open [geometry.yaml](../../Square-Shape_variable_geometry_material/models/geometry.yaml). The two station identifiers `S0` and `S1` label the initial and final sections. The section coordinate pairs below are the actual vertices at the ends. Distances are expressed in metres.

```yaml
CSF:
  sections:
    S0:
      z: 0.0
      polygons:
        startsection:
          weight: 1.0
          vertices:
            - [-0.005, -0.005]
            - [ 0.005, -0.005]
            - [ 0.005,  0.005]
            - [-0.005,  0.005]
    S1:
      z: 0.1
      polygons:
        endsection:
          weight: 1.0
          vertices:
            - [-0.0025, -0.0025]
            - [ 0.0025, -0.0025]
            - [ 0.0025,  0.0025]
            - [-0.0025,  0.0025]
  weight_laws:
    - 'startsection,endsection: 4.8e11 - 4.11e12*z'
  shear_weight_laws:
    - 'startsection,endsection: 2.0e11 - 1.74e12*z'
```

A **polygon** is a closed planar region bounded by straight segments joining successive vertices. These vertices follow counterclockwise order and retain corresponding positions in the two sections. The named region pair identifies the region between the start and end. The longitudinal interpolation supplies its intermediate vertices. The **side length** of the square decreases from 0.010 to 0.005 metres over 0.1 metres.

Let $E(x)$ denote Young's modulus, the elastic stiffness relating normal stress to normal strain in the material law used here. Let $G(x)$ denote shear modulus, the stiffness relating shear stress to engineering shear strain. Both are given in pascals (one newton per square metre). In this example the two laws directly carry the modulus values:

$$
E(x)=4.8\times10^{11}-4.11\times10^{12}x,\qquad
G(x)=2.0\times10^{11}-1.74\times10^{12}x .
$$

At the end, substituting $x=0.1$ gives $E(0.1)=4.8\times10^{11}-4.11\times10^{11}=6.9\times10^{10}$ pascals and $G(0.1)=2.0\times10^{11}-1.74\times10^{11}=2.6\times10^{10}$ pascals. Both remain positive throughout the beam. At each position the material is uniform over the section.

A **constitutive law** relates stress to strain. The square benchmark explicitly adopts an uncoupled two-modulus elastic law (three normal terms using $E$ and three shear terms using $G$); it does not enforce isotropic Poisson coupling. The double-T example, by contrast, uses the `iso(0.3)` shear-weight law convention and the isotropic constitutive carrier. Do not copy one material convention into the other blindly. The [physical model of the tapered I-section](../../I-Shape_variable_geometry_material/models/double_t_TV.yaml) contains distinct longitudinal modulus laws for its web and flanges.

The same outer square and material laws are available with [four domains](../../Square-Shape_variable_geometry_material/models/geometry_4domains.yaml) and [sixteen domains](../../Square-Shape_variable_geometry_material/models/geometry_16domains.yaml). A domain here is a physical sectional polygon and its continuation along the beam. Subdivision can facilitate richer transverse kinematics without implying new material interfaces or changes in the outer shape.

Use the upstream [geometry and material guide](https://github.com/giovanniboscu/continuous-section-field) for the other legal geometry formats, polygon matching and weight-law options. The installed command `csf-actions` can inspect the geometry independently:

```bash
cd Square-Shape_variable_geometry_material
csf-actions models/geometry.yaml models/actions.yaml
```

Study the resulting geometry, section plots and material distribution before attempting a solution. Output destinations are defined by the action file.

## 1.4 Define the physical problem

A **cantilever** is a member fixed at one end and free at the other. The square example applies a concentrated axial force of 100 newtons at the centre of its free section and fixes all three displacement components at the initial section.

A **concentrated force** acts at one physical point. A **clamp** prescribes zero displacement over a section, not just at a single point. The problem file declares the model and the type and parameters of the physical problem; see [axial.yaml](../../Square-Shape_variable_geometry_material/problems/axial.yaml) and [how its two adapters work](03_existing_adapters.md#square-section-independent-components-in-the-problem-file).

## 1.5 Select the approximation and the solution settings

A **basis function** is a prescribed mathematical function multiplied by an unknown coefficient. The transverse basis controls what displacement patterns can be represented within the cross-section. The longitudinal basis controls how the coefficients vary along the member. A **finite element** is an interval of the longitudinal approximation with its own interpolation functions and connected nodes.

The **interpolation order** is a parameter of the chosen family of functions; its exact meaning depends on that family. The **quadrature** is a numerical integral evaluated by a weighted sum at prescribed points. Gauss quadrature is a family of such rules; increasing its order changes the integration accuracy, not the physical geometry or the number of displacement coefficients.

The [square axial case](../../Square-Shape_variable_geometry_material/cases/axial.yaml) specifies, among other settings:

```yaml
case:
  name: axial
problem:
  yaml: ../problems/axial.yaml
cuf:
  basis: lagrangeL9
  order: 2
  basis_options:
    domain_source: csf_polygons
    mapping: isoparametric
    connectivity: shared_points
    boundary_tolerance: 1.0e-10
longitudinal:
  method: finite_element
  basis: lagrange
  order: 20
  gauss_order: 23
  material_polynomial_degree: 1
  elements: 1
section_integration:
  method: fixed_gauss_polygon
  gauss_order: 12
```

The above is an excerpt, not a complete case. The full file also specifies solver and output settings.

- `lagrangeL9` is the nine-node, biquadratic Lagrange section approximation: quadratic variation in each of two section reference directions. `domain_source: csf_polygons` derives the reference domains from the physical polygons. `mapping: isoparametric` maps reference coordinates to the actual changing section. `shared_points` connects corresponding sectional interface nodes. The tolerance controls point matching.
- The one longitudinal element uses degree-20 Lagrange interpolation in this example. Increasing longitudinal degree is distinct from increasing the number of elements. Both changes leave the physical model unchanged.
- `material_polynomial_degree` is information for longitudinal integration; the material law remains in the physical model.
- `section_integration` and `longitudinal.gauss_order` govern different integrations.
- The full case contains disabled settings for Mixed Interpolation of Tensorial Components (MITC; interpolazione mista delle componenti tensoriali), a numerical correction used in particular approximations to address locking (an over-stiff numerical response). The teaching cases preserve these disabled settings; they do not activate or evaluate that correction.
- The solver output adapter is a separate module that turns the computed solution into reports or files. It is not the problem adapter.

See the exact [case configuration reference](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/case_configuration.md). The main repository also explains the [underlying displacement approximation](https://github.com/giovanniboscu/continuous-section-field/blob/main/docs/cuf/readme.md).

## 1.6 Units and reproducibility

The solver receives numbers in a consistent system of units; the input files do not automatically infer or convert units for every adapter. The square and C-section examples use metres, newtons and pascals; the I-section input uses millimetres, newtons and newtons per square millimetre. A newton is a unit of force. In the latter system a newton per square millimetre equals one megapascal.

A point force is in units of force, a line force intensity in force per length, a surface traction in force per area, and a torque in force times length. Thus a value of `1.0` means very different things in the torque and surface adapters.

After adapting a case, retain the input files, the actual run environment and the numerical settings alongside its generated results. See [verification](05_verification.md) before comparing a result with an article or with a solid finite-element model.
