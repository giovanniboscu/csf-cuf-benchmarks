# 4. Write your own problem adapter

[Previous: existing adapters](03_existing_adapters.md) · [Reading guide](README.md) · [Next: verification](05_verification.md)

The purpose of this chapter is to show where physical modelling ends and software implementation begins. Use an existing adapter if it already describes your forces and supports. Write a new module only if the physical law, location, distribution, boundary conditions or supported geometry cannot be represented adequately by existing components.

The Continuous Section Field (CSF; campo continuo di sezione) supplies geometry and material properties. The Carrera Unified Formulation (CUF; formulazione unificata di Carrera) supplies the displacement representation. A custom problem adapter must cooperate with that representation; it must not recalculate the structural stiffness or replace the solver's internal numbering.

## 4.1 The actual interface

An **interface** specifies the inputs, outputs and methods of an object without prescribing its internal algorithm. The source [problem_api.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/problem_api.py) defines the solver-facing protocol: `CUFProblem` (both responsibilities), `CUFLoadProblem` (load), `CUFConstraintProblem` (constraints).

A Python module is a file containing definitions. The loader imports a module and calls its function:

```python
def build_problem(problem_type, options):
    ...
```

The **factory function** creates the problem object; `problem_type` is the declared type string and `options` is a dictionary of the physical parameters supplied by the problem file. The ellipsis here represents implementation to be provided, not a runnable adapter. The supplied tutorial modules below contain complete functions.

### The load method

A combined module or independent load module must return an object with this callable method:

```python
def build_load_vector(
    self, *, section_provider, basis, mesh, dof_layout,
    longitudinal_integrator, x0, x1,
):
    ...
    return load_vector, state
```

In Python, `self` is the instance whose method is being called. The asterisk in the parameter list means the following parameters are passed by name.

| Parameter | Meaning and use |
|---|---|
| `section_provider` | Physical section query object supplied by the solver. Methods used by the inspected adapters include `domain(x, k)`, `number_of_domains(x)`, `longitudinal_domain()` and `inspect_section_entities(x)`. The domain number `k` starts at 1. |
| `basis` | Transverse approximation object. `basis.size` is the catalogue size and `basis.value(tau, y, z, x=x)` evaluates catalogue term `tau` at a physical position. The catalogue index starts at 1. |
| `mesh` | Longitudinal elements and node numbering. Each element supplies `x_start`, `x_end`, `node_ids` and `shape_values(xi)`; the mesh supplies its endpoints and global node count. |
| `dof_layout` | Degree-of-freedom layout (Italian: disposizione dei gradi di libertà): translates a node, local term position and component to the index in the algebraic vector. `total_dofs` is the vector length. |
| `longitudinal_integrator` | Numerical integration service. For a distributed scalar field use `integrate_linear(element=element, load=callable)`; the callable evaluates the intensity at a longitudinal position. |
| `x0`, `x1` | Start and end of the actual physical model in solver coordinates. |

Returns a one-dimensional load vector of length `dof_layout.total_dofs` and a state object representing useful resolved load data. The state is adapter-specific; consider the selected output and solver consumers when designing it. Optional `tracked_points(section_provider, x)` returns named physical transverse observation points for reporting. The tutorial uses the same point-state attributes and observation convention as the existing point force. No general requirement to return nodal loads, stresses or stiffness is imposed.

### The constraint method

A combined adapter or separate constraint adapter must return an object with:

```python
def build_constraints(
    self, *, assembled, mesh, basis, longitudinal_integrator,
):
    ...
```

The `assembled` argument carries the assembled problem including `assembled.dof_layout`; the other arguments describe the numerical representation. A linear constraint system is created from the matrix and right-hand side derived in the [previous mathematical chapter](02_loads_and_constraints.md#25-boundary-conditions-from-displacement-to-algebra):

```python
from csf.cuf.problem.point_bc import LinearConstraintSystem

# matrix: number of constraint rows by total number of unknowns
# rhs: one prescribed value per row
return LinearConstraintSystem(
    matrix=matrix, rhs=rhs, constraints=(None,) * len(rhs)
)
```

See the [real constraint data structure](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/point_bc.py). The constraint method does not receive `section_provider` directly. A constraint requiring geometry in composite mode can implement the optional `bind_section_context(self, *, section_provider, x0, x1)` hook, which the actual compositor invokes before the load-vector step. The [physical start clamp](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py) is a working example of that hook.

### An essential indexing distinction

The common catalogue contains all possible transverse functions. A node may activate only a subset. The layout's `index` accepts a **local one-based position**, not necessarily the catalogue identifier. Given a node with active catalogue terms `(1, 4, 9)`:

| Catalogue term | Local position passed as `tau` |
|---:|---:|
| 1 | 1 |
| 4 | 2 |
| 9 | 3 |

The component indices are zero-based: `x -> 0`, `y -> 1`, `z -> 2`. Global longitudinal node numbers are zero-based. The explicit mapping is used by [the distributed load helper](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/_load_vector.py). Never calculate a global index by assuming a constant number of functions at every node.

## 4.2 Teaching problem: one force, one initial clamp

The teaching model is precisely the square-section axial problem: a beam of length 0.1 metres, with a concentrated force of 100 newtons in positive longitudinal direction at the free-section centroid, with zero displacements over the initial section.

Three separate numerical cases are provided, all using the same physical geometry, material, transverse and longitudinal approximations and numerical settings:

1. Installed point force and sampled physical clamp.
2. Locally implemented point force and locally implemented coefficient clamp, declared in the composite problem.
3. One locally implemented combined module selected in the case file, using the same two local implementations internally.

The second and third cases use identical operations; their numerical solutions were verified to agree in the teaching test. Repeat the [numerical check](Release_and_validation.md) with your installed software. The first uses different constraint rows from the other two; their admissible endpoint displacement spaces should coincide for the one-domain independent nine-node Lagrange basis and an interpolatory longitudinal endpoint. This is a property to **verify**, not an assertion of a completed numerical benchmark.

All complete files are under [examples](examples/README.md). Their output directories differ from the original article cases. The installed baseline requires the upstream physical point-force and start-clamp modules. Check that the selected installation can construct this case, and run the physical comparison separately; equivalence is not assumed.

## 4.3 Implement and explain the concentrated force

Open [point_force.py](examples/adapters/point_force.py). The implementation is a teaching variant of the source [physical_point_load.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_point_load.py). It computes the projected force directly through each node's active catalogue rather than presupposing a particular basis.

### Block 1 - validate physical options and construct the object

At the bottom of the module, `build_problem` checks the type `composite`, the permitted keys, finite numerical values and the interval fraction. `PointForce` stores only the physical inputs:

```python
self.x_fraction = x_fraction
self.y = y
self.z = z
self.components = dict(components)
```

`x_fraction` is a length-independent location in the closed interval from 0 to 1. `y` and `z` are transverse physical coordinates, and `components` maps directions to forces in model units. The example verifies the values but does not autonomously locate the point inside an arbitrary physical polygon. For a new geometry, verify the point belongs to the material at its longitudinal station.

### Block 2 - resolve physical position and find the element

Let $x_p$ denote the longitudinal coordinate of the force and $\alpha$ its fractional position. Given the physical endpoints $x_0,x_1$, the code evaluates

$$
x_p=x_0+\alpha(x_1-x_0).
$$

For this tutorial, $x_0=0$, $x_1=0.1$ metres and $\alpha=1$, hence $x_p=0.1$ metres. The code checks the physical and mesh endpoints agree, then selects the single containing longitudinal element. A small tolerance accounts for floating-point roundoff. At an interior shared node it selects one element, avoiding double application of the force. At the final section it uses the last element.

Let $l,r$ denote the selected element's left and right physical coordinates. The natural coordinate $\xi$ varies between minus one and one. A linear mapping sends $l$ to minus one and $r$ to one:

$$
\xi=-1+2\frac{x_p-l}{r-l}
    =\frac{2x_p-l-r}{r-l}.
$$

That is why the source evaluates the two lines:

```python
xi = (2.0 * x - left - right) / (right - left)
shape = np.asarray(selected.shape_values(xi), dtype=float)
```

Here `np` is the conventional local name for the NumPy numerical-array library; `shape[a]` is the value of the longitudinal interpolation function at the force position for local node `a`. It is not necessarily a weight of positive sign for higher-order interpolation.

### Block 3 - assemble a contribution to the correct unknown

The full projection loop is:

```python
for a, node in enumerate(selected.node_ids):
    if shape[a] == 0.0:
        continue
    for local_term, catalogue_term in enumerate(
        dof_layout.active_terms(node), start=1
    ):
        factor = float(basis.value(catalogue_term, self.y, self.z, x=x))
        # The complete file also rejects nonfinite factor values.
        for component, force in self.components.items():
            column = dof_layout.index(
                node=node, tau=local_term,
                component=component_numbers[component],
            )
            vector[column] += shape[a] * factor * force
```

`enumerate` yields positions and corresponding values in a sequence. `items()` yields key/value pairs of a dictionary. The code initializes `vector` to zeros before accumulating contributions. `column` is the global coefficient index.

Each addition is exactly the product derived in the [virtual-work chapter](02_loads_and_constraints.md#22-concentrated-force-scalar-to-vector): longitudinal function value, transverse function value and the physical component of force. A term inactive at a node is never assembled. The explicit `x=x` in the transverse evaluation is important when the physical section changes along the beam.

### Block 4 - return the load and expose the physical definition

The method returns both the vector and state. A `SimpleNamespace` is a standard Python object allowing attributes such as `state.x`. The tutorial additionally provides `physical_point_loads`, returning a point and a three-component force independently of the numerical basis and mesh, and `tracked_points`, for output sampling. The physical definition is useful when comparing with an independent three-dimensional model. It does not automatically make every external finite-element driver support this custom module.

## 4.4 Implement and explain a simple initial clamp

Open [start_clamp.py](examples/adapters/start_clamp.py). Its contract uses the layout of the assembled system.

The provided code constrains the active coefficients at the first longitudinal node. This is correct for the specified interpolatory endpoint basis with independent transverse traces. For more general bases use the physically sampled trace approach in [the installed clamp](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py), or derive the physical constraint matrix from the actual displacement field.

Let $m_0$ denote the number of transverse functions active at the initial node. There are three components; therefore $3m_0$ scalar constraint equations. If one example node has two active modes, it requires six rows. Let $D$ be the total number of algebraic unknowns. The constraint matrix starts as a zero array with $3m_0$ rows and $D$ columns; the right hand side is zero:

```python
node = 0
active_terms = tuple(layout.active_terms(node))
row_count = 3 * len(active_terms)
matrix = np.zeros((row_count, layout.total_dofs), dtype=float)
rhs = np.zeros(row_count, dtype=float)
```

For each term and each of the three displacement components the code locates the global coefficient and places a single one in its constraint row:

```python
row = 0
for local_term, _ in enumerate(active_terms, start=1):
    for component in (0, 1, 2):
        column = layout.index(
            node=node, tau=local_term, component=component,
        )
        matrix[row, column] = 1.0
        row += 1
```

The underscore is the conventional name for a deliberately unused loop value. The row represents one equation saying that this coefficient is zero. For a two-column example, a row `[0, 1]` multiplied by the coefficient vector returns its second entry; equating it to zero fixes that entry. No interior or free-end coefficient is constrained by this loop.

Finally, the method returns `LinearConstraintSystem`. The full file rejects an empty active set and unsupported locations. It intentionally does not compute geometry or use a load object.

**Limit of this demonstration:** setting every coefficient to zero is not in general the same as constraining the physical displacement trace. For instance, if two functions have identical traces, their coefficients may cancel on the boundary. The installed square clamp samples the trace and extracts its independent directions as explained in [Section 2.5](02_loads_and_constraints.md#25-boundary-conditions-from-displacement-to-algebra). Do not use the teaching clamp for an arbitrary expansion unless the assumptions are established.

## 4.5 Choose how the custom modules are selected

### Independent modules in a composite problem

The supplied [composite problem](examples/problems/square_axial_split.yaml) contains one local Python reference under `load` and a different reference under `constraint`. Both are resolved relative to the problem file. The numerical [case](examples/cases/square_axial_split.yaml) contains only the physical problem reference:

```yaml
problem:
  yaml: ../problems/square_axial_split.yaml
```

The two local factories each receive their own options and type `composite`. They can be used separately from one another.

### One combined module selected in the case

The [combined case](examples/cases/square_axial_combined.yaml) declares:

```yaml
problem:
  yaml: ../problems/square_axial_combined.yaml
  adapter: ../adapters/combined.py
```

The corresponding [problem file](examples/problems/square_axial_combined.yaml) declares type `tutorial_point_force_start_clamp`. This name is defined by the local factory, not registered globally. It groups the force and clamp options in one physical mapping.

Open [combined.py](examples/adapters/combined.py). Instead of duplicating the projection and constraints, it loads the two local modules using the real `load_problem_adapter`, gives each only its own parameters, and calls the real `compose_problem(load, clamp)`. The loader sees one selected module; the returned object offers both methods to the solver. The physical calculation is exactly the same as using separate modules. In a different custom combined adapter these two methods could be implemented directly in one class, as in the actual [I-section surface adapter](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/surface_halfwave_transverse_supported.py).

A Python path passed to the combined module's internal loader is built from `Path(__file__).resolve().parent`, the directory containing the module itself. Thus it does not depend on running Python from a particular working directory.

Form B described in the [previous chapter](03_existing_adapters.md#form-b---two-modules-both-selected-in-the-case-file) also accepts local Python file paths, but passes the **same** problem type/options to both factories. The teaching pair deliberately follows the independent-options Form C. It would be an error merely to move its references to Form B without adapting both factories.

## 4.6 Extending from a point force to another physical law

For a line or surface load, decide the physical measure and retrieve the actual loaded geometry. Evaluate transverse functions at each physical integration point. Construct one scalar longitudinal field for each catalogue term and component. Use the existing [distributed load assembly helper](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/_load_vector.py) as a source-based pattern:

- `fields` contains objects ordered by catalogue index, with a callable `value(x)` returning the corresponding projected intensity.
- Each contribution is integrated against the element functions by the supplied longitudinal integrator.
- The helper scatters the computed element values only to active catalogue positions at each node, using the correct local index.

The [I-section bending adapter](../../I-Shape_variable_geometry_material/docs/Loads_and_constraints.md) is a developed example of surface selection, geometry following and nested integration. The [square torque adapter](../../Square-Shape_variable_geometry_material/docs/Loads_and_constraints.md) is an example of a load on an end face that recovers a desired moment with zero net force. Neither is equivalent to simply applying a scalar moment to an arbitrary coefficient.

See [verification](05_verification.md) and [the tutorial execution instructions](examples/README.md).
