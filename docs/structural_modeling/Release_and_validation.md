# Software interface and repeatable verification

[Reading guide](README.md) · [Teaching exercise](examples/README.md)

## 1. Software reference and installation

The [continuous-section-field main repository](https://github.com/giovanniboscu/continuous-section-field) is the authoritative reference for the implementation and software interface. The general guide follows the source paths on that repository's main branch. It does not depend on a fixed software release, nor does it require an edit whenever a new release is published.

Install the structural analysis package, named `csfpy`, using the [benchmark installation guide](../Installation.md) and the [main repository's instructions](https://github.com/giovanniboscu/continuous-section-field#installation--setup). Work in a dedicated Python environment (an isolated collection of installed packages) and use that same environment for checking the adapters and running the solver.

An adapter is available for a particular case only when the installed software can resolve its module reference, call its factory function with the selected physical options, and obtain an object exposing the required load and constraint methods. A successful import alone does not establish that the module accepts a given configuration.

## 2. Check any case before solving

A **factory function** constructs a problem object from its configuration. The supplied [factory-check script](examples/tests/check_installed_factories.py) calls the installed case and problem loaders, resolves the selected combined or separate adapter references, calls their factories and checks the resulting solver-facing methods. It also checks that the referenced geometry file exists. It does not assemble or solve the structural equations.

From the benchmark repository root, with the original benchmark files present and the chosen Python environment active:

```bash
cd docs/structural_modeling/examples
python tests/check_installed_factories.py
```

This checks all three teaching configurations: the installed physical adapter pair (`builtin`), the two custom modules (`split`), and the combined custom module (`combined`). The labels identify teaching cases, not software releases.

To check only the custom routes:

```bash
python tests/check_installed_factories.py --route split --route combined
```

The same tool can inspect a different case file. For example, from the same directory:

```bash
python tests/check_installed_factories.py \
  --case ../../../Square-Shape_variable_geometry_material/cases/axial.yaml \
  --case ../../../Square-Shape_variable_geometry_material/cases/torsion_1domain.yaml \
  --case ../../../I-Shape_variable_geometry_material/cases/bending_PC.yaml
```

The first two cases exercise a physical point force and an end-section torque respectively, with the initial physical clamp. The third exercises a combined surface load and support module. Any other case can be supplied using the same `--case` option. All relative arguments are resolved from the working directory. Repeated `--case` options check the cases individually, without assuming they share the same geometry.

A message containing `problem factory OK` means that the software accepted the physical problem declaration and produced the required callable methods. An error identifies the case and the exception raised by the installed software. If an adapter cannot be loaded:

1. Check that the active Python environment contains the intended package.
2. Check the [upstream problem reference](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/problem_configuration.md) and the [source adapter directory](https://github.com/giovanniboscu/continuous-section-field/tree/main/src/csf/cuf/adapters/problem).
3. Confirm the module name, configuration form, parameter names, and whether the reference is resolved from the case or problem file.
4. If the required interface is unavailable in the installation, follow the upstream installation instructions for an installation providing it, then repeat the check. Alternatively, implement the necessary physical law using the [custom adapter tutorial](04_custom_adapters.md) and verify it.
5. Do not replace a module simply because another adapter has a similar name: its loading law or support conditions may be different.

This procedure assesses the software actually being used. There is no need to maintain a list of supported release numbers in the guide.

## 3. Verify the teaching cases numerically

A **degree of freedom** is an independent scalar coefficient of the approximate displacement field before applying the constraints. For the supplied one-domain square teaching case, nine transverse functions, 21 longitudinal interpolation nodes and three displacement components give 9 × 21 × 3 = 567 unknown displacement coefficients. Imposing the 27 independent scalar equations of the initial clamp leads to an augmented system of dimension 594, including the constraint multipliers. These counts derive from the tutorial inputs, not from a software release.

With the same working directory and environment:

```bash
python tests/test_adapters.py
python tests/check_installed_factories.py --route split --route combined
csf-cuf cases/square_axial_split.yaml
csf-cuf cases/square_axial_combined.yaml
python tests/compare_custom_solutions.py
python tests/check_square_trace.py --route split --route combined
```

### 3.1 Inspect and visualize the numerical results

The solver produces a numerical representation of the displacement field.
Post-processing reconstructs displacements, strains and stresses at
physical positions and presents them as numerical values and diagrams.

The following commands are executed from the `examples` directory.

Select the solution to examine:

```bash
route=split
model=../../../Square-Shape_variable_geometry_material/models/geometry.yaml
checkpoint=results/${route}/square_axial_${route}_eq1.cuf.npz
```

The `route` variable identifies the selected adapter configuration.
The `model` variable identifies the physical geometry and materials.
The `checkpoint` variable identifies the saved numerical solution.

#### Read the numerical response

```bash
cat results/${route}/response_eq1.txt
```

The response contains the physical coordinates and the three displacement
components: `ux` along the beam axis, and `uy` and `uz` in the transverse
directions. The displacement values are expressed in metres.

#### Evaluate the solution at a physical point

```bash
python -m csf.cuf.tools.evaluate_compiled_field \
  "$checkpoint" \
  --x 0.1 --y 0 --z 0
```

Here, x is the longitudinal coordinate, and y and z are the transverse
coordinates, expressed in metres. The selected point is the centre of
the free-end section.

The command reconstructs the displacement, its spatial derivatives
and the strain components at that point.

#### Generate longitudinal diagrams

```bash
python -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
  --csf-yaml "$model" \
  --checkpoint "$checkpoint" \
  --points 201 \
  --vertices all \
  --output-dir "results/${route}/plots/longitudinal"
```

The command uses 201 longitudinal positions and follows all the
vertices of the varying cross-section. It generates displacement,
strain and stress diagrams.

Inspect in particular:

- `ux_along_boundary.png`: longitudinal displacement.
- `epsilon_xx_along_boundary.png`: longitudinal normal strain.
- `sigma_xx_along_boundary.png`: longitudinal normal stress.

#### Generate transverse section maps

```bash
python -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
  --csf-yaml "$model" \
  --checkpoint "$checkpoint" \
  --transverse-x 0.05 \
  --transverse-grid 41 \
  --output-dir "results/${route}/plots/midspan"
```

The longitudinal position x = 0.05 metres corresponds to the middle
of the beam. The grid parameter controls the spatial sampling resolution
across the section.

Inspect in particular:

- `ux_transverse.png`: longitudinal displacement distribution.
- `sigma_xx_transverse.png`: longitudinal normal stress distribution.
- `shear_stress_vector_transverse.png`: transverse distribution of
  longitudinal shear stress vectors.

The physical model is required for stress recovery because stresses
depend on both the displacement derivatives and the material properties.

#### Locate and open the figures

```bash
find "results/${route}/plots" -name '*.png'
```

Open the generated images using a graphical image viewer.

Repeat this procedure with `route=combined` and, after solving the
installed-adapter example, with `route=builtin`.

The diagrams allow the reader to examine the physical response of each
configuration rather than relying exclusively on numerical comparison
and verification messages.

### 3.2 Interpret the verification checks

Expected checks:

| Check | Interpretation |
|---|---|
| Eight independent adapter tests pass | The selected indexing, force projection, virtual work, constraint construction and factory operations agree with the analytical test definitions. |
| Both custom cases solve | Each declaration successfully connects the same physical problem and numerical approximation to the solver. |
| Saved numerical arrays agree within the comparison tolerances | The two custom routes provide equivalent operations for this teaching case. The script also reports whether the arrays are exactly identical. |
| Initial-section displacement trace passes | The recovered displacement at each of 121 physical sample points is sufficiently close to zero in all three components, using the teaching script's declared tolerance of 10⁻¹⁰ metres. |

The initial-section check uses an equally spaced grid in the physical square section, including its boundary. It is an independent check of the reconstructed physical displacement, not a general proof for every approximation or geometry.

The relative equilibrium residual measures the remaining imbalance of the solved algebraic equations relative to a numerical reference scale. The algebraic constraint residual measures the difference between the prescribed constraint values and those calculated from the solved coefficients. Examine both in the solver diagnostics, with their scales and tolerances, alongside the reconstructed physical displacements.

The two custom routes use the same local operator implementations; their numerical fields have been verified to agree for the supplied case. Repeat these checks in the installed environment to establish the behavior of your own run rather than treating previously measured values as permanent reference values.

## 4. Compare the installed physical adapter pair

When the factory check for the installed adapter pair succeeds, run:

```bash
python tests/check_installed_factories.py --route builtin
csf-cuf cases/square_axial_builtin.yaml
python tests/check_square_trace.py --route builtin
```

The installed physical clamp constructs independent trace equations from sampled displacement functions, whereas the custom teaching clamp sets the independent first-node coefficients to zero. Compare their admissible physical displacement fields, reactions and solved displacements at common physical positions, not equality of their algebraic constraint matrices. The baseline comparison is a separate verification step; agreement of the two custom routes does not prove equivalence to the physical trace clamp.

## 5. Retain the environment with individual numerical runs

General documentation and the record of an individual run serve different purposes. Keep the guidance linked to the source files; save the actual configuration, numerical settings, output and environment with each run for scientific reproducibility.

For example, the following commands capture the installed Python packages and interpreter information directly from the active environment:

```bash
mkdir -p results
python -m pip freeze > results/environment.txt
python --version > results/python_environment.txt
```

These files are generated locally with the numerical output; they are not static compatibility requirements of the guide. Repeat the commands when generating a new set of results. If using a source installation, retain its source identity with the result as well.

The teaching outputs are separate from the article's benchmark results. The checks do not finish the square article benchmark, demonstrate general accuracy against a published physical reference, or validate every geometry and approximation supported by the software.
