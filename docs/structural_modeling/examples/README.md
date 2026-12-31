# Teaching exercise: three adapter routes for the same square beam

[Return to the custom-adapter explanation](../04_custom_adapters.md)

The source project defines the **Continuous Section Field (CSF; campo continuo di sezione)** for physical geometry and material, and the **Carrera Unified Formulation (CUF; formulazione unificata di Carrera)** for displacement approximation. This exercise uses the existing square axial model rather than introducing a different geometry.

The input files use YAML (YAML Ain't Markup Language; Italian: non è un linguaggio di marcatura; a readable configuration format). The cases in this directory are **teaching examples**, not selected production cases of the article. Install the package with the repository's [installation guide](../../Installation.md). Check the required adapter interfaces in your installed software before solving; see [software interface and verification](../Release_and_validation.md). The installed-adapter baseline depends on the physical point-force and start-clamp modules; the custom implementations are supplied here.

## Files and responsibilities

| Files | Role |
|---|---|
| [cases/square_axial_builtin.yaml](cases/square_axial_builtin.yaml) and [problems/square_axial_builtin.yaml](problems/square_axial_builtin.yaml) | Installed load and physical trace clamp; numerical baseline |
| [cases/square_axial_split.yaml](cases/square_axial_split.yaml) and [problems/square_axial_split.yaml](problems/square_axial_split.yaml) | Two independently implemented local modules, declared inside the physical problem |
| [cases/square_axial_combined.yaml](cases/square_axial_combined.yaml) and [problems/square_axial_combined.yaml](problems/square_axial_combined.yaml) | One locally selected combined module declared inside the numerical case |
| [point_force.py](adapters/point_force.py) | Physical point force projected on active transverse and longitudinal functions |
| [start_clamp.py](adapters/start_clamp.py) | Coefficient-based initial clamp, restricted to the known independent interpolatory endpoint approximation |
| [combined.py](adapters/combined.py) | Loads the two local components and composes them into one object |
| [test_adapters.py](tests/test_adapters.py) | Focused algebraic tests; no structural solver required |
| [compare_custom_solutions.py](tests/compare_custom_solutions.py) | Compares saved arrays from the two locally implemented routes |
| [check_square_trace.py](tests/check_square_trace.py) | Samples the reconstructed physical initial-section displacement |
| [check_installed_factories.py](tests/check_installed_factories.py) | Verifies the real installed loader can construct the three problem objects |

All three cases reference the original [one-domain geometry](../../../Square-Shape_variable_geometry_material/models/geometry.yaml). Their approximation settings were taken from the square axial input without modification, except the case names, problem references, and separate output destinations. The installed baseline uses the sampled physical trace clamp; the teaching clamp sets the independent first-node coefficients to zero. Do not generalize this equivalence to an arbitrary transverse basis.

## 1. Run the independent teaching tests

From the repository root, with NumPy installed:

```bash
cd docs/structural_modeling/examples
python tests/test_adapters.py
```

Expected: eight tests report `OK`. The synthetic objects check index mapping and virtual work in the force projection, zero constraint rows, factory equivalence and validation. They are not a physical solution.

## 2. Check the installed factory interfaces

From the same directory, with the structural package installed:

```bash
python tests/check_installed_factories.py --route split --route combined
```

This calls the actual installed case/problem loaders and adapter factories. It checks the shared physical model and callable methods for the two custom routes. Also run `python tests/check_installed_factories.py --route builtin` to check the installed adapter pair, or omit the route options to check all three. The script reports any unavailable modules or rejected configurations. This does not assemble or solve the system. The same script accepts one or more `--case` paths to check other configurations.

## 3. Run each complete case separately

Keep the Python environment active, and remain in this directory.

```bash
csf-cuf cases/square_axial_split.yaml
csf-cuf cases/square_axial_combined.yaml
```

Run the installed-adapter baseline separately after its factory check succeeds:

```bash
csf-cuf cases/square_axial_builtin.yaml
```

All cases select the same output adapter and separate directories beneath `results/`: `builtin`, `split`, and `combined`. The solver may also write its own diagnostics under `diagnostics/` in the current example working directory; a later run can replace these intermediate diagnostics. The original square benchmark outputs are not overwritten.

Before comparing the results, follow the
[post-processing and visualization procedure](../Release_and_validation.md#31-inspect-and-visualize-the-numerical-results)
to generate and inspect the displacement, strain and stress diagrams.

## 4. Compare the results

A comparison script checks every numeric array of the two custom compressed NumPy solution archives (file extension `.npz`):

```bash
python tests/compare_custom_solutions.py
python tests/check_square_trace.py --route split --route combined
```

Check the solver diagnostics, the actual load (one 100-newton force along positive solver $x$), zero physical displacement at the initial section, and the displacement and stress recovered at common physical positions. Compare the split and combined teaching cases, which use the same local operator implementation. Then compare both to the installed baseline; allow small numerical differences from different constraint equations and solution conditioning.

For the nine independent transverse functions, the initial section has 27 scalar constrained coefficients. If the sample-based baseline reports a different trace rank, stop and investigate rather than assuming equivalence.

Do not copy the teaching clamp to a non-interpolatory longitudinal basis or a redundant transverse trace basis without deriving and testing the physical constraint equations.

## 5. Edit one physical parameter deliberately

To extend the exercise, change the force direction in **all three problem files** from `components: {x: 100.0}` to `components: {y: 100.0}`, retaining the same support and approximation. You have changed the physical problem from axial tension to transverse bending. Alternatively, keep the force and change the numerical longitudinal order in all three case files: you have changed the approximation, not the physical problem. Compare the two kinds of modification.
