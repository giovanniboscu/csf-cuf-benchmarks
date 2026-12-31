# Structural modelling: from a physical beam to a numerical solution

This guide is intended for readers who want to use the benchmark repository as a starting point for their own structural problems, not merely reproduce the published examples.

**Continuous Section Field (CSF; Italian: campo continuo di sezione)** describes the physical cross-section, its geometry and its material properties at any longitudinal position. **Carrera Unified Formulation (CUF; Italian: formulazione unificata di Carrera)** describes the displacement field by transverse expansion functions whose amplitudes vary along the member. The numerical solver combines the two descriptions. The physical geometry, the approximation of displacement, the external loads and the boundary conditions have separate responsibilities.

An **adapter** is a Python module which connects the physical problem to the numerical solver. It converts forces into the algebraic load vector and/or physical displacement constraints into algebraic equations. The adapter does not define the material or decide the numerical approximation.

A **benchmark** is a specified reference problem with a documented comparison or verification procedure. A benchmark is one application of the general modelling procedure; it is not the definition of the software interface.

## Reading path

| Step | Guide | What you will be able to do |
|---|---|---|
| 1 | [Physical model, problem and case](01_model_problem_case.md) | Identify each input file, choose consistent units and distinguish geometry from the approximation |
| 2 | [From physical loads and constraints to equations](02_loads_and_constraints.md) | Understand why physical forces are projected on the displacement functions and how prescribed displacements become equations |
| 3 | [Use existing problem adapters](03_existing_adapters.md) | Choose a combined adapter or separate load and constraint modules; inspect the supported parameters |
| 4 | [Write your own adapters](04_custom_adapters.md) | Implement the actual software interface, understand each code block, and run equivalent tutorial cases |
| 5 | [Verify a problem and its adapter](05_verification.md) | Check force resultants, displacement restrictions, geometry, algebra and convergence |
| 6 | [Apply the concepts to the four article examples](06_benchmark_map.md) | Navigate from each concept to the actual benchmark input files, figures and reproducibility instructions |

The [additional adapter catalogue](Adapter_catalogue.md) lists other ready-made modules, their load parameters and constraint choices. The [software interface and verification guide](Release_and_validation.md) explains how to check the installed adapters and reproduce the teaching tests. See [integration instructions](Integration.md) for installing these pages in the existing benchmark repository. The [source map](Source_map.md) identifies the implementation pages on which this guide is based. The [installation guide](../Installation.md) remains the reference for installing the package and numerical dependencies.

## The four examples

| Example | Why it is useful for learning |
|---|---|
| [Square-section beam](../../Square-Shape_variable_geometry_material/docs/Loads_and_constraints.md) | A tapered cantilever: change the physical force components or use a torque, with the same initial physical clamp. Learn independent modules declared in the problem file. |
| [I-section beam](../../I-Shape_variable_geometry_material/docs/Loads_and_constraints.md) | A distributed surface force and a pair of line loads, with transverse end supports. Learn a combined module and a load that follows the changing geometry. |
| [C-section: enrichment near a force](../../C-Shape_local_volumetric_enrichment/docs/Loads_and_constraints.md) | A concentrated force and two clamps. Learn separate modules selected in the case file and node-dependent displacement functions. |
| [C-section: enrichment near clamps](../../C-Shape_local_volumetric_enrichment_clamps/docs/Loads_and_constraints.md) | The same physical force and clamps, with increased approximation resolution near the supports. Learn why changing the approximation must not change the physical problem. |

The square-section study is still being completed. This guide describes the inspected input configuration and its implementation; it does not certify publication-ready results for that study.

> **Software reference.** This guide follows the [main repository](https://github.com/giovanniboscu/continuous-section-field) rather than a fixed software release. Verify that your installed environment provides the selected adapters and accepts the configuration before running a case. Use the [repeatable software and numerical checks](Release_and_validation.md); no release number is required to select an adapter.

## Two responsibilities, three configuration forms

The solver always receives an object able to supply a load vector and linear constraints. It need not know which module owns either responsibility.

```mermaid
flowchart TD
    M["Physical model: geometry and material"] --> S["Structural solver"]
    C["Numerical case: approximation and integration"] --> S
    P["Physical problem: forces and supports"] --> A["Problem adapter object"]
    A --> F["Algebraic load vector"]
    A --> B["Linear constraint equations"]
    F --> S
    B --> S
    S --> O["Displacements, strains and stresses"]
```

The existing source supports a combined module selected in the case, two modules selected in the case, or a composite problem declaring one independent load and one independent constraint module in the problem file. See [the precise distinction](03_existing_adapters.md#three-supported-configuration-forms). Do not combine parts of these forms into an unsupported fourth syntax.

The reference source stays in [continuous-section-field](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/readme.md). The present guide links to its implementation where each interface is introduced; it is an application-oriented companion, not a second solver reference.

## Optional practical exercise

The [small runnable tutorial](examples/README.md) defines the same intended axial force and physical start clamp for the square beam using an existing adapter pair, a custom adapter pair and one custom combined adapter. The two custom routes have identical tested results; the existing physical trace clamp uses a different numerical construction and should be compared by running the baseline in the same environment. It is intentionally located outside the scientific benchmark cases and keeps its results and solver diagnostics in its own example directory. Read [the code explanation](04_custom_adapters.md) before extending it.
