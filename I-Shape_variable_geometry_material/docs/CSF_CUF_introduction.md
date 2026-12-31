# From the physical model to a structural analysis

[Benchmark overview](../README.md)

The Continuous Section Field (CSF) describes the physical beam. The Carrera Unified Formulation (CUF) supplies the displacement approximation used to solve the structural problem. The `csf-actions` characterization pages establish the geometry and material properties before any analysis is performed.

This page is a reading guide to the existing CSF-CUF documentation, not a second software manual.

## The three configuration levels

The benchmark uses separate, human-readable configuration files written in YAML (YAML Ain't Markup Language).

| Level | Purpose | Location |
|---|---|---|
| Model | Defines the physical geometry, domains and material properties. | [models/](../models/) |
| Problem | Refers to the model and defines the applied loads and boundary conditions. | [problem/](../problem/) |
| Case | Refers to the problem, selects its adapter, and configures the numerical approximation, integration, solver and output. | [cases/](../cases/) |

For example, the constant-material prismatic bending case has the following chain of references:

```text
cases/bending_PC.yaml                numerical case
    |
    v
problem/bending_PC.yaml              physical loading and supports
    |
    v
models/double_t_PC.yaml               physical geometry and materials
```

The `csf-cuf` command receives the case file, resolves the problem and model, and executes the analysis. The problem adapter connects the physical loads and constraints to the selected displacement approximation. Changing the numerical case does not require changing the physical model or problem.

## Where to learn about CSF-CUF

The following links lead to the documentation maintained in the [Continuous Section Field repository](https://github.com/giovanniboscu/continuous-section-field). Start with the documentation index, then follow the topics relevant to the configuration being investigated.

| Topic | Documentation |
|---|---|
| Software overview and first execution | [CSF-CUF documentation index](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/README.md), [Quickstart](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/quickstart/README.md) |
| Architecture and separation of responsibilities | [Architecture](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/architecture/README.md), [End-to-end workflow](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/architecture/01_end_to_end.md), [Responsibilities](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/architecture/02_responsibilities.md) |
| Physical loads and constraints | [Defining loads and boundary conditions](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/architecture/05_defining_loads_and_boundary_conditions.md), [Problem adapters](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/problem-adapters-reference.md) |
| Configuration file syntax | [Problem configuration](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/problem_configuration.md), [Case configuration](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/case_configuration.md), [Output configuration](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/output_configuration.md) |
| Transverse and longitudinal displacement approximations | [Displacement expansion and coupling](https://github.com/giovanniboscu/continuous-section-field/blob/main/docs/model/csf_cuf_displacement_expansionf_coupling.md), [Longitudinal basis plugins](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/LongitudinalBasisPlugins.md), [Nodal Navier basis](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/expansions/README_navier_nodal.md) |
| Numerical integration and solver settings | [Gauss quadrature](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/CSF_CUF_Gauss_Quadrature_Technical_Guide.md), [Solver equilibration iterations](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/CSF_CUF_solver_equilibration_iterations.md) |
| Coordinate conventions and solution processing | [Coordinate systems](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/coordinate_systems.md), [Post-processing guide](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/CSF-CUF-CLI-Post-processingGuide.md) |
| Continuously varying sections and materials | [Formal variable-section extension](https://github.com/giovanniboscu/continuous-section-field/blob/main/docs/model/csf_cuf_formal_variable_section_extension.md), [Sectional constitutive interface](https://github.com/giovanniboscu/continuous-section-field/blob/main/docs/model/csf_cuf_sectional_constitutive_interface.md) |

## Apply the configuration to this benchmark

The following pages describe the actual problem and case files used in this repository. The physical geometry and material laws are documented separately.

| Configuration | Physical characterization | Structural analysis configuration |
|---|---|---|
| Prismatic Constant (PC) | [Geometry and materials](CSF_actions_PC.md) | [Problem and case files](CSF_CUF_PC.md) |
| Prismatic Variable (PV) | [Geometry and materials](CSF_actions_PV.md) | [Problem and case files](CSF_CUF_PV.md) |
| Tapered Variable (TV) | [Geometry and materials](CSF_actions_TV.md) | [Problem and case files](CSF_CUF_TV.md) |

For installation, see the [shared installation guide](../../docs/Installation.md). For the complete run, output processing, comparisons and validation results, continue to [benchmark reproducibility](CSF_CUF_reproducibility.md).
