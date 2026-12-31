# Source map and verification scope

[Reading guide](README.md)

This teaching guide draws on the following first-party materials. Links to the software source follow its main branch; the tutorial and benchmark inputs are referenced by their paths.

- Main repository: [continuous-section-field](https://github.com/giovanniboscu/continuous-section-field).
- Requested benchmark branch: [docs/i-shape-visual-documentation](https://github.com/giovanniboscu/csf-cuf-benchmarks/tree/docs/i-shape-visual-documentation).
- The supplied archives of `Square-Shape_variable_geometry_material` and `I-Shape_variable_geometry_material` were inspected locally, including model, problem and case inputs. The requested C-section benchmark pages and cited input files were inspected directly in the branch.

The main repository remains the authoritative source of the program and its interface; the present documents teach the application workflow. Software references intentionally follow the main branch and do not select a fixed release or source revision. To reproduce a particular numerical run, retain the environment and numerical settings separately with the generated results; do not pin the general teaching guide to that run.

## Implementation and documentation references

| Topic | Main-repository source |
|---|---|
| Concept and architecture of the continuous physical model and displacement approximation | [Overview](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/readme.md), [mathematical foundations](https://github.com/giovanniboscu/continuous-section-field/blob/main/docs/cuf/readme.md) |
| Case and problem configuration reference | [Case](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/case_configuration.md), [physical problem](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/problem_configuration.md) |
| Input selection and adapter path resolution | [case.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/case.py), [command entry point](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/__main__.py) |
| Adapter contract, independent component loading and composition | [problem_api.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/problem_api.py) |
| Physical section provider | [csf_bridge.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/csf_bridge.py) |
| Algebraic linear constraint object | [point_bc.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/point_bc.py) |
| Distributed load assembly and active-term mapping | [_load_vector.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/_load_vector.py) |
| Square point-force implementation | [physical_point_load.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_point_load.py) |
| Square end-section torque implementation | [physical_end_section_torque.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_end_section_torque.py) |
| Square physical trace clamp | [physical_start_section_clamp.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py) |
| I-section combined surface adapter | [surface_halfwave_transverse_supported.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/surface_halfwave_transverse_supported.py) |
| I-section combined line-pair adapter | [torsion_halfwave_transverse_supported.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/torsion_halfwave_transverse_supported.py) |
| C-section point force and its compatibility view | [double_clamped_point_load.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/double_clamped_point_load.py), [load-side module](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/double_clamped_point_load.py) |
| C-section endpoint clamp | [full_clamp_node_dependent.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/full_clamp_node_dependent.py) |
| Node-dependent displacement approximation and assembly | [nodal_mixed.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/expansions/nodal_mixed.py), [engine.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/solver/engine.py) |

## Scope of verification

The three actual configuration routes, source-level factory and method signatures, physical law/options and component-index conventions were checked against the main-repository code. The scientific inputs for the four examples were not modified.

The supplied custom teaching adapters were separately written and tested on small synthetic numerical layouts. The three complete tutorial cases preserve the square axial model and settings, only changing the adapter declaration and output destination. The two custom routes were solved successfully and their saved numerical fields compared. Agreement with the installed physical-trace baseline must be checked separately. The [software interface and verification guide](Release_and_validation.md) provides commands to repeat the checks in the installed environment, without relying on a particular software release.

The square benchmark is explicitly incomplete. No research result, convergence verdict or new publication claim has been introduced.
