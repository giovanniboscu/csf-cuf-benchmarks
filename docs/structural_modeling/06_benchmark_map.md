# 6. Four examples, one general modelling workflow

[Reading guide](README.md) · [Verification](05_verification.md)

The Continuous Section Field (CSF; campo continuo di sezione) represents the physical beam. The Carrera Unified Formulation (CUF; formulazione unificata di Carrera) selects a displacement approximation independently. The following examples demonstrate this separation using different physical problems and different numerical refinements.

This is an instructional progression, not a replacement for the individual benchmark reproducibility procedures or a selection of final research results.

| Example | Physical variation | External action and supports | Adapter declaration | Numerical question |
|---|---|---|---|---|
| [Square](../../Square-Shape_variable_geometry_material/README.md) | Square taper, independent longitudinal elastic modulus laws | Free-end force or distributed end torque; initial clamp | Independent components within the composite problem | How changing loads and section subdivision affects response for the same beam |
| [I-section](../../I-Shape_variable_geometry_material/README.md) | Constant geometry/material, then material variation, then taper with material variation | Surface half-wave traction or opposite line-force pair; transverse supports and an axial gauge | One combined module selected in the case | How changing physical fields and longitudinal interpolation affects the computed response |
| [C-section, central enrichment](../../C-Shape_local_volumetric_enrichment/README.md) | Fixed C-shaped geometry and material | Midspan force; both ends fully clamped | Two modules selected in the case | How to enrich the displacement space in selected physical volumes near a force |
| [C-section, clamp refinement](../../C-Shape_local_volumetric_enrichment_clamps/README.md) | Same physical member and load as previous example | Same point force and both clamps | Same split module pair | How to add transverse and longitudinal resolution near supports without changing the physical problem |

## Start with the problem you want to understand

### A. From a physical geometry to an analysis without adding Python code

Follow [Square-section loads and constraint](../../Square-Shape_variable_geometry_material/docs/Loads_and_constraints.md). Inspect the geometry file, problem file and case file in that order. Change a single force component, then select the corresponding case. For a new geometry verify whether each module's geometry scope still applies. The square study is being completed; the documented cases should not be interpreted as a complete final validation.

### B. Distributed loads following the actual geometry

Follow [I-section loads and constraints](../../I-Shape_variable_geometry_material/docs/Loads_and_constraints.md). Learn the difference between the line-force measure per unit longitudinal distance and traction per actual surface area. The same module can be used with another compatible model without editing its Python implementation. Verify the selected edge, force measure and supported coordinate convention.

### C. Node-dependent approximation and local enrichment

Follow [C-section point force and full clamps](../../C-Shape_local_volumetric_enrichment/docs/Loads_and_constraints.md). The geometry is unchanged. The enriched approximation assigns additional interior sectional functions to selected longitudinal nodes. The load adapter maps each catalogue term to the active unknowns at each node, while the clamp constrains the actual endpoint basis.

Then follow [refinement near clamps](../../C-Shape_local_volumetric_enrichment_clamps/docs/Loads_and_constraints.md). The physical support law remains unchanged while the numerical resolution varies in regions where the boundary restriction generates steep stress gradients. Do not build an artificial local force just because the approximation is enriched near a support.

### D. Reuse an existing adapter or write a new one

Use [the adapter selection guide](03_existing_adapters.md) to check which prescribed forms match your problem. Use the existing components if their physical meaning and restrictions are appropriate. Otherwise follow [custom implementation](04_custom_adapters.md) and [the executable teaching exercise](examples/README.md).

The decisive principle is that a different physical action requires a different physical specification, whereas a different level of approximation requires a different numerical case. Keep the input and comparison evidence that lets a reader tell these changes apart.
