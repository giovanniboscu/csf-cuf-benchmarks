# Square-section beam with variable geometry and material

## Reference benchmark

This benchmark reproduces Case 1 of Murín et al. (2025):

[Elastostatic analysis of tapered FGM beams with spatially varying material properties](https://doi.org/10.1016/j.jcomc.2025.100592), *Composites Part C: Open Access*, 17, 100592.

## Physical model

The benchmark considers a tapered square-section cantilever beam with longitudinally varying elastic material properties.

Four loading conditions are investigated:

- Axial tension
- Uniaxial bending
- Biaxial bending
- Torsion

The physical model is defined using the Continuous Section Field (CSF), while the structural response is computed using the Carrera Unified Formulation (CUF).

## Numerical models

The baseline models use one longitudinal finite element of polynomial order 20 and nine-node transverse Lagrange expansions.

Axial tension and bending use one transverse domain. The baseline torsion model uses sixteen transverse domains. Additional torsion configurations with one and four domains are provided for refinement studies.

## Reproducibility

The benchmark requires the Continuous Section Field / Carrera Unified Formulation (CSF-CUF) software installed in an active Python environment.

For step-by-step reproduction, follow [MANUAL_STEPS.md](MANUAL_STEPS.md).

To execute the complete benchmark:

    bash run_all.sh

Individual loading conditions can also be executed separately:

    bash run_axial.sh
    bash run_bending.sh
    bash run_biaxial_bending.sh
    bash run_torsion.sh

All numerical results are generated under output/.

## Repository structure

| Directory | Contents |
|---|---|
| models/ | Physical geometry and material definitions |
| problems/ | Loads and boundary conditions |
| cases/ | Numerical approximation and solver configurations |
| tools/ | Benchmark-specific post-processing and validation scripts |
| docs/ | Detailed numerical comparisons |
| img/ | Benchmark figures |

Load and constraint adapters are provided directly by the CSF-CUF library.

## Numerical validation

- [Axial tension](docs/murin2025_case1_axial_tension.md)
- [Uniaxial bending](docs/murin2025_case1_uniaxial_bending.md)
- [Biaxial bending](docs/murin2025_case1_biaxial_bending.md)
- [Torsion](docs/murin2025_case1_torsion.md)

The manual and automated workflows have been verified to produce identical numerical response reports and validation tables.
