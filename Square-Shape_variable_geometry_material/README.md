# Murín et al. (2025) - Case 1: clean reproduction workspace

Reference: [Elastostatic analysis of tapered FGM beams with spatially varying material properties](https://doi.org/10.1016/j.jcomc.2025.100592), *Composites Part C: Open Access* 17 (2025), 100592.

This directory is intentionally free of generated results. It contains the physical models, problem adapters, numerical cases, and post-processing scripts used for the four Case 1 loads. It requires the already installed Continuous Section Field / Carrera Unified Formulation (CSF-CUF) software in an activated Python environment. In particular, the installed boundary visualizer must support the fixed longitudinal line options (`--longitudinal-line`, `--line-y`, `--line-z`), as in the previously used version 14.9.0. No solver source is replaced by this package.

## Order of verification

1. Inspect the inputs and environment.
2. Execute [MANUAL_STEPS.md](MANUAL_STEPS.md) sequentially, checking the output of each command.
3. After successful manual verification, test the individual automatic scripts.
4. Test `bash run_all.sh` from a second clean extraction of this archive.
5. Produce the final reproducibility documentation only after verification.

All benchmark-specific Python scripts are under `tools/`. Load and constraint adapters are provided directly by the CSF-CUF library and referenced in the problem configuration files.

The baseline outputs are `output/axial`, `output/bending`, `output/biaxial_bending`, and `output/torsion`. The latter uses sixteen transverse domains but has a stable name independent of the numerical discretization. The earlier torsion models with one and four domains are available as optional separate refinement cases. Each baseline uses one longitudinal finite element of polynomial order 20. Geometry, material laws, load resultants, quadrature and clamp are unchanged.

The shell workflow assumes the specified stable case names and output locations for axial and bending cases. Changing numerical order or longitudinal element count does not require changing the paths. The torsion runner additionally resolves its case, output and geometry paths from the configuration. The torsion post-processing requires the physical corner and side-midpoint sample locations, which are available in the four- and sixteen-domain models.
