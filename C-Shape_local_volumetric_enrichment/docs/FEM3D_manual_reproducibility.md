# FEM3D C-section benchmark - Manual reproducibility

<p align="center">
  OpenSees FEM3D Reference Model
</p>

<p align="center">
  <img src="../img/opensees3dmodel.webp" width="70%" alt="OpenSees FEM3D mesh">
</p>

<p align="center">
  <em>Three-dimensional OpenSees model with 38,940 H20 solid elements
  and 182,263 nodes, featuring localized longitudinal mesh refinement
  around the midspan.</em>
</p>

## Scope and acceptance criteria

This document reproduces the three-dimensional finite element reference for the C-section benchmark in Figure 9. The final reference can be reproduced independently of the convergence study. All commands are explicit and are intended to be executed individually in the indicated order.

The physical model is defined by the CSF YAML inputs. The FEM3D mesh uses the single-contour representation of the C-shaped cross-section (area 0.00145 m², beam length 1 m), quadratic 20-node hexahedral elements (H20), SI units and OpenSeesPy with the MUMPS solver. The physical problem includes full end clamps and the point load defined in the case/problem YAML. All cases use the same physical data.

The observation line is defined by transverse coordinates y = 0.1 m and z = 0.045 m. The longitudinal coordinate x is in metres; the vertical displacement is in mm, and the axial stress is in MPa. Profile extraction is based on the recovered finite element field, with 401 requested sampling points supplemented by the extraction procedure to represent the field and the additional longitudinal coordinates listed in `reference/sampling/fig9_extra_x_m.csv`. This file retains the original digitized sampling positions only, ensuring the same sampling grid without requiring the published response values during field recovery.

Two independent direct profile refinement checks are prescribed:

| Study | Compared meshes | Displacement relative L2 | Stress relative L2 |
|---|---|---:|---:|
| Longitudinal | NX108 T5 S100 → NX118 T5 S100 | ≤ 0.1% | ≤ 1.0% |
| Transverse | NX118 T5 S60 → NX118 T5 S50 | ≤ 0.1% | ≤ 1.0% |

Here NX is the number of longitudinal intervals, T is the minimum number of divisions per contour interval, and S denotes the maximum contour size in tenths of a millimetre (S100 = 10 mm, S60 = 6 mm, S50 = 5 mm). T5 is held fixed. The checks apply to the Figure 9 line profiles for these two refinement pairs. Comparisons with digitized ABAQUS curves and Table 1 are reported independently of the refinement criteria.

For direct internal comparison, the relative norm is

```math
e(q_a,q_b) = 100\sqrt{\frac{\sum_i \int_{x_i}^{x_{i+1}} (q_a-q_b)^2\,dx}{\sum_i \int_{x_i}^{x_{i+1}} q_b^2\,dx}}.
```

The grid is the union of both profiles' longitudinal coordinates. Within each profile interval, reconstruct the field linearly. For axial stress, use the right limit at the interval start and the left limit at its end. At an interval with endpoint values p and q, the squared integral is exactly Δx(p² + pq + q²)/3. The finer profile is the denominator. This definition integrates the piecewise-linear reconstruction, including distinct one-sided stress values, without extrapolation across discontinuities.

## Computational environment and prerequisites

The measured wall-clock times below refer to the following machine:

| Item | Configuration |
|---|---|
| CPU | AMD Ryzen 7 8745HS |
| Physical cores / logical processors | 8 / 16 |
| WSL2-visible RAM | 15 GiB |
| Swap capacity | 64 GiB |
| Architecture | x86_64 |
| Operating environment | Microsoft WSL2 |
| Linux kernel | 5.15.167.4-microsoft-standard-WSL2 |
| Solver | OpenSeesPy / MUMPS |
| Solver CPU utilization | 100% (approximately one logical processor) |

Use the installed CSF-CUF Python package, NumPy, the project's Python dependencies and an OpenSeesPy distribution supporting H20 and Mumps. GNU time is used for timing, not for the numerical calculations. The physical disk type is not needed for this procedure; WSL2 reports virtual block devices. Record the Python and dependency versions of the installed environment alongside the Git revision when publishing or repeating the benchmark:


```bash
python --version
python -m pip show numpy scipy openseespy openseespylinux
```

All commands below are run from the prepared `reproducibility/` directory, with the Python environment activated. Its required inputs and numerical programs are:

```text
reproducibility/
  cases/LE_h1.yaml
  problem/C12_h1_edge.yaml
  models/C12_h1.yaml
  models/C_single_polygon.yaml
  fem3d/fem_driver.py
  fem3d/opensees_solver.py
  fem3d/h20.py
  fem3d/h8_recovery.py
  fem3d/solve_opensees.py
  fem3d/extract_profile.py
  fem3d/compare_fig9.py
  reference/abaqus/abaqus_w.csv
  reference/abaqus/abaqus_stress.csv
```

No previously calculated mesh, solution or profile is required. Create the output directory:

```bash
mkdir -p output
```
<p align="center">
 OpenSees FEM3D – Midspan Mesh Detail
</p>

<p align="center">
  <img src="../img/opensees3dmodeldetails.webp" width="70%" alt="OpenSees FEM3D midspan mesh detail">
</p>

<p align="center">
  <em>Detailed view of the three-dimensional H20 mesh around the midspan,
  highlighting the localized longitudinal refinement used to capture
  steep stress gradients.</em>
</p>

## Part 1 - Final FEM3D reference (Case 4)

The final reference is NX118 T5 S50, with the graded axial discretization explicitly defined below. Execute only this part to reproduce the final FEM3D benchmark. The measured solver time is **16 min 46.69 s** and profile extraction takes **3.95 s**.

### 4. Final mesh and solution

#### 4.1 Generate the mesh

```bash
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded118_t5_s50_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.005 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.49375:5 0.50625:20 0.5125:5 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only
```

#### 4.2 Solve with MUMPS

```bash
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded118_t5_s50_model.npz \
  output/C_contour_graded118_t5_s50_solution.npz \
  --system Mumps
```

#### 4.3 Extract the profiles

```bash
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_s50_solution.npz \
  output/C_contour_graded118_t5_s50_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv
```

#### 4.4 Compare with ABAQUS

```bash
python fem3d/compare_fig9.py \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_final_fem3d_comparison
```

### Expected final results

| Quantity | Reproduced value |
|---|---:|
| Midspan vertical displacement | -3.430925122 mm |
| Midspan axial stress, left limit | 248.012733144 MPa |
| Midspan axial stress, right limit | 248.012733148 MPa |
| Displacement L2 error vs. digitized ABAQUS | 0.345552% |
| Left and right axial stress L2 errors vs. digitized ABAQUS | 5.542400% |
| Midspan displacement error vs. Table 1 | 0.292789% |
| Midspan left stress error vs. Table 1 | 4.537054% |

The regenerated S50 profile CSV was verified byte-for-byte identical to the original. The comparison uses the digitized ABAQUS curves; the Table 1 reference values are -3.441 mm and 259.8 MPa.

## Part 2 - Mesh convergence study

The four cases are ordered by refinement below. Case 4 is already available from Part 1; reuse it, without a second solve. When starting with convergence rather than the final benchmark, execute Cases 1, 2, 3 and then the Case 4 commands given in Part 1.

| Case | Axial intervals | T | Maximum contour size [mm] |
|---|---:|---:|---:|
| 1 - NX108 T5 S100 | 108 | 5 | 10 |
| 2 - NX118 T5 S100 | 118 | 5 | 10 |
| 3 - NX118 T5 S60 | 118 | 5 | 6 |
| 4 - NX118 T5 S50 (final) | 118 | 5 | 5 |

### 1. NX108 T5 S100

Measured solver time: 4 min 46.79 s. The mesh contains 21,060 H20 elements and 99,386 nodes.

#### 1.1 Generate the mesh

```bash
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded108_t5_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.01 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.5125:20 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only
```

#### 1.2 Solve with MUMPS

```bash
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded108_t5_model.npz \
  output/C_contour_graded108_t5_solution.npz \
  --system Mumps
```

#### 1.3 Extract the profiles

```bash
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded108_t5_solution.npz \
  output/C_contour_graded108_t5_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv
```

### 2. NX118 T5 S100

Measured solver time: 5 min 20.01 s. The mesh contains 23,010 H20 elements and 108,526 nodes.

#### 2.1 Generate the mesh

```bash
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded118_t5_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.01 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.49375:5 0.50625:20 0.5125:5 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only
```

#### 2.2 Solve with MUMPS

```bash
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded118_t5_model.npz \
  output/C_contour_graded118_t5_solution.npz \
  --system Mumps
```

#### 2.3 Extract the profiles

```bash
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_solution.npz \
  output/C_contour_graded118_t5_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv
```

#### 2.4 Direct longitudinal convergence check

```bash
python - <<'PY'
import numpy as np

a = np.loadtxt("output/C_contour_graded108_t5_profile.csv",
               delimiter=",", skiprows=1)

b = np.loadtxt("output/C_contour_graded118_t5_profile.csv",
               delimiter=",", skiprows=1)

for p in (a, b):
    assert p.shape[1] == 4
    assert np.isfinite(p).all()
    assert np.all(np.diff(p[:,0]) > 0)

np.testing.assert_array_equal(a[[0,-1],0], b[[0,-1],0])

x = np.union1d(a[:,0], b[:,0])

def endpoints(p):
    xp = p[:,0]
    i = np.searchsorted(xp, x[:-1], side="right") - 1
    h = xp[i+1] - xp[i]

    t0 = (x[:-1] - xp[i]) / h
    t1 = (x[1:] - xp[i]) / h

    left = p[i][:,[1,3]]
    right = p[i+1][:,[1,2]]

    return (
        left + (right-left)*t0[:,None],
        left + (right-left)*t1[:,None]
    )

def norm2(p,q):
    return np.sum(
        np.diff(x)[:,None]*(p*p+p*q+q*q)/3,
        axis=0
    )

a0,a1 = endpoints(a)
b0,b1 = endpoints(b)

err = 100*np.sqrt(
    norm2(a0-b0,a1-b1)/norm2(b0,b1)
)

print(f"Common grid: {len(x)} points")
print(f"Displacement L2 = {err[0]:.6f}%")
print("PASS" if err[0] <= 0.1 else "FAIL")
print(f"Stress L2 = {err[1]:.6f}%")
print("PASS" if err[1] <= 1.0 else "FAIL")
PY
```
 
Expected output:

```text
Common grid: 1232 points
Displacement L2 = 0.000095%
PASS
Stress L2 = 0.804043%
PASS
```

### 3. NX118 T5 S60

Measured solver time: 11 min 03.57 s.

#### 3.1 Generate the mesh

```bash
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded118_t5_s60_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.006 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.49375:5 0.50625:20 0.5125:5 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only
```

#### 3.2 Solve with MUMPS

```bash
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded118_t5_s60_model.npz \
  output/C_contour_graded118_t5_s60_solution.npz \
  --system Mumps
```

#### 3.3 Extract the profiles

```bash
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_s60_solution.npz \
  output/C_contour_graded118_t5_s60_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv
```

### 4. NX118 T5 S50 - final reference

Use the solution and profile generated in Part 1.

#### 4.5 Direct transverse convergence check

```bash
python - <<'PY'
import numpy as np

a = np.loadtxt("output/C_contour_graded118_t5_s60_profile.csv",
               delimiter=",", skiprows=1)

b = np.loadtxt("output/C_contour_graded118_t5_s50_profile.csv",
               delimiter=",", skiprows=1)

for p in (a, b):
    assert p.shape[1] == 4
    assert np.isfinite(p).all()
    assert np.all(np.diff(p[:,0]) > 0)

np.testing.assert_array_equal(a[[0,-1],0], b[[0,-1],0])

x = np.union1d(a[:,0], b[:,0])

def endpoints(p):
    xp = p[:,0]
    i = np.searchsorted(xp, x[:-1], side="right") - 1
    h = xp[i+1] - xp[i]

    t0 = (x[:-1] - xp[i]) / h
    t1 = (x[1:] - xp[i]) / h

    left = p[i][:,[1,3]]
    right = p[i+1][:,[1,2]]

    return (
        left + (right-left)*t0[:,None],
        left + (right-left)*t1[:,None]
    )

def norm2(p,q):
    return np.sum(
        np.diff(x)[:,None]*(p*p+p*q+q*q)/3,
        axis=0
    )

a0,a1 = endpoints(a)
b0,b1 = endpoints(b)

err = 100*np.sqrt(
    norm2(a0-b0,a1-b1)/norm2(b0,b1)
)

print(f"Common grid: {len(x)} points")
print(f"Displacement L2 = {err[0]:.6f}%")
print("PASS" if err[0] <= 0.1 else "FAIL")
print(f"Stress L2 = {err[1]:.6f}%")
print("PASS" if err[1] <= 1.0 else "FAIL")
PY
```

Expected output:

```text
Common grid: 1220 points
Displacement L2 = 0.088395%
PASS
Stress L2 = 0.485764%
PASS
```

### Comparison of the four meshes with ABAQUS

```bash
python fem3d/compare_fig9.py \
  output/C_contour_graded108_t5_profile.csv \
  output/C_contour_graded118_t5_profile.csv \
  output/C_contour_graded118_t5_s60_profile.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_convergence_comparison
```

Comparison results:

| Mesh | Midspan w [mm] | Midspan axial stress, left [MPa] | ABAQUS w L2 [%] | ABAQUS axial stress L2 [%] |
|---|---:|---:|---:|---:|
| NX108 T5 S100 | -3.415653320 | 253.501442630 | 0.770298 | 5.140229 |
| NX118 T5 S100 | -3.415620244 | 254.261434379 | 0.770315 | 5.085683 |
| NX118 T5 S60 | -3.427934237 | 249.031353993 | 0.431856 | 5.526299 |
| NX118 T5 S50 | -3.430925122 | 248.012733144 | 0.345552 | 5.542400 |

The reference metrics use 199 digitized displacement samples and 504 digitized stress samples for each side. The two stress L2 errors are equal to the displayed precision. Both the full-span and midspan comparison plots are written by the comparison program, along with metrics.csv.

## Measured performance and reproducibility results

| Mesh | Mesh generation [s] | MUMPS solve [s] | Profile extraction [s] | Peak solver RSS [GiB] |
|---|---:|---:|---:|---:|
| NX108 T5 S100 | 4.22 | 286.79 | 2.42 | 6.23 |
| NX118 T5 S100 | 4.32 | 320.01 | 2.61 | 6.81 |
| NX118 T5 S60 | - | 663.57 | 3.40 | 10.82 |
| NX118 T5 S50 | - | 1006.69 | 3.95 | 12.68 |
| Total solver time | | **2277.06 (37 min 57.06 s)** | | |

All solver executions completed with exit status 0 and zero reported swaps.

| Refinement pair | Field | Original L2 [%] | Reproduced L2 [%] | Threshold [%] | Result |
|---|---|---:|---:|---:|---|
| NX108 → NX118 T5 S100 | Displacement | 0.000095 | 0.000095 | 0.1 | PASS |
| NX108 → NX118 T5 S100 | Axial stress | 0.804043 | 0.804043 | 1.0 | PASS |
| NX118 T5 S60 → S50 | Displacement | 0.088395 | 0.088395 | 0.1 | PASS |
| NX118 T5 S60 → S50 | Axial stress | 0.485764 | 0.485764 | 1.0 | PASS |

All four cases were regenerated from the geometric and physical inputs. The two prescribed refinement comparisons reproduce the original results to six decimal places and satisfy their thresholds. The final S50 profile is reproduced byte-for-byte.
