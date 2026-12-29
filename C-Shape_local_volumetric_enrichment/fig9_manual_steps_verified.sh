#!/usr/bin/env bash
# Manual FEM3D reproducibility command list.
# Run each block separately from reproducibility/ in the active environment.
# For the final benchmark alone, use Case 4 (4.1–4.4).
# Full study: Cases 1, 2, 3, 4 and the two direct L2 checks.
# Criteria: relative line L2 <= 0.1% for displacement, <= 1% for stress.
# Measured on Ryzen 7 8745HS / WSL2 / 15 GiB WSL2-visible RAM.
# NX108 and NX118 use 10 mm contour size, S60 6 mm, S50 5 mm.
# No source copies or internal mesh tests.
# The extra coordinate CSV preserves the verified sampling grid.
set -e

mkdir -p output

# CASE 1 - NX108 T5 S100

# 1.1 Generate mesh.
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded108_t5_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.01 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.5125:20 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only

# 1.2 Solve with MUMPS - measured 4 min 46.79 s.
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded108_t5_model.npz \
  output/C_contour_graded108_t5_solution.npz \
  --system Mumps

# 1.3 Extract profiles.
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded108_t5_solution.npz \
  output/C_contour_graded108_t5_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv

# CASE 2 - NX118 T5 S100

# 2.1 Generate mesh.
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded118_t5_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.01 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.49375:5 0.50625:20 0.5125:5 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only

# 2.2 Solve with MUMPS - measured 5 min 20.01 s.
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded118_t5_model.npz \
  output/C_contour_graded118_t5_solution.npz \
  --system Mumps

# 2.3 Extract profiles.
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_solution.npz \
  output/C_contour_graded118_t5_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv

# 2.4 Axial direct L2 - 0.000095%, 0.804043%.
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

# CASE 3 - NX118 T5 S60

# 3.1 Generate mesh.
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded118_t5_s60_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.006 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.49375:5 0.50625:20 0.5125:5 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only

# 3.2 Solve with MUMPS - measured 11 min 03.57 s.
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded118_t5_s60_model.npz \
  output/C_contour_graded118_t5_s60_solution.npz \
  --system Mumps

# 3.3 Extract profiles.
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_s60_solution.npz \
  output/C_contour_graded118_t5_s60_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv

# CASE 4 - NX118 T5 S50 (final)

# 4.1 Generate mesh.
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded118_t5_s50_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.005 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.49375:5 0.50625:20 0.5125:5 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only

# 4.2 Solve with MUMPS - measured 16 min 46.69 s.
/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded118_t5_s50_model.npz \
  output/C_contour_graded118_t5_s50_solution.npz \
  --system Mumps

# 4.3 Extract profiles.
/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_s50_solution.npz \
  output/C_contour_graded118_t5_s50_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv

# 4.4 Compare with ABAQUS.
python fem3d/compare_fig9.py \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_final_fem3d_comparison

# 4.5 Transverse direct L2 - 0.088395%, 0.485764%.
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

# Compare all four meshes with ABAQUS.
python fem3d/compare_fig9.py \
  output/C_contour_graded108_t5_profile.csv \
  output/C_contour_graded118_t5_profile.csv \
  output/C_contour_graded118_t5_s60_profile.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_convergence_comparison
