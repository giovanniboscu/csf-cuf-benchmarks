# Installation

This guide describes the software installation shared by the benchmarks in this repository.

## 1. Requirements

- Python 3 and Git.
- A Python virtual environment.
- CSF-CUF, installed from the main branch of the [continuous-section-field repository](https://github.com/giovanniboscu/continuous-section-field).

The benchmark calculations have been performed using Python 3.13 on Linux. Consult the source package metadata for the supported Python versions.

## 2. Clone the benchmark repository

```bash
git clone https://github.com/giovanniboscu/csf-cuf-benchmarks.git
cd csf-cuf-benchmarks
```

All subsequent commands are executed from the root of this repository, unless a benchmark specifies a different working directory.

## 3. Create and activate a virtual environment

On Linux and macOS:

```bash
python3 -m venv venv
source venv/bin/activate
python -m pip install --upgrade pip
```

On Windows (PowerShell):

```powershell
python -m venv venv
.\venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
```

## 4. Install CSF-CUF

Install the current implementation directly from the main branch of the source repository:

```bash
python -m pip install "git+https://github.com/giovanniboscu/continuous-section-field.git@main"
```

This installs the Python package and the dependencies declared by the source project.

## 5. Install benchmark dependencies

```bash
python -m pip install openseespy matplotlib pillow
python -m pip install pypardiso
```

| Package | Purpose |
| --- | --- |
| OpenSeesPy | Three-dimensional finite element reference calculations. |
| PyPardiso | Direct solution of sparse linear systems using Intel MKL PARDISO, where supported and selected by the solver. |
| Matplotlib | Numerical plots and displacement profiles. |
| Pillow | Image processing and WebP figure export. |

PyPardiso and OpenSeesPy availability depends on the operating system, processor architecture and Python version.

## 6. Verify the installation

```bash
csf-cuf --help
python -m pip show csfpy
python -c "import csf.cuf; import openseespy.opensees; import matplotlib; import PIL"
python -c "from pypardiso import spsolve"
```

To record the installed package versions:

```bash
python -m pip freeze
```

The individual benchmark documents describe the numerical settings and, where available, the CSF-CUF source revision used for the reported results.

## 7. Run a benchmark

Return to the [benchmark index](../README.md), select a benchmark and follow its reproducibility instructions.

