# Integrate the documentation into the benchmark repository

[Reading guide](README.md)

This directory is an **additive documentation overlay** for the branch `docs/i-shape-visual-documentation` of the benchmark repository. It includes a new general guide and a new `docs/Loads_and_constraints.md` page inside each of the four example directories. It does not replace existing root or benchmark readmes, source physics files, numerical cases, results or plots.

## Suggested repository integration

With the benchmark repository already cloned, check the working tree before extracting the archive. From the parent of the existing `csf-cuf-benchmarks` directory, inspect the archive and extract without overwriting existing files:

```bash
unzip -l /path/to/csf-cuf-benchmarks_documentation.zip
unzip -n /path/to/csf-cuf-benchmarks_documentation.zip
cd csf-cuf-benchmarks
git status --short
```

The archive is rooted at `csf-cuf-benchmarks/`. If your local checkout has another directory name, extract the archive to a temporary directory, then copy its contents into the intended checkout. The `-n` option prevents overwriting an existing file; investigate any pre-existing file that it skips.

The new general entry page is [docs/structural_modeling/README.md](README.md). Add this small Markdown link at the appropriate place in the **existing root README**, if desired:

```markdown
## Structural modelling guide

[From physical geometry and materials to loads, constraints, numerical cases and custom adapters](docs/structural_modeling/README.md)
```

Add the following link in the existing README of **each** of the four benchmark directories:

```markdown
[Loads, boundary conditions and adapter implementation](docs/Loads_and_constraints.md)
```

The present overlay intentionally does not rewrite those existing files, preserving any changes in progress. The new benchmark pages link back to the general guide and their existing model, problem, case and reproducibility inputs. The general guide assumes those original benchmark files are present.

The [software interface and verification guide](Release_and_validation.md) supplies repeatable installation and adapter checks without fixed software release references. The square benchmark is still under development. The optional [teaching cases](examples/README.md) are deliberately outside the article's production directories and must not be interpreted as selected article results.
