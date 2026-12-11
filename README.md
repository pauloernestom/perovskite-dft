# Perovskite DFT

> **Status: planned / documentation only.** No implementation or validated results are claimed yet.

## Objective

Develop reproducible first-principles workflows for halide perovskites.

## Planned technology stack

Quantum ESPRESSO, ASE, Python.

## Initial scientific case study

Idealized CsPbI3 reference structure and documented pseudopotentials.

## Development roadmap

- [ ] **M1:** Prepare inputs and record pseudopotential provenance.
- [ ] **M2:** converge plane-wave cutoffs and k-point meshes.
- [ ] **M3:** relax geometry.
- [ ] **M4:** calculate bands and DOS.
- [ ] **M5:** assess spin–orbit coupling and functional sensitivity.

## Scientific validation and acceptance criteria

Report convergence thresholds, total energies and computational settings; compare against literature with explicit limitations of exchange-correlation approximations.

## Proposed repository structure

```text
src/          # reusable implementation
notebooks/    # executable examples and explanations
tests/        # numerical and software regression tests
data/         # small synthetic or licensed inputs and provenance
examples/     # reproducible workflows
docs/         # methodology and validation notes
```

## Reproducibility

The first implementation milestone will establish installation instructions, dependency versions, example inputs and test commands. Notebooks will support VS Code/Jupyter. Record units, random seeds where applicable, numerical settings and data provenance. Do not commit credentials, confidential research data or large generated outputs.

## Planned deliverables

A documented runnable workflow, automated tests, a reproducible case study and a versioned release with clearly stated scientific limitations.

## Maintainer

Paulo Ernesto Marchezi, PhD — [scientific computing portfolio](https://github.com/pauloernestom).

See the repository LICENSE for licensing terms.
