# Perovskite DFT

Version 0.1.0 — ASE / Quantum ESPRESSO input generation and execution helpers for ideal cubic CsPbI3.

**No actual DFT results are included.** Tests use synthetic energies, placeholder UPF files and synthetic parser fixtures. CI does not run Quantum ESPRESSO.

## Install

Python 3.10+; install Quantum ESPRESSO separately (pw.x, bands.x, dos.x).

```bash
python -m pip install -e ".[dev]"
pytest -v
jupyter nbconvert --to notebook --execute --output-dir=/tmp notebooks/*.ipynb
```

## Pseudopotentials

Obtain a consistent, licensed pseudopotential set from a reputable library such as SSSP or PseudoDojo. Record filenames, SHA256 (sha256sum file.UPF), source URL/version and XC functional in a local copy of examples/pseudopotentials.example.json. verify_pseudos checks file hashes and declared functional consistency, not UPF contents or physical suitability. Fully relativistic UPFs are required for SOC; verify this independently. No UPFs are distributed.

## Actual workflow (opt-in)

```python
import json
from perovskite_dft import *
a = cubic_cspbi3()
p = verify_pseudos(a, json.load(open("manifest.json")), "pseudos")
inp = write_pw(a, "outputs/scf.in", p, "pseudos", outdir="outputs/scratch")
# Only after checking inputs and pseudopotentials:
# output = run_qe(inp, launcher=("mpirun","-np","4"))
# print(read_energy(output))
```

Converge ecutwfc and ecutrho independently and k-point mesh using identical geometry and pseudopotentials. The notebook generates illustrative cutoff and mesh series, not recommended settings. Compare energies in meV/atom against a sufficiently converged reference, and check forces/stress and target electronic properties. The convergence helper uses the last point as reference; it does not establish that reference is converged.

Run relax or vc-relax, inspect ionic convergence and forces/stress, then use ASE espresso-out reader to extract the final structure. Regenerate SCF and subsequent inputs with that geometry. Run SCF -> bands -> bands.x and separately SCF -> NSCF -> dos.x, preserving matching prefix and scratch directory within each chain. Use an appropriate band path for the final symmetry; the supplied path is for cubic cells only. Set nbnd based on valence electrons and desired empty states. Fixed occupations assume an insulator; NSCF uses tetrahedra on a uniform mesh. SOC is optional and requires compatible UPFs. No automatic relaxation convergence check or band gap claim is made. run_qe checks process exit and JOB DONE, not ionic convergence.

read_bands reads bands.x filband coordinates and energies (eV); read_dos reads three-column non-spin-polarized DOS. Energy alignment and plotting require a consistent reference from the actual calculation. No band/DOS results are fabricated.

## Notebooks

- 01_convergence.ipynb: cutoff and k-mesh input generation; explicitly synthetic convergence example.
- 02_relaxation_bands_dos.ipynb: dry-run input generation and commented execution sequence.

Select the installed environment in VS Code. Generated inputs and scratch files remain local. The initial lattice (6.3 Å), cutoffs and meshes are illustrative, not validated production settings. No actual QE execution is part of this release's automated checks.

## Roadmap

Actual pseudopotential-backed benchmark, independent cutoff convergence, force/stress validation, SOC comparison, band/DOS plotting with explicit reference, and provenance capture.

Maintainer: Paulo Ernesto Marchezi, PhD. See LICENSE.
