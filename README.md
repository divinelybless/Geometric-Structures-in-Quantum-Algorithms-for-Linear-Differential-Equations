# PHYSSCR-156718 — corrected reproducibility materials (R3)

Classical manufactured one-dimensional Dirichlet–Poisson calculations only. No quantum circuit or speedup is inferred. All inputs and parameter grids are unchanged from R2. Modal coefficients are assigned analytically on the known active support, so floating-point projection residues cannot create artificial nonzero filtered states.

## Run
Verified with Python 3.13.5, NumPy 2.3.5, Matplotlib 3.10.8, Linux x86_64, OPENBLAS_NUM_THREADS=1. Install `requirements.txt`, then run:

```
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python reproduce_revision_figures.py
OPENBLAS_NUM_THREADS=1 python targeted_filter_study.py
```

On Windows, set the environment variable using the shell appropriate to the operating system. The first script calls `poisson_reproduce.py` and `mesh_cutoff_reproduce.py`. All outputs are written beside the scripts. Timing measurements are machine-dependent and will differ on rerun. The manuscript uses the original measured snapshot supplied with the journal submission, not the independently regenerated timing measurements in this repository.

## File mapping
- Figure 1: `poisson_mesh_convergence_R1.pdf`, `poisson_results.csv` (fit 2.021102).
- Figure 2: `hard_cutoff_pareto_R1.pdf`, `hard_cutoff_discarded_weight_R1.pdf`, `hard_cutoff_parameter_study.csv`.
- Figure 3: `mesh_cutoff_fidelity_R1.pdf`, `mesh_first_retained_mode_R1.pdf`, `mesh_cutoff_parameter_study.csv`, `mesh_cutoff_results.csv`. The zero weight in Fmax is an upper-bound convention, not normalized-state fidelity; `output_exists` is false for the zero-output region.
- Figures 4–6: `hard_vs_tikhonov_tradeoff_R1.pdf`, `input_profile_sensitivity_R1.pdf`, `mesh_filter_sensitivity_R1.pdf`, `filter_comparison_parameter_study.csv`.
- Numerical tables: `poisson_results.csv`, `mesh_cutoff_results.csv`, `classical_runtime_memory.csv`. The latter reports combined array storage, not peak process memory.

`filter_comparison_parameter_study.csv` contains all 192 original parameter combinations, of which 20 produce no normalized state. Blank fidelity, angle and observable-bound fields mean undefined, not zero. Retained weight is zero for these rows. The smooth filter's retained hard-cutoff weight field is not applicable and is blank. Conditioning of the retained matrix subspace is still defined when it contains no input-active modes. The existing sample meshes and hard-cutoff parameters reproduce the reported nonzero fidelities and the N=946 threshold.

To build the revised manuscript using regenerated figures, copy the eight `*_R1.pdf` outputs into the manuscript source directory. The journal submission source contains its own figure snapshot. No external data are needed.

## Independently verified R3 archive

The [regenerated-r3 directory](regenerated-r3/) contains all six independently regenerated CSV files, eight PDF figures, the computational environment and SHA-256 checksums. The [successful GitHub Actions run](https://github.com/divinelybless/Geometric-Structures-in-Quantum-Algorithms-for-Linear-Differential-Equations/actions/runs/48151065744) verified all 192 parameter combinations, 20 undefined normalized outputs, the critical mesh size 946, the convergence slope and the selected fidelity values. These files are regenerated outputs, not byte-identical copies of the original journal submission snapshot. Earlier root-level CSVs are historical; use the files in `regenerated-r3/` for R3 reproduction. To verify the archive on Linux, run `cd regenerated-r3 && sha256sum -c SHA256SUMS.txt`.
