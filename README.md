# Higher-order threshold quantization of the supercritical Lorentzian well

Source files, mathematical supplement, arbitrary-precision numerical datasets, independent solvers, and symbolic/numerical verification suites for the paper:

> **Higher-order threshold quantization of the supercritical Lorentzian well: logarithmic corrections and parity-dependent coefficients**

## Repository layout

- `main.tex`, `bib-refs.bib`, `iopjournal.cls` — IOP journal manuscript source (ready for Overleaf / `pdflatex`).
- `figures/` — Manuscript figures (`potential.tex`, `figure2.pdf`–`figure6.pdf`).
- `supplement/full_mathematical_proof.tex`, `supplement/full_mathematical_proof.pdf` — Complete mathematical supplement.
- `supplement/code/` — Portable symbolic (`SymPy`) and arbitrary-precision (`mpmath`) verification, diagnostic, and plotting scripts (`recurrence_degree4.py`, `degree4_matching_symbolic.py`, `v13_spectral_verify.py`, `v13_diagnostics.py`, `near_critical_check.py`, `v13_plots.py`, `v10_run.py`).
- `supplement/data/` — Stored eigenvalue, coefficient, convergence, residual, and near-critical datasets (123 unique levels, 101 threshold states across 8 couplings $g \in [0.5, 5]$).
- `supplement/figures/` — Generated vector PDF/SVG figures.
- `supplement/proof_src/` — Intermediate derivation and error-budget source notes.
- `quick_check.py` — One-command non-destructive smoke test running symbolic degree-4 checks, tail-bound certification, and 123-level diagnostics in a temporary directory.
- `verification/validate_saved_data.py` & `saved_data_validation.json` — High-precision (120-digit) audit of all 123 saved levels, resolution flags, and outer boundary derivatives.
- `verification/independent_v3_v5/` — Independent original-ODE solver, phase solver, symbolic audit, and quadrature cutoff-stability benchmarks (`prior_v3_B.csv`, `prior_v5_B.csv`, `quadrature_cutoff_stability.csv`, etc.).
- `verification/v10_v13_scripts/` — Standalone modular V10/V13 quadrature, eigenvalue, archive-comparison, and near-critical audit scripts.
- `verification/v1_v8_logs/` — Historical V1–V8 symbolic and Mellin verification outputs.
- `verification/reports/` — Mathematical audit, numerical validation, notation map, and verification status reports.

## Quick verification

```bash
pip install -r supplement/requirements.txt

# 1. One-command non-destructive smoke test (~10 s)
python quick_check.py

# 2. 120-digit validation of all 123 stored levels and outer-boundary formulas
python verification/validate_saved_data.py

# 3. Single-point quadrature & near-critical live recomputations
python supplement/code/v13_spectral_verify.py --mode verify-quad
python supplement/code/near_critical_check.py --verify-one

# 4. Independent V3/V5 symbolic audit
python verification/independent_v3_v5/independent_symbolic_audit.py

# 5. Regenerate all figures from stored CSVs
python supplement/code/v13_plots.py --fig-dir supplement/figures
```
