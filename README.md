# Higher-order threshold quantization of the supercritical Lorentzian well

Source files, mathematical supplement, arbitrary-precision numerical datasets, and plotting/verification scripts for the paper:

> **Higher-order threshold quantization of the supercritical Lorentzian well: logarithmic corrections and parity-dependent coefficients**

## Repository layout

- main.tex, ib-refs.bib, iopjournal.cls — IOP journal manuscript source (ready for Overleaf / pdflatex).
- igures/ — Manuscript figures (potential.tex, igure2.pdf–igure6.pdf).
- supplement/full_mathematical_proof.tex, supplement/full_mathematical_proof.pdf — Complete mathematical supplement.
- supplement/code/ — Symbolic (SymPy) and arbitrary-precision (mpmath) verification and plotting scripts.
- supplement/data/ — Stored eigenvalue, coefficient, convergence, residual, and near-critical datasets (123 unique levels, 101 threshold states across 8 couplings  \in [0.5, 5]$).
- supplement/reproducibility.md — Step-by-step instructions to reproduce symbolic checks, uncertainty budgets, and figures.

## Quick verification

`ash
pip install -r supplement/requirements.txt
cd supplement
python code/recurrence_degree4.py
python code/degree4_matching_symbolic.py
python code/v13_diagnostics.py
python code/v13_plots.py --fig-dir figures
`
