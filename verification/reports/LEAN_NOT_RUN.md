# Verification Status of Lean 4 (`LEAN_NOT_RUN.md`)

**Date:** 2026-11-30  
**Host check:**
- Executed `where.exe lean lake elan` and `Test-Path "$env:USERPROFILE\.elan\bin\lean.exe"`.
- Output: `INFO: Could not find files for the given pattern(s).` and `elan lean NOT found`.

## Policy and Consequence for V13 / Future Manuscript

1. The standalone file `C:\projects\cm\quant\LorentzianQuantization.lean` was authored in an earlier stage (`V10–V12`) **without** running any Lean 4 compiler.
2. In accordance with V13.7, `LorentzianQuantization.lean` is treated strictly as an **unverified experimental draft** and is **excluded** from all certified proofs and claims in V13.
3. All claims asserting Lean 4 formal verification (e.g. `iopjournal-template.tex` lines 174 and 405, plus earlier abstracts/conclusions) must be **removed** from any future publication manuscript unless and until a Lean 4 toolchain (`lean` + `lake`) compiles the file with zero `sorry` / `admit` / custom axioms and its `#print axioms` output is logged.
