# CLAUDE.md

Cross-repo rules live in `GitHub\CLAUDE.md` — not repeated here, only
what's specific to KS-Obl.

## Project

Research study reproducing/verifying the Qᵢ (oblateness perturbation)
derivation from Sharma (1993) and a 2018 follow-on paper — the derivation
matches Sharma 1993 exactly, and the 2018 paper's own reproduction error
was found and fixed in notebook 1. No compiled code — this is a
notebook + sympy-script research repo, not a propagator.

## Build / Test

No build system — this repo has no `fpm.toml`/`pyproject.toml`. Two ways
to work with it:
- **Mathematica notebooks** (`analysis/*.nb`): open in Mathematica 10.0+
  or free Wolfram Engine + Notebook front end; evaluate cells top-to-
  bottom in a single kernel per notebook.
- **Python verification script**: `py -3 analysis/qi_general_n_investigation.py`
  (requires `pip install sympy`) — a repeatable, self-verifying script
  covering the full issue #1 general-n Qᵢ investigation. This is the
  closest thing to a test suite this repo has.

## Key code

- `analysis/1_Oblateness_Expressions.nb` — original derivation notebook
- `analysis/qi_general_n_investigation.py` — sympy self-verification script

## Always / never

- **Never evaluate cells from more than one notebook in the same kernel
  session.** Identifiers (`X`, `U2`) are reused with different meanings
  across and within notebooks (see `ALGORITHM.md` §9) — cross-notebook
  evaluation can silently overwrite a variable with an unrelated value.
- `U2` in `1_Oblateness_Expressions.nb` was renamed to `U2old` after the
  issue #1 fix (it was the buggy Legendre-recurrence construction) — a
  *different*, unrelated `U2` still exists further down in the same
  notebook (the "DTau Terms" variation-of-parameters section) and is not
  affected by the rename. Don't confuse the two.
