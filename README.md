# KS-Obl

Generalized Jₙ oblateness perturbation theory for the KS hybrid orbit propagator

Copyright (c) 2026 Harishkumar Sellamuthu — MIT License (see `LICENSE`)

## 1. Overview

KS-Obl is an analytical-derivation research project extending Sellamuthu &
Sharma's Kustaanheimo–Stiefel (KS) hybrid orbit propagator theory — fixed at
J₂, J₃, J₄ in the published paper — to a **generalized Jₙ zonal-harmonic
oblateness perturbation** for arbitrary degree n. The work is carried out as
Mathematica notebooks that derive the perturbing potential, the KS
regular-element perturbation coefficients (Qᵢ), and the time-element rate
(dτ/dE), then verify each against the paper's own published, numerically
validated closed forms for n = 2, 3, 4 before generalizing further.

This repo does not currently depend on or feed any other repo under
`GitHub\` at the code level. It is a natural analytical precursor to
`KSROP` (which implements J₂–J₄ oblateness in Fortran today) and to `OREM`
(which consumes KSROP's propagator) — see §10 — but no code has been shared
or wired up yet; this repo is Mathematica-only.

**Status: derivation in progress, with two confirmed-critical bugs blocking
further generalization.** See §8 and `ALGORITHM.md` §9.

## 2. Project Structure

```
KS-Obl/
├── README.md                        — this file
├── ALGORITHM.md                     — problem statement, method, verified
│                                       findings, current status
├── LICENSE                          — MIT license
├── .gitignore                       — credential-safety and build-artifact
│                                       ignores, plus Mathematica backup files
├── 1_Oblateness_Expressions.nb      — potential in Cartesian and KS
│                                       coordinates; Qᵢ (dα/dβ) derivation
├── 2_Oblateness_Verifications.nb    — alternate Qᵢ construction, intended
│                                       as a cross-check (last touched
│                                       2021-07-23, predates the 2026-03-28
│                                       revision to the other two notebooks)
└── 3_Oblateness_Expansions.nb       — KS↔Cartesian trig expansion in the
                                        regular-element ansatz; the only
                                        existing attempt at a general-n
                                        dτ/dE radial term
```

No compiled source, tests, or data directories exist — this is a symbolic
derivation project. See the issue tracker (§8) for the phase-by-phase plan.

## 3. Quick Start

Not applicable in the "clone and run" sense — there is no executable
pipeline. To see the current state of the derivation: open the three `.nb`
files in Mathematica (or Wolfram Engine) in numeric order, read
`ALGORITHM.md` for the problem statement and the two confirmed defects, and
check the issue list in §8 for what's planned next.

## 4. Building / Setup

Not applicable — no build system. Opening the notebooks requires Mathematica
(the files were last saved from Mathematica 10.0 and 13.2; both are forward/
backward compatible for these notebooks) or the free Wolfram Engine with the
Wolfram Notebook front end.

## 5. Running

Evaluate notebook cells top-to-bottom in a single kernel per notebook.
**Caution:** several identifiers (`X`, `U2`) are reused with different
meanings across and within notebooks (see `ALGORITHM.md` §9) — evaluating
cells from more than one notebook in the same kernel session can silently
overwrite a variable with an unrelated value.

## 6. Testing

No automated test suite exists yet. The closest thing to verification
performed so far was a manual computer-algebra cross-check (sympy, outside
this repo) of the notebooks' generalized-n formulas against the source
paper's own published, numerically-validated J₂/J₃ closed forms — it found
the two defects tracked as issues #1 and #2 (§8). Turning that check into a
repeatable, in-repo verification step (rather than a one-off manual pass) is
tracked as issue #7.

## 7. Inputs & Outputs

Not code I/O — these are symbolic derivations. Inputs to each notebook are
physical/orbital constants and symbols: gravitational parameter μ, Earth
equatorial radius R, zonal harmonic coefficients Jₙ, KS position components
(u1, u2, u3, u4), radial distance r, and the KS z-coordinate z = 2(u1u3+u2u4).
Outputs are closed-form symbolic expressions intended to match the
structure of the source paper's Eqs. (2), (3), (6), and (7) — the
perturbing potential, the Qᵢ perturbation coefficients, and the dτ/dE time
element, generalized from fixed n = 2,3,4 to arbitrary n.

## 8. Known Issues / Limitations

- **Two critical, confirmed defects block the Jₙ generalization** — see
  `ALGORITHM.md` §9 for the full derivation and computer-algebra evidence:
  - Issue #1 — the generalized Qᵢ construction (`dalfa[m_]`/`U2` in
    `1_Oblateness_Expressions.nb`) does not reduce to the paper's own
    published, numerically-validated Q_i for n=2 or n=3.
  - Issue #2 — the only existing attempt at a general-n dτ/dE radial term
    (`3_Oblateness_Expansions.nb`) has a malformed `LegendreP` call and is
    missing the equatorial-radius factor R^n.
- **No closed-form (integrated) general-n solution exists yet** — the
  notebooks currently only reach the derivative-level (dτ/dE, dQᵢ) forms,
  not the paper's Eq. (8)/(9)-style integrated τ(E)/Δζᵢ(E) solution.
- **No numerical validation harness** — the source paper validates its
  J₂–J₄ solution against direct numerical integration (bilinear-relation
  check, relative error ~10⁻⁴–10⁻⁷); nothing equivalent exists here yet for
  general n.
- Open GitHub issues (all on `HS-dev`): #1–#2 critical fixes (P1), #3–#4
  core general-n derivation (P1), #5–#7 integration/validation (P2), #8–#11
  notebook cleanup (P3), #12–#13 minor polish (P4).

## 9. Version History

- **2026-07-26** — Repo created. Three existing derivation notebooks
  (originally developed at `E:\Research\1. R&D\KS_Obl`, dated 2021-07 through
  2026-03) brought under version control for the first time. `README.md` and
  `ALGORITHM.md` added per the cross-repo templates. A full verification
  pass (hand derivation + sympy cross-check against the source paper's PDF
  text layer) identified two critical defects in the general-n formulas,
  filed as issues #1–#2; eleven further planning/cleanup issues (#3–#13)
  filed alongside them.

## 10. Dependencies / References

- **Source paper**: Sellamuthu, H., and Sharma, R. K., "Hybrid Orbit
  Propagator for Small Spacecraft Using Kustaanheimo–Stiefel Elements,"
  *Journal of Spacecraft and Rockets*, Vol. 55, No. 5, 2018.
  DOI: [10.2514/1.A34076](https://doi.org/10.2514/1.A34076). The J₂/J₃/J₄
  closed forms this project generalizes, and the numerical-validation
  methodology (bilinear relation check, KSANAL vs. NUM comparison) this
  project intends to extend to general n.
- **Related lineage papers** (same author, same folder of source material):
  Saji, Sellamuthu & Sharma — "On J2 short-term orbit predictions in terms
  of KS elements"; Smibi, Sellamuthu & Sharma — "An Analytical Theory with
  Respect to the Earth's Zonal Harmonic Term J2 in Terms of Eccentric
  Anomaly for Short-Term Orbit Predictions."
- **`KSROP` (sibling repo under `GitHub\`)** — implements J₂–J₄ oblateness
  in production Fortran today (`src/Legendre.F`, `driver_KS.F`). Once the
  general-n derivation here is validated, KSROP is the natural target for
  a generalized-n implementation — no such integration exists yet.
- **`OREM` (sibling repo under `GitHub\`)** — consumes KSROP's propagator
  as a dependency; would inherit a generalized-Jₙ capability indirectly if
  and when KSROP adopts it. No direct connection to this repo today.
