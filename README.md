# KS-Obl

Generalized Jₙ oblateness perturbation theory for the KS hybrid orbit propagator

Copyright (c) 2014–2026 Harishkumar Sellamuthu, released under the MIT License

## 1. Overview

KS-Obl extends the analytical oblateness theory behind Sellamuthu & Sharma's
Kustaanheimo–Stiefel (KS) hybrid orbit propagator, which the published paper
gives only for J₂, J₃ and J₄, to a zonal harmonic Jₙ of any degree n. It is a
derivation repo, not a propagator. Mathematica notebooks derive the
perturbing potential, the KS regular-element perturbation terms Qᵢ and the
time-element rate dτ/dE. Python scripts (sympy, scipy) check each result
against independent ground truth.

Where it stands:

- **Derivative level: done for any n.** Qᵢ(n) matches Sharma (1993) exactly
  at n = 3, 4 and the FORTRAN code's J₂ term up to a constant factor; the
  dτ/dE(n) coefficient matches Sharma 1993 and the thesis exactly (zero
  symbolic residual, in sympy and in the Mathematica kernel). A numerical
  harness confirms both against the raw regularized equations of motion to
  better than 1e-11 for n = 2 to 6.
- **Integrated closed form ([#5](https://github.com/hari251086/KS-Obl/issues/5)):
  in progress.** τ(E, n), the analogue of the paper's Eq. (8), is derived
  for any n in a work-in-progress script. It matches Eq. (8) exactly at
  n = 2 and 3, but the script's n = 4 check fails and its remaining checks
  have never run (§8). Δζᵢ(E, n), the analogue of Eq. (9), is not started.
- **Errata found in the published sources** (full record in
  `ALGORITHM.md` §9): the 2018 paper's n = 3 and n = 4 closed forms for Qᵢ
  are wrong, and the error carried into the thesis (Ch. 3) and the working
  FORTRAN code; its Eq. (2) coefficient (n+1) should be (n−1); its Eq. (3)
  for dβᵢ/dE is missing a minus sign.

No other repo under `GitHub\` uses this one, and it uses none of them. KSROP
propagates numerically with the full geopotential; an analytical general-n
theory from here could later give it a fast closed-form mode or an
independent check (§10).

## 2. Project Structure

```
KS-Obl/
├── README.md                              this file
├── ALGORITHM.md                           problem statement, method, findings, limitations
├── LICENSE                                MIT
├── .gitignore                             credential, build-artifact and Mathematica backup ignores
├── 1_Oblateness_Expressions.nb            potential in Cartesian and KS coordinates; general-n Qᵢ
│                                          (Vn, DVu1n, Vnrz, Q1n); ksToRZ and zrAssumptions helpers
├── 2_Oblateness_Verifications.nb          regression harness: Q1n[n] against ground truth, n = 2, 3, 4
├── 3_Oblateness_Expansions.nb             KS↔Cartesian trig expansion of the regular-element ansatz;
│                                          general-n dτ/dE radial term
├── scratch_lunar_tesseral_harmonics.nb    lunar tesseral potential, split out of notebook 1 (#11);
│                                          a separate problem, not part of the Jₙ work
└── analysis/
    ├── qi_general_n_investigation.py      Qᵢ(n) derivation record and check against Sharma 1993 (#1, #3)
    ├── dtau_general_n_investigation.py    dτ/dE(n) coefficient derivation and check (#4)
    ├── num_harness_general_n.py           RK4 harness: Qᵢ(n), dτ/dE(n) against the raw ODE, n = 2–6 (#6)
    └── tau_zeta_general_n_investigation.py  integrated τ(E, n) for any n (#5, work in progress;
                                             currently stops at its n = 4 check, §8)
```

There is no compiled source and no data directory.

## 3. Quick Start

1. Install the Python packages: `py -3 -m pip install sympy scipy`.
2. From the repo root, run the first check:
   `py -3 analysis/qi_general_n_investigation.py`. It prints each
   comparison and stops with an assertion error if any of them fails.
3. Run the other three scripts the same way (§6 lists what each checks and
   how long it takes). The τ(E, n) script currently stops with an error at
   its n = 4 check (§8).
4. To read the derivations, open the three numbered notebooks in Mathematica
   and evaluate each one top to bottom in its own kernel (§5).
5. For the method and the full findings, read `ALGORITHM.md`.

## 4. Building / Setup

There is nothing to build.

- **Python**: verified on 2026-12-05 with Python 3.13.6, sympy 1.14.0 and
  scipy 1.18.0. Only `num_harness_general_n.py` needs scipy.
- **Mathematica**: the notebooks were last saved from Mathematica 10.0 and
  13.2, and were verified with the 10.0 kernel. The free Wolfram Engine with
  a notebook front end also opens them.
- **Headless evaluation** (no front end): `NotebookEvaluate` needs a running
  front end and fails with `FrontEndObject::notavail`. Instead, load the
  notebook with `Get["file.nb"]` (a `.nb` file is valid Wolfram Language, so
  this also checks a hand-edited file's syntax), take an `"Input"` cell's
  `BoxData`, and run
  `ReleaseHold[ToExpression[boxes, StandardForm, HoldComplete]]`, which
  evaluates it as Shift+Enter would. Evaluate only the cells under test: a
  whole notebook can take minutes or time out once cells build large
  expressions. `StringStartsQ` does not exist in 10.0; use
  `StringMatchQ[str, prefix ~~ ___]`.

## 5. Running

**Notebooks.** Evaluate each notebook top to bottom in a kernel of its own.
Never evaluate cells from two notebooks in one kernel session: names such as
`Q1n`, `Vn`, `ksToRZ` and `zrAssumptions` are defined separately in each
notebook, and mixing them can silently overwrite one with another.

Some superseded constructions are kept, disconnected, as a record of the bugs
found; their names make that explicit:

| Name | Notebook | What it is |
|---|---|---|
| `U2old` | 1 | the original, incorrect general-n Qᵢ construction (#1) |
| `Uexp1`…`Uexp4` | 1 | ansatz-reconstruction scratch block (renamed in #10) |
| `dalfa_old[m_]` | 2 | the notebook's original, incorrect Qᵢ attempt (#7) |
| `J2CoeffKS` | 3 | the J₂ potential coefficient, formerly a reused `X` (#10) |

**Scripts.** Each script in `analysis/` runs standalone from the repo root,
prints its checks to the console and writes no files. See §6.

## 6. Testing

The four scripts in `analysis/` are the test suite. Each one asserts its own
checks and exits with an error on the first failure. Results from running all
four on 2026-12-05 (3 of 4 pass):

| Script | What it checks | Result | Time |
|---|---|---|---|
| `qi_general_n_investigation.py` | general-n Qᵢ against Sharma 1993 Eqs. (11)–(12) at n = 3, 4 and the FORTRAN code at n = 2; `Qi(n)` built at n = 5 | **pass**: zero residual at n = 3, 4; constant ratio 1/4 (same shape) at n = 2 | 3 s |
| `dtau_general_n_investigation.py` | the identity (u, ∂Vₙ/∂u) = −2(n+1)Vₙ at n = 2–5; the dτ/dE coefficient (n−1) from Sharma 1993 and from the thesis Eq. (2.56) | **pass**: all zero residual | 2 s |
| `num_harness_general_n.py` | Qᵢ(n), dτ/dE(n) system against the raw regularized ODE, n = 2–6 | **pass**: max relative error 6.0e-12 (position), 3.1e-12 (time) | 9 s |
| `tau_zeta_general_n_investigation.py` | Λ integrals; z/r and r identities; A-coefficient arrays against the paper's at depth 2–4; τ(E, n) against Eq. (8) at n = 2, 3, 4; τ differentiated back to dτ/dE(n) at n = 2–6 | **fail**: everything passes up to τ at n = 2, 3 (zero residual); the n = 4 check raises `TypeError`, so the last check never runs (§8) | 53 s |

`2_Oblateness_Verifications.nb` is the same Qᵢ check inside Mathematica: it
rebuilds `Q1n[n]` and expects a zero residual against ground truth at
n = 2, 3, 4. It was not re-run for this update.

## 7. Inputs & Outputs

There is no file input or output; everything is symbolic.

- **Inputs** (symbols in the notebooks and scripts): gravitational parameter
  μ, Earth equatorial radius R, zonal coefficients Jₙ, KS coordinates
  u1…u4, radial distance r, the KS z-coordinate z = 2(u1u3 + u2u4), and the
  eccentric-anomaly-like independent variable E.
- **Outputs**: closed-form expressions with the structure of the paper's
  Eqs. (2), (3), (6) and (7) (perturbing potential, Qᵢ, dτ/dE) and, for #5,
  Eq. (8) (τ(E)), generalized from n = 2, 3, 4 to any n. The scripts print
  residuals and pass/fail lines to the console.

## 8. Known Issues / Limitations

- **[#5](https://github.com/hari251086/KS-Obl/issues/5) (open, P2): the
  integrated solution is unfinished.** Δζᵢ(E, n) is not started, so there
  is no general-n propagation formula yet. τ(E, n) is derived, but its
  script (`analysis/tau_zeta_general_n_investigation.py`, committed as work
  in progress on 2026-08-31) does not run to the end. Its n = 4 comparison
  with Eq. (8) evaluates the difference at one numeric point, but gives
  values only for e, σ, E, a and R. The A coefficients also depend on ξ and
  η, so the result is not a number and the conversion raises `TypeError`.
  The final check, τ differentiated back to dτ/dE(n) at n = 2–6, never
  runs, and its own variable list leaves out ξ and η too. τ(E, n) is
  therefore confirmed only at n = 2 and 3.
- **Nothing published to check against beyond J₄.** Sharma never published
  past J₄, so n ≥ 5 results can be validated only numerically: the RK4
  harness does this for Qᵢ and dτ/dE, and differentiating τ back to dτ/dE
  is meant to do it for τ. Δζᵢ(E, n) will be in the same position.
- **The published sources disagree with each other.** Where the 2018 journal
  paper differs from Sharma 1993 or the thesis, the latter two are right (§1
  and `ALGORITHM.md` §9).
- **`ALGORITHM.md` still describes #5 as scoped but not attempted.** It
  predates the τ(E, n) script.
- **Notebooks are slow to evaluate headless as a whole** (§4); evaluate the
  cells under test.
- `scratch_lunar_tesseral_harmonics.nb` is unrelated work kept for the
  record and is not maintained with the rest.

## 9. Version History

- **2026-12-05**: README restructured to the standard template. Known issues
  and version history separated, the τ(E, n) script documented, and the
  KSROP relationship corrected (§10). All four scripts re-run (§6): three
  pass; the τ(E, n) script fails at its n = 4 check (§8).
- **2026-11-02**: Copyright line added.
- **2026-09-26**: Local machine paths removed from docs and comments.
- **2026-08-31**: #5 progress. New
  `analysis/tau_zeta_general_n_investigation.py` derives τ(E, n) for any n.
  It implements the paper's Λ integrals and shows that the paper's whole
  A/B/C/D/F coefficient system is one recursive operator applied repeatedly.
  It reproduces the paper's A arrays exactly and Eq. (8) exactly at n = 2, 3;
  committed as work in progress, with the n = 4 and n = 2–6 checks not
  working (§8). Δζᵢ(E, n) not started.
- **2026-08-27**: Issues #1 and #2 confirmed in the Mathematica 10.0 kernel,
  run headless. This exposed and fixed a substitution gap in
  `DVu1n[n_]`/`Vnrz[n_]`: for integer n, `LegendreP` expanded before
  `ksToRZ` could match, so a plain `Simplify` showed a large non-zero
  residual, although the result was mathematically right.
- **2026-08-27**: Notebook cleanup, #8 to #13: duplicate computations
  removed, an oversized `TrigExpand` replaced with `TrigReduce`, the
  `ksToRZ` helper extracted and the `X`/`U2` name collisions resolved, the
  lunar tesseral block split into its own file, `g` renamed to
  `\[CapitalEpsilon]`, and
  `PowerExpand` calls wrapped in explicit assumptions.
- **2026-08-27**: #7. `2_Oblateness_Verifications.nb` turned from a second,
  separately buggy Qᵢ attempt into a regression harness.
- **2026-08-27**: #6. RK4 harness confirms Qᵢ(n) and dτ/dE(n) against the
  raw regularized ODE to about 1e-11 for n = 2 to 6. Two setup bugs fixed
  along the way: w is not free (w² = (μ − r·Vₙ)/(2r + 8|u*|²)), and the
  first initial condition was a near-collision once Jₙ was added.
- **2026-08-27**: #5 scoped, with the RK4 harness recommended first as the
  only possible check beyond J₄.
- **2026-08-27**: #4. Second erratum: the 2018 paper's Eq. (2) coefficient
  (n+1) should be (n−1), confirmed against Sharma 1993 and the thesis
  Eq. (2.56) with zero residual. Notebook 3 corrected.
- **2026-08-27**: #3. `Qi(n)` and `verify_Qi_n234()` added: a
  coefficient-by-coefficient check against Sharma 1993 at n = 3, 4 and the
  FORTRAN code at n = 2.
- **2026-08-27**: #2. Notebook 3's dτ/dE radial term fixed: a malformed
  `LegendreP` call and a missing Rⁱ factor.
- **2026-07-30**: #1 resolved. Sharma 1993 located; the derived general-n
  Qᵢ matches it exactly at n = 3, 4. The 2018 paper's own n = 3, 4 closed
  forms are wrong (missing factor of 3 on J₃, wrong shape on J₄), an error
  carried into the thesis and the FORTRAN code. Notebook 1's `dalfa[m_]`
  rewritten with the validated formula.
- **2026-07-29**: #1 investigation. The u_{i+2} branch fixed; the thesis
  Ch. 2 Eq. (2.59) derivation found; a missing minus sign in the 2018
  paper's Eq. (3) found by comparison with the thesis and Sharma 1993.
- **2026-07-26**: Repo created. Notebooks from 2021-07 to 2026-03 brought
  under version control; `README.md` and `ALGORITHM.md` added; a
  verification pass found two defects in the general-n formulas (#1, #2)
  and eleven planning and cleanup issues were filed (#3–#13).

## 10. Dependencies / References

**Software**: Python 3 with sympy (and scipy for the RK4 harness);
Mathematica 10.0 or later, or Wolfram Engine, for the notebooks.

**Other repos under `GitHub\`**: none used. KSROP propagates numerically with
the full geopotential (general degree and order up to 72,
`src/LegendreTess.F`) and does not use an analytical oblateness theory. A
general-n closed form from here could give it a fast analytical mode or an
independent check of its zonal results; nothing is wired up. OREM would
inherit anything KSROP adopts.

**Papers and sources**:

- Sellamuthu, H., and Sharma, R. K., "Hybrid Orbit Propagator for Small
  Spacecraft Using Kustaanheimo–Stiefel Elements," *Journal of Spacecraft
  and Rockets*, Vol. 55, No. 5, 2018.
  DOI: [10.2514/1.A34076](https://doi.org/10.2514/1.A34076). The J₂, J₃, J₄
  closed forms this repo generalizes, and its validation method (bilinear
  relation, KSANAL against NUM).
- Sharma, R. K., "Analytical Short-Term Orbit Predictions with J3 and J4 in
  Terms of KS Elements," *Celestial Mechanics and Dynamical Astronomy*
  56:503–521, 1993. The primary source for Qᵢ and the ground truth for
  #1, #3 and #4.
- Sellamuthu, H., "Regularized Astrodynamics using Kustaanheimo-Stiefel
  Space," PhD thesis, Karunya Institute of Technology and Sciences.
  Chapter 2 (Eq. 2.59) has the full Qᵢ derivation and Chapter 3 the
  fuller form of the 2018 paper; both outrank the paper where they differ.
- The author's FORTRAN implementation `AJ234n.F` (subroutine `delab`), the
  working J₂+J₃+J₄ analytical solution, used as ground truth at n = 2.
- Stiefel, E. L., and Scheifele, G., *Linear and Regular Celestial
  Mechanics*, Springer-Verlag, 1971. Sections 38–42 give the general
  regularized perturbed equations.
- Related papers in the same line: Saji, Sellamuthu & Sharma, "On J2
  short-term orbit predictions in terms of KS elements"; Smibi, Sellamuthu &
  Sharma, "An Analytical Theory with Respect to the Earth's Zonal Harmonic
  Term J2 in Terms of Eccentric Anomaly for Short-Term Orbit Predictions."
