# KS-Obl

Generalized Jₙ oblateness perturbation theory for the KS hybrid orbit propagator

Copyright (c) 2014–2026 Harishkumar Sellamuthu, released under the MIT License

## 1. Overview

KS-Obl extends the analytical oblateness theory behind Sellamuthu & Sharma's
Kustaanheimo–Stiefel (KS) hybrid orbit propagator, which the published paper
gives only for J₂, J₃ and J₄, to a zonal harmonic Jₙ of any degree n. It is a
derivation repo, not a propagator. Mathematica notebooks derive the
perturbing potential, the KS regular-element perturbation terms Qᵢ, the
time-element rate dτ/dE and their integrated forms. Python scripts (sympy,
scipy) check each result against independent ground truth.

Where it stands:

- **Derivative level: done for any n.** Qᵢ(n) matches Sharma (1993) exactly
  at n = 3, 4 and the FORTRAN code's J₂ term up to a constant factor; the
  dτ/dE(n) coefficient matches Sharma 1993 and the thesis exactly (zero
  symbolic residual, in sympy and in the Mathematica kernel). A numerical
  harness confirms both against the raw regularized equations of motion to
  better than 1e-11 for n = 2 to 6.
- **Integrated closed form ([#5](https://github.com/hari251086/KS-Obl/issues/5)):
  done.** `4_Oblateness_Integration.nb` derives τ(E, n) and Δζᵢ(E, n), the
  general forms of the paper's Eqs. (8)–(9) (thesis Eqs. 3.9–3.10), along
  the thesis's Chapter 3 route. Every step is checked there with exact
  symbolic identities: each Λ recursion step for symbolic p and m, and
  d/dE of the results equal to their integrands for n = 2 to 8. At n = 2, 3,
  4 it reproduces the thesis's, the paper's and the FORTRAN code's terms
  once their errata are corrected; J₅ and beyond are new.
  `analysis/tau_zeta_general_n_investigation.py` cross-checks it
  independently in sympy.
- **The paper's bilinear-relation check, Eq. (10): done** (notebook 4,
  section 9). B = α₄β₁ − α₃β₂ + α₂β₃ − α₁β₄ is the KS bilinear relation. The
  exact equations keep it for every n, and the closed form keeps it to first
  order identically, so B moves only at second order in J. On the paper's
  multi-step run (its cases A and B, J₂–J₄, 1° steps, five revolutions, in
  120-digit arithmetic) |B| stays below 3.0e-9 km and 4.6e-9 km. Because
  the first-order part vanishes for any coefficients, Eq. (10) cannot detect
  the coefficient errata below; it does detect the β sign in the paper's
  printed Eq. (3).
- **Errata found in the published sources** (full record in
  `ALGORITHM.md` §9): the 2018 paper's n = 3 and n = 4 closed forms for Qᵢ
  are wrong, and the error carried into the thesis (Ch. 3) and the working
  FORTRAN code; its Eq. (2) coefficient (n+1) should be (n−1) (its Eq. (8)
  already uses (n−1)); its Eq. (3) for dβᵢ/dE is missing a minus sign. Its
  Eqs. (7) and (9) (thesis 3.7, 3.10) are twice the true value, Eq. (9) has
  four further coefficient errors at J₂–J₄, its Λₚ⁰⁰ recursion has
  √(1−e²) where (1−e²) belongs, Λ₁ needs a branch term at apocentre, and
  A30 is misprinted. The thesis's Eqs. (2.50)–(2.51) use the energy with
  the sign opposite to its Eq. (2.53). The FORTRAN code's formulas are
  right at J₂ and J₃ and carry the wrong Qᵢ at J₄. Run against quadrature,
  it also has seven coding slips (§6). One leaves its τ terms at an index
  that is never set, so its 2018 run had no τ correction. A corrected copy
  now sits beside the original.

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
├── 4_Oblateness_Integration.nb            integrated τ(E, n), Δζᵢ(E, n) for any n, with exact checks and
│                                          the comparison with the thesis, paper and FORTRAN (#5)
├── scratch_lunar_tesseral_harmonics.nb    lunar tesseral potential, split out of notebook 1 (#11);
│                                          a separate problem, not part of the Jₙ work
├── analysis/
│   ├── qi_general_n_investigation.py      Qᵢ(n) derivation record and check against Sharma 1993 (#1, #3)
│   ├── dtau_general_n_investigation.py    dτ/dE(n) coefficient derivation and check (#4)
│   ├── num_harness_general_n.py           RK4 harness: Qᵢ(n), dτ/dE(n) against the raw ODE, n = 2–6 (#6)
│   └── tau_zeta_general_n_investigation.py  sympy cross-check of τ(E, n), Δζᵢ(E, n) (#5)
└── tools/
    ├── gen_nb4.py                         writes notebook 4's text and code cells (no outputs)
    └── run_notebook.wls                   evaluates a notebook headless and saves it with its outputs
```

There is no compiled source and no data directory.

## 3. Quick Start

1. Install the Python packages: `py -3 -m pip install sympy scipy`.
2. From the repo root, run the first check:
   `py -3 analysis/qi_general_n_investigation.py`. It prints each
   comparison and stops with an assertion error if any of them fails.
3. Run the other three scripts the same way (§6 lists what each checks and
   how long it takes; the τ/Δζ script needs about 33 minutes).
4. To read the derivations, open the four numbered notebooks in Mathematica
   and evaluate each one top to bottom in its own kernel (§5). Notebook 4 is
   saved with its outputs and re-evaluates in about 75 seconds, 70 of them
   in section 9's multi-step run. Without a front end,
   `tools/run_notebook.wls` evaluates a whole notebook headless (§4).
5. For the method and the full findings, read `ALGORITHM.md`.

## 4. Building / Setup

There is nothing to build.

- **Python**: verified on 2026-12-05 with Python 3.13.6, sympy 1.14.0 and
  scipy 1.18.0. Only `num_harness_general_n.py` needs scipy.
- **Mathematica**: the notebooks were last saved from Mathematica 10.0 and
  13.2, and were verified with the 10.0 kernel. Notebook 4 was written and
  evaluated with the 10.0 kernel run headless (2026-12-05). The free Wolfram
  Engine with a notebook front end also opens them.
- **Headless evaluation** (no front end): `NotebookEvaluate` needs a running
  front end and fails with `FrontEndObject::notavail`. Instead, load the
  notebook with `Get["file.nb"]` (a `.nb` file is valid Wolfram Language, so
  this also checks a hand-edited file's syntax), take an `"Input"` cell's
  `BoxData`, and run
  `ReleaseHold[ToExpression[boxes, StandardForm, HoldComplete]]`, which
  evaluates it as Shift+Enter would. `tools/run_notebook.wls` does this for
  every Input cell in order, with the kernel held to one thread, and saves
  a copy with the outputs. From the repo root, set `NB_IN` and `NB_OUT` to
  the input and output paths and run
  `math -noprompt -run '<<"tools/run_notebook.wls"; Exit[]'`. Notebook 2
  takes 2 s this way and notebook 4 about 75 s. Notebooks 1 and 3 can take
  minutes or time out once cells build large expressions; evaluate only the
  cells under test there. `StringStartsQ` does not exist in 10.0; use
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

Notebook 4 keeps each code cell to a single expression, so it evaluates the
same way in the front end and headless (`ToExpression` of each cell's
boxes); its code cells are stored as plain text, like notebook 2's. It is
generated: `py -3 tools/gen_nb4.py <file>` writes its text and code cells,
and `tools/run_notebook.wls` evaluates them and saves the notebook with its
outputs. The committed notebook is exactly that output (byte for byte,
checked 2026-12-06), so edit the generator, not the notebook.

**Scripts.** Each script in `analysis/` runs standalone from the repo root,
prints its checks to the console and writes no files. See §6.
`tau_zeta_general_n_investigation.py` takes an optional argument, `tau`,
`zeta` or `all` (the default), to run its τ checks, its Δζ checks or both.

## 6. Testing

The four scripts in `analysis/` and the checks in notebook 4 are the test
suite. Each script asserts its own checks and exits with an error on the
first failure; each check in notebook 4 prints 0, {0} or True when it
passes. Results of the scripts from 2026-12-05 and of the notebooks from
2026-12-06 (all pass):

| Script | What it checks | Result | Time |
|---|---|---|---|
| `qi_general_n_investigation.py` | general-n Qᵢ against Sharma 1993 Eqs. (11)–(12) at n = 3, 4 and the FORTRAN code at n = 2; `Qi(n)` built at n = 5 | **pass**: zero residual at n = 3, 4; constant ratio 1/4 (same shape) at n = 2 | 3 s |
| `dtau_general_n_investigation.py` | the identity (u, ∂Vₙ/∂u) = −2(n+1)Vₙ at n = 2–5; the dτ/dE coefficient (n−1) from Sharma 1993 and from the thesis Eq. (2.56) | **pass**: all zero residual | 2 s |
| `num_harness_general_n.py` | Qᵢ(n), dτ/dE(n) system against the raw regularized ODE, n = 2–6 | **pass**: max relative error 6.0e-12 (position), 3.1e-12 (time) | 9 s |
| `tau_zeta_general_n_investigation.py` | Λ integrals; z/r and r identities; A arrays against the paper's at depth 2–4; τ(E, n) against Eq. (8) at n = 2, 3, 4; each Jₙ term of τ differentiated back to its dτ/dE term, and over finite steps (one across apocentre) against quadrature, n = 2–6; the q-arrays against the appendix's B, C, D, F; the integrand against Eq. (7) and Δζᵢ(E, n) against Eq. (9) and `AJ234n.F` at n = 2, 3, 4; Δαᵢ, Δβᵢ over finite steps against quadrature of Qᵢ(n) sin(E/2), −Qᵢ(n) cos(E/2), with Qᵢ differentiated from the potential, n = 2–6 | **pass**: Eq. (8) zero residual at n = 2, 3 and 1e-48 at n = 4; τ differentiate-back below 1e-54, finite steps below 2e-46; arrays exact; Eq. (7) = 2× and Eq. (9) as in notebook 4; Δζ finite steps below 6e-44 (all at 50 digits) | 33 min |
| `4_Oblateness_Integration.nb` (headless, Mathematica 10.0 kernel) | Qᵢ and τ′ from the potential split into the (r, z) form, n = 2–10; thesis 3.4 and 3.7 against them; substitutions 3.5 and 3.8; the coefficient-array rule against direct reduction (d = 1–8) and the printed A, B, C, D, F arrays; each Λ recursion step for symbolic p and m; d/dE of τ(E, n), Δζᵢ(E, n) against their integrands, n = 2–8; Λ coverage; comparison tables against thesis 3.9, 3.10 and `AJ234n.F`; Eq. (10): B as the KS bilinear relation, dB/dE = 0 for the exact equations (n = 2–8 and any n), the first-order change B1 of Δζᵢ(E, n) (n = 2–8, and for any coefficients), B1 with the paper's printed Eq. (3) sign; the initial KS states against Table 2; B along the paper's multi-step run (cases A, B; J₂–J₄; 1° steps; 1800 steps) at 120 and 80 digits | **pass**: every identity exact; printed 3.7 = 2× derived; printed arrays agree except A30; the printed Λₚ⁰⁰ (√(1−e²)) fails its step check, the corrected one passes; all 172 Λ needed up to n = 8 (p ≤ 17) are reached; B1 = 0 exactly, and 2c₂B + 2d₂K ≠ 0 with the printed Eq. (3) sign; max \|B\| 3.0e-9 km (A), 4.6e-9 km (B); B − B₀ = Σ bil(Δα, Δβ) to 129 digits; the two precisions agree to 77 digits or more | 75 s |

| `2_Oblateness_Verifications.nb` (headless, Mathematica 10.0 kernel) | the Qᵢ check inside Mathematica: `Q1n[n]` rebuilt and compared with the 2018 paper at n = 2 and Sharma 1993 at n = 3, 4 | **pass**: residual 0 at n = 2, 3, 4 | 2 s |

**`AJ234n.F` check (2026-12-06).** The FORTRAN code is not in this repo,
so its harness is not either; it sits beside the code. Every slip found by
reading `delab` was confirmed by running it. Cumulative fix variants of
`delab` were called at e = 0.2 over four E intervals and compared with
direct quadrature (30 digits) of the first-order integrands on `delab`'s
own geometry:

- The original stops at `ttao(kk)` under gfortran: `kk` is never set in
  `delab`.
- With `kk` → `ii`, J₂ and the J₂ and J₄ τ terms agree (1e-12, 3e-14,
  1e-10). J₃, J₄ and the J₃ τ term have relative errors of 28, 68 and 41.
- The J₃ τ term agrees once its −3 multiplies A1 instead of A1² (3e-12).
- J₃ agrees once AL40(8) is set and t7's swap undone (5e-12).
- J₄ agrees once AL10(10) and AL20(10) are set and its coefficients are
  the derived −140, 90, 70 (7e-10).
- A zeroing loop that writes two elements past `delab`'s arrays, and past
  the caller's, changes nothing once bounded.

On the 38077 inputs kept with the code (e = 0.0016), the corrected program
moves the 2018 output by up to 0.46 km and 0.87 s:

- The 2018 times match a run with the τ sums dropped to within 0.02 s
  (0.88 s with them), so that run had no τ correction.
- Its driver did not reset a between its single-step runs. The stale a was
  up to 14 km off, which moves positions by up to 0.11 km.

A corrected copy with the eight fixes sits beside the original.

## 7. Inputs & Outputs

There is no file input or output. Everything is symbolic except notebook 4's
section 9, which takes the paper's Tables 1 and 2 (constants and the two
initial states) as exact numbers typed into the notebook.

- **Inputs** (symbols in the notebooks and scripts): gravitational parameter
  μ, Earth equatorial radius R, zonal coefficients Jₙ, KS coordinates
  u1…u4, radial distance r, the KS z-coordinate z = 2(u1u3 + u2u4), and the
  eccentric-anomaly-like independent variable E.
- **Outputs**: closed-form expressions with the structure of the paper's
  Eqs. (2), (3), (6) and (7) (perturbing potential, Qᵢ, dτ/dE) and, for #5,
  Eqs. (8) and (9) (τ(E), Δζᵢ(E)), generalized from n = 2, 3, 4 to any n.
  The scripts print residuals and pass/fail lines to the console.

## 8. Known Issues / Limitations

- **No published closed form beyond J₄ to compare with.** For n ≥ 5 the
  results rest on notebook 4's exact identities (which hold for any n),
  the sympy cross-check, and the RK4 harness for Qᵢ and dτ/dE.
- **The Λ recursion, as published, divides by e and by φ.** Both are
  removable singularities ((e² − γ²)/φ is φ), but the formulas cannot be
  evaluated as written at e = 0 or φ = 0, and lose precision near them. Not
  quantified for the closed form here. `AJ234n.F` builds its Λ from
  differences divided by eᵐ. At e = 0.0016 its single-step result differs
  by up to 0.14 km and 0.02 s between two builds of the same source
  (gfortran -O0 and -O2), so rounding alone is at the 0.1 km level there.
- **The paper's Eq. (10) check tests structure, not coefficients.** B
  changes at first order only if an update breaks the structure of Eq. (9):
  the uᵢ/u_k pairing, the q-triples, or the sign of the β equation. Any
  error in the coefficients (PI, PK, the A arrays, the Λ values, the ½)
  leaves B unchanged at first order. A small B therefore does not confirm
  Eq. (9)'s coefficients (notebook 4, section 9).
- **The published sources disagree with each other.** Where the 2018 journal
  paper differs from Sharma 1993 or the thesis, the latter two are right (§1
  and `ALGORITHM.md` §9).
- **Notebooks are slow to evaluate headless as a whole** (§4); evaluate the
  cells under test.
- `scratch_lunar_tesseral_harmonics.nb` is unrelated work kept for the
  record and is not maintained with the rest.

## 9. Version History

- **2026-12-06**: #5 loose ends closed.
  - Notebook 2 re-run headless: residual 0 at n = 2, 3, 4.
  - Notebook 4's generator and a headless runner added as
    `tools/gen_nb4.py` and `tools/run_notebook.wls`. Regenerating
    reproduced the committed notebook byte for byte.
  - The report's time relation checked against thesis Eq. (2.60),
    t = τ − (u·u*)/w. The thesis's Eqs. (2.50)–(2.51) use the energy with
    the sign opposite to its Eq. (2.53).
  - `AJ234n.F` run against quadrature (§6). The three slips found by
    reading are confirmed, and five more found: AL40(8) never set (J₃); the
    J₃ τ term's −3 on A1² instead of A1; the τ terms stored at an index
    (`kk`) that `delab` never sets, so the 2018 run had no τ correction; a
    zeroing loop that writes past its arrays; and a driver that did not
    reset a between single-step runs.
  - Notebook 4's section 7 updated to match. A corrected copy of the code
    sits beside the original (not in this repo).
- **2026-12-05**: The paper's Eq. (10) bilinear-relation check, in notebook
  4's new section 9 (#5). B = bil(α, β) is the KS bilinear relation
  (bil(u, u′) = wB). The exact element equations keep B constant for every
  n. The closed form keeps it to first order identically for n = 2–8 and
  for any coefficients, so a step changes B by exactly bil(Δα, Δβ), which
  is second order in J. Eq. (10) therefore cannot detect any of the
  coefficient errata found for #5; it does detect the β sign in the
  paper's printed Eq. (3). On the paper's multi-step run (its Table 2 cases
  A and B, J₂–J₄, 1° steps, five revolutions, 120-digit arithmetic, checked
  at 80), |B| stays below 3.0e-9 km (A) and 4.6e-9 km (B). It changes by
  about +1.8e-11 km (A) and −3.8e-11 km (B) per revolution. The paper
  quotes B ~ 1e-7 for its solution.
- **2026-12-05**: #5 done. New `4_Oblateness_Integration.nb` derives
  τ(E, n) and Δζᵢ(E, n) for any n along the thesis's Chapter 3 route (the
  2018 paper, the thesis and `AJ234n.F` as the baseline), with exact
  checks, and compares n = 2, 3, 4 with all three. New errata: thesis 3.7
  and 3.10 (paper Eqs. 7, 9) are twice the true value (the ½ of thesis 3.8
  dropped); 3.10 also has C⁽ⁱ⁾ for C⁽ᵏ⁾ at J₂, +q⁽ᵏ⁾ for −q⁽ᵏ⁾ at J₃, and
  +70F, −30C for −70F, −15C at J₄; the printed Λₚ⁰⁰ recursion has
  √(1−e²) for (1−e²); A30 is misprinted; Λ₁ (and with it τ(E, n) as of
  this morning) jumped by π at every apocentre, now fixed with a branch
  term. `AJ234n.F` (2018-01-09 version) matches the derivation at J₂ and
  J₃, carries the wrong J₄ Qᵢ, swaps q₁ and q₂ in its J₃ term t7, and never
  sets AL10(10), AL20(10). The sympy script gained the Δζᵢ(E, n)
  cross-check (`zeta_term(n)`) and a finite-step check of τ.
- **2026-12-05**: #5 progress. The τ(E, n) script's checks fixed, and
  τ(E, n) now confirmed for n = 2 to 6. Its n = 4 comparison with Eq. (8)
  had given no values to ξ, η, γ and φ, and fed double-precision inputs
  into a 50-digit evaluation; its differentiate-back check ran out of
  memory at n = 6 and now checks one Jₙ term at a time, with its threshold
  tightened from 1e-6 to 1e-30. Matching Eq. (8) and the (n−1) form of
  dτ/dE together also shows the paper's Eq. (8) already uses (n−1).
  `ALGORITHM.md` brought up to date.
- **2026-12-05**: README restructured to the standard template. Known issues
  and version history separated, the τ(E, n) script documented, the KSROP
  relationship corrected (§10), and all four scripts re-run (§6).
- **2026-11-02**: Copyright line added.
- **2026-09-26**: Local machine paths removed from docs and comments.
- **2026-08-31**: #5 progress. New
  `analysis/tau_zeta_general_n_investigation.py` derives τ(E, n) for any n.
  It implements the paper's Λ integrals and shows that the paper's whole
  A/B/C/D/F coefficient system is one recursive operator applied repeatedly.
  It reproduces the paper's A arrays and Eq. (8) at n = 2, 3 exactly.
  Committed as work in progress; its n = 4 and n = 2–6 checks did not run
  until fixed on 2026-12-05. Δζᵢ(E, n) not started.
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
  Chapter 2 (Eqs. 2.56, 2.59, 2.60) has the full Qᵢ, τ′ and time-relation
  derivation and
  Chapter 3 (Eqs. 3.1–3.10) the fuller form of the 2018 paper that
  notebook 4 follows; both outrank the paper where they differ.
- The author's FORTRAN implementation `AJ234n.F` (subroutine `delab`), the
  working J₂+J₃+J₄ analytical solution behind the paper's KSANAL results.
  The 2018-01-09 version is the one compared in notebook 4; an earlier copy
  (2017-08-19) lacks its `ANG` correction, without which its Λ₁ has the
  wrong sign. A corrected copy, `AJ234n_corrected.F` (eight fixes listed in
  its header, 2026-12-06), sits beside the original with the harness that
  checked it (§6). None of these is in this repo.
- Stiefel, E. L., and Scheifele, G., *Linear and Regular Celestial
  Mechanics*, Springer-Verlag, 1971. Sections 38–42 give the general
  regularized perturbed equations.
- Related papers in the same line: Saji, Sellamuthu & Sharma, "On J2
  short-term orbit predictions in terms of KS elements"; Smibi, Sellamuthu &
  Sharma, "An Analytical Theory with Respect to the Earth's Zonal Harmonic
  Term J2 in Terms of Eccentric Anomaly for Short-Term Orbit Predictions."
