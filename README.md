# KS-Obl

Generalized Jₙ oblateness perturbation theory for the KS hybrid orbit propagator

Copyright (c) 2014–2026 Harishkumar Sellamuthu, released under the MIT License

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

**Status (2026-08-27): only #5 (deliberately scoped, not solved) remains
open — #1–#4 and #6–#13 are all closed, including real Mathematica-kernel
confirmation for #1 and #2.** Issue #1's general-n Qᵢ formula matches
Sharma's original 1993 paper exactly (zero symbolic residual) for
n=2,3,4 — the published 2018 paper's own n=3,4 closed forms turned out
to contain errors (traced to their exact origin), inherited into the
thesis and the working FORTRAN code. `1_Oblateness_Expressions.nb`'s
`dalfa[m_]` now uses the validated, arbitrary-n formula (#1); its formal
Python-side verification is #3, closed. Issue #2's general-n dτ/dE
radial term (`3_Oblateness_Expansions.nb`) had a malformed `LegendreP`
call and a missing `R^i` factor, fixed to match the paper's Eq. (2).
Issue #4's ground-truth validation then found **the paper's own Eq. (2)
coefficient is itself wrong too** — `(n+1)` should be `(n-1)`, confirmed
against Sharma 1993 and the thesis (zero residual) — same class of
error as #1's Qᵢ finding, now fixed in the same notebook cell, #4
closed. Issue #6 then built a numerical (RK4) validation harness for
Qᵢ(n)/dτ(n), confirming ~1e-11 agreement against the raw regularized ODE
for n=2..6 — including n=5,6, where no published ground truth exists at
all. Issue #7 then converted `2_Oblateness_Verifications.nb` itself —
previously a second, independently-buggy Qᵢ attempt — into a matching
regression harness inside Mathematica. Issues #8–#13 (notebook
cleanup — dedupe, naming collisions, a KS-substitution helper, splitting
the unrelated lunar/tesseral block into its own file, a `g`→`E` rename,
and a `PowerExpand`/`Assumptions` audit) are all done too. **Then #1 and
#2 were closed for real**: Mathematica 10.0 turned out to be installed
locally (`math.exe`) — running the actual notebook cells through it
(via `Get[]` + `ToExpression`, since `NotebookEvaluate` needs a FrontEnd
this headless setup doesn't have) confirmed both fixes correct, and
surfaced+fixed one genuine implementation gap along the way: `DVu1n[n_]`/
`Vnrz[n_]` originally differentiated the u1..u4-native `Vn[n]` directly,
which for concrete integer n let `LegendreP`'s auto-expansion break the
`ksToRZ` substitution pattern before it could match — mathematically
still correct (confirmed via constrained `FullSimplify` and a numeric
spot-check), but a naive `Simplify` check would misleadingly show a
large nonzero expression. Fixed via the same S,Z-placeholder chain-rule
pattern notebook 2 already used; re-verified with the real kernel,
clean 0 residual. Issue #5 (the integrated closed form) is a materially
larger, open-ended derivation; scoped but not attempted — see its
comment. See §8 and `ALGORITHM.md` §9.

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
│                                       coordinates; Qᵢ (dα/dβ) derivation;
│                                       ksToRZ/zrAssumptions helpers (#10/#13)
├── 2_Oblateness_Verifications.nb    — standing regression harness (issue #7):
│                                       diffs the validated Qᵢ(n) against
│                                       ground truth at n=2,3,4, expects zero
├── 3_Oblateness_Expansions.nb       — KS↔Cartesian trig expansion in the
│                                       regular-element ansatz; general-n
│                                       dτ/dE radial term (issues #2, #4)
├── scratch_lunar_tesseral_harmonics.nb — lunar tesseral gravity potential,
│                                       split out of notebook 1 (issue #11);
│                                       a different problem, not part of the
│                                       active Jₙ oblateness generalization
└── analysis/
    ├── qi_general_n_investigation.py   — sympy record of the issue #1
    │                                      general-n Qᵢ derivation + issue #3's
    │                                      Qi(n) verification (run directly)
    ├── dtau_general_n_investigation.py — sympy record of issue #4's dτ/dE(n)
    │                                      coefficient derivation/verification
    └── num_harness_general_n.py        — issue #6: RK4/NUM harness validating
                                            Qᵢ(n)/dτ(n) against the raw
                                            regularized ODE, n=2..6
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

Not applicable — no build system. Opening the notebooks in the GUI requires
Mathematica (the files were last saved from Mathematica 10.0 and 13.2; both
are forward/backward compatible for these notebooks) or the free Wolfram
Engine with the Wolfram Notebook front end.

**Headless kernel evaluation** (no FrontEnd needed) — Mathematica 10.0 is
installed on this development machine at
`C:\Program Files\Wolfram Research\Mathematica\10.0\math.exe`.
`NotebookEvaluate` doesn't work without a running FrontEnd (`FrontEndObject::notavail`),
but a `.nb` file *is* valid Wolfram Language syntax — `Get["file.nb"]`
parses it into a `Notebook[{Cell[...], ...}]` expression directly (also a
free syntax-validity check for any hand-edited `.nb`). Extract an `"Input"`
cell's `BoxData` and run `ReleaseHold[ToExpression[boxes, StandardForm, HoldComplete]]`
to evaluate it exactly as the front end would on Shift+Enter — this is how
issues #1 and #2's fixes were confirmed against the real kernel, not just
bracket-balance-checked. Two gotchas hit while doing this: `StringStartsQ`
doesn't exist in Mathematica 10.0 (use `StringMatchQ[str, prefix~~___]`
instead); and evaluating a whole notebook top-to-bottom can be very slow
once cells build large symbolic expressions (minutes, sometimes timing
out) — extracting and evaluating just the specific cells under test is
far faster and usually sufficient.

## 5. Running

Evaluate notebook cells top-to-bottom in a single kernel per notebook.
**Caution:** identifiers like `Q1n`, `Vn`, `ksToRZ`, `zrAssumptions` carry
the *same* validated meaning but are independently redefined in each
notebook (each notebook must stay self-contained — evaluating cells from
more than one notebook in the same kernel session can silently overwrite
a variable with an unrelated value). The historical naming collisions
(`X`, `U2`) from before the issue #10 cleanup are resolved: notebook 1's
buggy `dalfa[m_]`/`U2` construction is kept, renamed `U2old`, for the
issue #1 record; its unrelated ansatz-reconstruction `U1..U4` scratch
block is renamed `Uexp1..Uexp4` (issue #10); notebook 3's reused `X` (KS
Cartesian x-coordinate vs. the J₂ potential coefficient) is now
`J2CoeffKS` for the coefficient (issue #10), and its `U2`/`U2`/`U2KS`
triple collapsed to a single `U2KS` (issue #8).
`2_Oblateness_Verifications.nb`'s original `dalfa[m_]` is similarly
renamed `dalfa_old[m_]` as of the issue #7 fix.

## 6. Testing

Three self-verifying sympy scripts under `analysis/` (each runs standalone,
asserts internally, requires `pip install sympy` — add `scipy` for the
third):
- `py -3 analysis/qi_general_n_investigation.py` — full issue #1 general-n
  Qᵢ investigation (direct differentiation verified three ways, the old
  `U2old` construction checked against the paper's n=2,3,4 closed forms,
  the VOP sign-structure proof, the exact-match verification against
  Sharma 1993's Eq(11)/(12)) plus issue #3's `Qi(n)`/`verify_Qi_n234()`.
- `py -3 analysis/dtau_general_n_investigation.py` — issue #4's dτ/dE(n)
  coefficient derivation and verification against Sharma 1993/the thesis.
- `py -3 analysis/num_harness_general_n.py` — issue #6's RK4/NUM harness
  (scipy `solve_ivp`), confirming the Qᵢ(n)/dτ(n) system reproduces the
  raw regularized ODE to ~1e-11 relative error for n=2..6.

Additionally, **issue #7 (done)**: `2_Oblateness_Verifications.nb` is now
a standing regression harness *inside* Mathematica too — not just Python —
diffing the validated `Q1n[n]` against ground truth at n=2,3,4 and
expecting an exact zero residual, re-runnable the same way any of the
notebooks are (§5).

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

- **Issue #1 — RESOLVED and closed, confirmed by the real Mathematica kernel.**
  See the issue #1 discussion thread (three comments) and
  `analysis/qi_general_n_investigation.py` for the full derivation record:
  - u_{i+2} branch of the existing `dalfa[m_]`/`U2` construction is
    correct up to a constant divisor `-(2n-3)`, verified exact at n=2,3.
  - u_i branch: the correct general-n formula was located via the
    author's own thesis (Ch.2, Eq 2.59 — a complete from-scratch
    derivation via the explicit L(u) KS matrix) and independently
    corroborated by Stiefel & Scheifele's *Linear and Regular Celestial
    Mechanics* (1971). **Definitively confirmed** against Sharma's
    actual 1993 paper (the primary source the 2018 paper's Qᵢ
    ultimately derives from) — the derived formula matches Sharma
    1993's own Eq (11)/(12) **exactly, with zero symbolic residual**,
    for both n=3 and n=4.
  - **The published 2018 paper's own n=3, n=4 closed forms are wrong**:
    n=3 is exactly 1/3 of Sharma 1993's original (a missing leading
    factor of 3); n=4 doesn't match Sharma 1993 at any constant scale
    at all (a genuine shape error). Both errors were inherited
    unchanged into the thesis's Chapter 3 and the working FORTRAN
    implementation (`AJ234n.F`) — a previously undiscovered 30+ year
    errata now traced to its exact origin.
  - The validated formula — `Q_i = (1/(2w²))·[(V_n/2)·u_i +
    (r/4)·∂V_n/∂u_i]` — generalizes to **arbitrary n directly**, no
    Legendre-recurrence closed form needed (`build_general_n_Qi(n)` in
    the analysis script demonstrates this at n=5). **Applied to
    notebook 1** (`dalfa[m_]`, via new `Vn`/`DVu1n`/`Vnrz`/`Q1n` helper
    cells) — the old buggy `U2` construction is kept, renamed `U2old`
    and disconnected, purely for the issue record. Verified
    mathematically (sympy, zero residual against Sharma 1993) before
    writing the notebook edit, and bracket-balance-checked after —
    **then confirmed against the real Mathematica 10.0 kernel** (found
    installed locally, see §4): `Q1n[2]`, `Q1n[3]`, `Q1n[4]` reduce
    exactly to 0 against ground truth. That run also surfaced a real
    (if non-fatal) implementation gap in `DVu1n[n_]`/`Vnrz[n_]` —
    LegendreP's auto-expansion for integer n broke the `ksToRZ`
    substitution pattern before it could match — fixed via the same
    S,Z-placeholder chain-rule pattern notebook 2 already used;
    re-verified, clean 0 via plain `Simplify` now. Closed.
  - **Bonus finding**: the published 2018 AIAA journal paper's Eq (3) is
    also missing a minus sign (`dβᵢ/dE`) relative to the author's own
    PhD thesis (Ch.3, Eq 3.4) and to Sharma 1993's own Eq (4) — the
    thesis and Sharma 1993 should be treated as more authoritative
    than the 2018 journal PDF whenever they disagree.
- Issue #2 — **fixed, then amended by #4, closed with real kernel
  confirmation.** The general-n dτ/dE radial term
  (`3_Oblateness_Expansions.nb`) had a malformed `LegendreP` call
  (`LegendreP[z/r, {i,2,n}]`, the `Sum`'s iterator pasted into the wrong
  argument slot) and was missing the equatorial-radius factor `R^i`.
  Corrected to `1 + Sum[(i+1)*J[i]*R^i/r^i*LegendreP[i, z/r], {i,2,n}]`,
  matching the 2018 paper's own Eq. (2) exactly (sympy-verified) — but
  see #4, which found that coefficient itself is wrong. Extracted the
  actual cell from the file and evaluated it in the real Mathematica
  10.0 kernel: reduces to `(k-1)*J[k]*(R/r)^k*P_k(z/r)` per degree
  exactly, 0 residual at n=2,3,4. Closed.
- Issue #4 — **fixed, and found a second paper errata.** Validating the
  general-n dτ/dE bracket against ground truth (not just re-deriving from
  the paper's own Eq. (2)) found **the 2018 paper's own Eq. (2)
  coefficient `(n+1)` is itself wrong** — should be `(n-1)`. Confirmed via
  sympy (zero residual): Sharma 1993's Eq(2)→Eq(8) chain and the thesis's
  Eq(2.56) (P=0, w*=0 case) both reduce to coefficient `(n-1)`, using the
  independently-verified Euler identity `(u,∂Vₙ/∂u) = -2(n+1)Vₙ`. Same
  class of error as #1's Qᵢ finding, this time in dτ/dE. Notebook 3's
  cell corrected to `(i-1)`; full derivation in new
  `analysis/dtau_general_n_investigation.py`. Pure Python/sympy, no
  Mathematica dependency — closed outright, like #3.
- Issue #6 — **fixed, closed.** `analysis/num_harness_general_n.py`
  numerically integrates two exactly-equivalent formulations of the same
  physics (the raw regularized `u''` ODE, independent of Qᵢ(n)/dτ(n); and
  the Qᵢ(n)/dτ(n) variation-of-parameters system) and confirms agreement
  to ~1e-11 relative error for **n=2,3,4,5,6** — including n=5,6, where no
  published ground truth exists anywhere. Doesn't depend on #5's closed
  form, per the decoupling recommended in #5's scoping comment. Two setup
  bugs found and fixed (not in the validated formulas): `w` isn't a free
  parameter (must satisfy `w²=(μ-r·Vₙ)/(2r+8|u*|²)`); the first-choice
  initial condition hit a genuine near-collision trajectory once the Jₙ
  force was added, fixed with an orthogonal `u0·u0*=0` pair.
- **No closed-form (integrated) general-n solution exists yet** — the
  notebooks currently only reach the derivative-level (dτ/dE, dQᵢ) forms,
  not the paper's Eq. (8)/(9)-style integrated τ(E)/Δζᵢ(E) solution. See
  issue #5's scoping comment for what this actually requires.
- Issues #8–#13 — **all fixed, closed.** Notebook cleanup: #8 deduped
  redundant `FullSimplify`/recomputation in both notebooks; #9 swapped a
  blown-up `TrigExpand` cell (six `OutputSizeLimit\`Skeleton` markers) for
  `TrigReduce` and added `Assumptions`; #10 extracted the repeated
  KS-to-(r,z) substitution into `ksToRZ` and resolved the `X`/`U2` naming
  collisions; #11 split the unrelated ~400-line lunar/tesseral-harmonics
  block into its own file, `scratch_lunar_tesseral_harmonics.nb`; #12
  renamed notebook 3's `g` to `\[CapitalEpsilon]` (not plain `E`, which
  collides with Mathematica's built-in constant) for consistency with the
  paper; #13 audited `PowerExpand` calls, wrapping them in
  `Assuming[zrAssumptions, ...]` rather than leaving the r>0/-r≤z≤r
  positivity assumption implicit. All structural/cosmetic, not new
  mathematical claims — closed without waiting on Mathematica-kernel
  confirmation, unlike #1/#2.
- Open GitHub issues (all on `HS-dev`): only **#5** (scoped, not
  attempted) remains open. #1–#4 and #6–#13 are all closed.

- **2026-08-27 (issues #1, #2 closed with real Mathematica-kernel
  confirmation)** — Found Mathematica 10.0 installed locally
  (`math.exe`) and ran the actual notebook cells through it directly
  (`Get[]` + `ToExpression`, since `NotebookEvaluate` needs a FrontEnd
  this headless setup doesn't have — see §4). Confirmed issue #1's
  `Q1n[n]` and issue #2's general-n radial term both correct, and
  surfaced+fixed a genuine implementation gap in `DVu1n[n_]`/`Vnrz[n_]`
  along the way (LegendreP's auto-expansion for integer n broke the
  `ksToRZ` substitution pattern, mathematically still correct but a
  naive Simplify check misleadingly showed nonzero) — fixed via the
  S,Z-placeholder pattern notebook 2 already used, re-verified with the
  real kernel, clean 0. Only #5 remains open now.
- **2026-08-27 (issues #8–#13 closed)** — Notebook cleanup pass across
  `1_Oblateness_Expressions.nb` and `3_Oblateness_Expansions.nb`. See
  bullet above for detail; full rationale in each issue's closing comment.
- **2026-08-27 (issue #7 closed)** — Converted
  `2_Oblateness_Verifications.nb` from a second, independently-buggy Qᵢ
  construction (stale since 2021-07-23) into a standing regression
  harness: re-derives the validated `Q1n[n]` and diffs it against ground
  truth at n=2,3,4, zero residual. Old construction kept as `dalfa_old`,
  disconnected. See §2/§6.
- **2026-08-27 (issue #6 closed)** — RK4/NUM harness validating Qᵢ(n)/
  dτ(n) against the raw regularized ODE, n=2..6, ~1e-11 agreement. See
  bullet above for detail.
- **2026-08-27 (issue #5 scoped, not attempted)** — Unlike #1–#4 (bug-fix/
  validation against known ground truth), #5's integrated closed form is a
  materially larger, genuinely open derivation: the Λ_p^{kn} transcendental
  function is already general in n, but the separate A_nm/B,C,D,F trig-
  expansion coefficient system is only built out to J₄'s depth in the
  paper and needs re-deriving for arbitrary n — with **no ground truth
  available for n≥5** (Sharma never published past J₄). Posted a scoping
  comment on #5 recommending: build #6's RK4/NUM harness first (it doesn't
  actually depend on #5 — it can run directly off the already-general
  Qᵢ(n)/dτ(n) formulas), since it becomes the only way to validate #5's
  eventual result past n=4. Also commented on #6 to loosen its stated
  dependency on #5 accordingly. No code changed.
- **2026-08-27 (issue #4 closed, second paper errata found)** — Ground-
  truth validation of the general-n dτ/dE bracket found the 2018 paper's
  own Eq. (2) coefficient `(n+1)` is wrong; should be `(n-1)` (Sharma
  1993 Eq(2)/(8) and the thesis Eq(2.56) agree exactly, zero residual).
  Notebook 3's cell (fixed for #2's LegendreP/R^i bugs) corrected again.
  New `analysis/dtau_general_n_investigation.py`; all checks pass.
- **2026-08-27 (issue #3 closed)** — Added `Qi(n)`/`verify_Qi_n234()` to
  `analysis/qi_general_n_investigation.py`: assert-based coefficient-by-
  coefficient check that the general-n `Qi(n)` formula (already applied
  to notebook 1 for issue #1) reduces exactly to ground truth at
  n=2,3,4 — Sharma 1993 Eq(11)/(12) for n=3,4 (zero residual), the
  bulletproof FORTRAN-sourced target for n=2 (clean-constant match).
  Validated against ground truth, not the 2018 paper's own published
  n=3,4 closed forms, which are themselves wrong (see issue #1's
  findings). All three checks pass; pure Python/sympy, no Mathematica
  dependency, so closed outright rather than left pending like #1/#2.
- **2026-08-27 (fix applied)** — Fixed issue #2: corrected
  `3_Oblateness_Expansions.nb`'s malformed `LegendreP[z/r, {i,2,n}]` call
  (iterator pasted into the wrong argument slot) and added the missing
  `R^i` factor. New form matches paper Eq. (2)'s dimensionless
  `1 + Σ(n+1)Jₙ(R/r)ⁿPₙ(z/r)` exactly (sympy-verified, zero residual);
  bracket-balance-checked. Not yet confirmed in an actual Mathematica
  kernel.
- **2026-07-30 (fix applied)** — Rewrote `1_Oblateness_Expressions.nb`'s
  `dalfa[m_]` to use the validated general-n formula (new `Vn`/`DVu1n`/
  `Vnrz`/`Q1n` helper cells), replacing the buggy `U2` construction
  (kept as `U2old`, disconnected, for the record). `Vpot`/`DVu1` used
  by later cells preserved unchanged. Verified via sympy before
  writing the edit; not yet confirmed in an actual Mathematica kernel.
- **2026-07-30 (analysis)** — DEFINITIVE resolution of issue #1's
  general-n Qᵢ investigation. Located Sharma's actual 1993 paper (the
  primary source underlying the 2018 paper's Qᵢ) in the author's own
  archive under `<research-library>`; the derived general-n formula matches it
  exactly (zero symbolic residual) at both n=3 and n=4. This revealed
  the published 2018 paper's own n=3, n=4 closed forms are themselves
  wrong (missing factor of 3 on J3; genuine shape error on J4),
  inherited unchanged into the thesis and the working FORTRAN code —
  a 30+ year errata traced to its exact origin.
- **2026-07-29** — Deep investigation of issue #1's general-n Qᵢ defect,
  in two passes. First pass: fixed and verified the u_{i+2} branch
  (constant divisor `-(2n-3)`, exact at n=2,3); found and documented a
  sign erratum in the published 2018 AIAA journal paper relative to the
  author's own PhD thesis. Second pass, after locating the thesis's
  Chapter 2 (full from-scratch Qᵢ derivation via the explicit L(u)
  matrix, Eq 2.59) and the author's actual working FORTRAN source
  (`AJ234n.F`, bulletproof ground truth for n=2,3,4): confirmed the
  u_i branch formula is **exactly correct at n=2 and n=3**, with n=4
  showing a specific, well-characterized discrepancy (wrong sign in
  the highest-degree term) that may indicate a 30-year-old error in
  the published/coded J4 formula itself — not yet confirmed. All
  findings recorded reproducibly in `analysis/qi_general_n_investigation.py`
  and posted to issue #1 (two comments).
- **2026-07-26** — Repo created. Three existing derivation notebooks
  (originally developed at `<research-library>\1. R&D\KS_Obl`, dated 2021-07 through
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
- **Author's PhD thesis** — Sellamuthu, H., "Regularized Astrodynamics
  using Kustaanheimo-Stiefel Space" (Karunya Institute of Technology and
  Sciences). Chapter 3 is the fuller derivation underlying the condensed
  2018 AIAA Engineering Note above and should be treated as more
  authoritative when the two disagree (see §8's sign-erratum finding).
  Chapter 2 (`Thesis\Chapters\KS-Regularization_Brief.pdf`, Eq 2.59) has
  the complete from-scratch Qᵢ derivation neither Chapter 3 nor the 2018
  paper show — the primary source for the u_i branch fix in §8.
- **Stiefel, E. L., and Scheifele, G.**, *Linear and Regular Celestial
  Mechanics*, Springer-Verlag, 1971 — the foundational KS-regularization
  text; Sec 38-42 give the general regularized perturbed-motion equations
  this project's derivation attempts are grounded in.
- **Author's working FORTRAN implementation** — `<research-library>\1. R&D\
  KS_J2J4NEW\Analytical\AJ234n.F` (subroutine `delab`) — the actual J2+
  J3+J4 analytical solution code, used as bulletproof (non-OCR) ground
  truth for the Qᵢ investigation in §8.
- **Sharma, R. K.**, "Analytical Short-Term Orbit Predictions with J3
  and J4 in Terms of KS Elements," *Celestial Mechanics and Dynamical
  Astronomy* 56:503-521, 1993 — the actual primary source the 2018
  paper's Qᵢ (and the thesis's, and the FORTRAN code's) ultimately
  derives from, and the definitive ground truth for §8's resolution.
  Located at `<research-library>\References\0\Publications in Orbit
  Predictions and Space Debris\8. Short-term J3+J4.pdf`.
- **`KSROP` (sibling repo under `GitHub\`)** — implements J₂–J₄ oblateness
  in production Fortran today (`src/Legendre.F`, `driver_KS.F`). Once the
  general-n derivation here is validated, KSROP is the natural target for
  a generalized-n implementation — no such integration exists yet.
- **`OREM` (sibling repo under `GitHub\`)** — consumes KSROP's propagator
  as a dependency; would inherit a generalized-Jₙ capability indirectly if
  and when KSROP adopts it. No direct connection to this repo today.
