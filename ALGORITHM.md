# ALGORITHM.md — KS-Obl

## 1. Overview

KS-Obl extends the analytical theory of Sellamuthu & Sharma, "Hybrid Orbit
Propagator for Small Spacecraft Using Kustaanheimo–Stiefel Elements" (*J.
Spacecraft and Rockets*, Vol. 55, No. 5, 2018 — hereafter "the paper"), which
gives closed-form Kustaanheimo–Stiefel (KS) regular-element perturbation
equations for Earth's zonal-harmonic oblateness fixed at J₂, J₃, and J₄. This
repo's goal is a **generalized Jₙ** version of that same theory, for
arbitrary zonal-harmonic degree n, derived symbolically in Mathematica and
verified against ground-truth n=2,3,4 results before trusting any higher-n
output — **not** the paper's own published closed forms, which turned out
to contain errors themselves: the Qᵢ appendix box for n≥3, and (found later,
via issue #4) the dτ/dE bracket's own Eq. (2) coefficient — see §9. The
Qᵢ(n) and general-n radial-term defects found by a hand-plus-computer-algebra
review (issues #1–#4) are all fixed and validated against ground truth (zero
symbolic residual at n=3,4, clean-constant shape match at n=2) — and, as of
2026-08-27, confirmed against the actual Mathematica kernel installed on
this machine, not just sympy cross-checks (see §9). The integrated closed
form (#5) is done: τ(E, n) and Δζᵢ(E, n), the general-n Eqs. (8) and (9),
are derived in `4_Oblateness_Integration.nb` along the thesis's Chapter 3
route, verified there with exact symbolic identities, and cross-checked in
Python. Doing so found more errata in the paper's (and thesis's) Eqs. (7)/(9)
and its Λ functions — see §9.

## 2. Problem Statement

The paper's KS regular-element equations of motion, with zonal harmonics up
to degree 4 (its Eqs. 1–3), are:

```
dw/dE  = −(r/8w²)(∂V/∂t) − (1/2w) d/dE(du/dE · Lᵀ P) = 0        (1)
dτ/dE  = (μ/8w³)[1 + Σₙ₌₂⁴ (n+1) Jₙ (R/r)ⁿ Pₙ(z/r)]              (2)  [as printed —
                                                                        coefficient
                                                                        is wrong, see §9]
dαᵢ/dE = Qᵢ sin(E/2);   dβᵢ/dE = Qᵢ cos(E/2)                     (3)
```

where `Pₙ` is the degree-n Legendre polynomial, `z/r = sin δ` (declination),
`u = (u1,u2,u3,u4)` are KS position components with `r = Σuᵢ²` and
`z = 2(u1u3+u2u4)`, and `Qᵢ` is given in closed form for n=2,3,4 in the
paper's appendix. **The problem this repo solves** is deriving the general-n
analogue of Eq. (2)'s bracket and Eq. (3)'s `Qᵢ` — i.e. replacing the fixed
n=2,3,4 sum with a term valid for any n — while remaining exactly consistent
with **ground truth** (Sharma 1993 / the author's thesis) at n=2,3,4, which
is not always the same as the paper's own published expression for that n —
see §9 for both confirmed instances (Qᵢ at n=3,4; the dτ/dE coefficient).
"Correct" means: the general-n formula, evaluated at n=2, 3, or 4, reduces
algebraically (not just numerically) to the verified ground-truth expression
for that n.

## 3. Inputs

Symbolic, not numeric/file-based:

- Physical constants: gravitational parameter μ, Earth equatorial radius R,
  zonal harmonic coefficients J₂, J₃, J₄ (and the general Jₙ family).
- KS position components u1, u2, u3, u4, related to Cartesian (x,y,z) and
  radial distance r via the standard KS transformation
  (r = u1²+u2²+u3²+u4², z = 2(u1u3+u2u4)).
- The regular-element ansatz uᵢ(E) = αᵢ cos(E/2) + βᵢ sin(E/2), E being the
  paper's generalized eccentric anomaly — `\[CapitalEpsilon]` in
  `3_Oblateness_Expansions.nb` (renamed from `g`, issue #12; not plain
  `E`, which collides with Mathematica's built-in Euler's-number
  constant).

## 4. Core Algorithm

The derivation, as currently laid out across the three notebooks:

1. **Potential in Cartesian and KS form** (`1_Oblateness_Expressions.nb`,
   `Vxy[m_]`/`V[m_]`): build the disturbing potential
   V(r,z) = (μ/r) Σₙ Jₙ(R/r)ⁿ Pₙ(z/r), first in (r,z), then re-expressed
   purely in u1..u4 via the KS substitution.
2. **Direct differentiation w.r.t. u** (`DVu1`..`DVu4`): differentiate the KS
   potential term-by-term in u1, u2, u3, u4 (`D[V[i], u1]` etc.), then
   substitute back to (r,z) for readability. This is plain calculus — no
   intermediate identity is assumed, so it is the most trustworthy piece of
   the derivation.
3. **Closed-form Qᵢ via a Legendre-recursion shortcut** (`U2`, `dalfa[m_]`):
   a second, independent attempt at the same Qᵢ quantity, built from the
   standard solid-zonal-harmonic gradient identity (expressing the gradient
   of Rⁿ Jₙ Pₙ(z/r)/rⁿ⁺¹ via Pₙ and Pₙ₊₁) rather than direct differentiation.
   **This was broken; fixed via issues #1/#3 — see §9.** Replaced by the
   validated `Qᵢ(n)` = `Λᵢ` = `(1/(2w²))·[(Vₙ/2)·uᵢ + (r/4)·∂Vₙ/∂uᵢ]`
   formula, derived from the direct-differentiation cells in step 2 rather
   than the Legendre-recursion shortcut.
4. **KS↔Cartesian trig expansion** (`3_Oblateness_Expansions.nb`): substitute
   the regular-element ansatz uᵢ = αᵢcos(g/2)+βᵢsin(g/2) into x, y, z, r and
   reduce to compact multiple-angle trig form via `TrigReduce`, then build
   P₂(z/r) in that form as the concrete J₂ worked example.
5. **General-n radial term** (`3_Oblateness_Expansions.nb`, single cell): the
   only existing attempt at generalizing Eq. (2)'s bracket to arbitrary n.
   **Was malformed and dimensionally incomplete (issue #2); also inherited
   the paper's own wrong `(n+1)` coefficient (issue #4). Both fixed.**
6. **Regression harness** (`2_Oblateness_Verifications.nb`): originally a
   third, independently-written Qᵢ construction (generic `ui`/`uj` rather
   than hardcoded u1/u3), intended as a cross-check of step 3 — but also
   buggy (same defect class as step 3's old `U2`), untouched since
   2021-07-23, and never validated. **Converted (issue #7)** into a
   standing regression harness: re-derives step 3's validated `Q1n[n]`
   independently and diffs it against ground truth for n=2,3,4, asserting
   an exact zero residual. Old construction kept as `dalfa_old`,
   disconnected, for the record.

```mermaid
flowchart TD
    A["Potential V(r,z), V(u)\n(1_Oblateness_Expressions.nb)"] --> B["Direct diff. DVu1..DVu4\nVERIFIED CORRECT (plain calculus)"]
    A --> C["Legendre-recursion shortcut\nU2old / dalfa[m_]\nWAS BROKEN — replaced, issue #1"]
    D["Regular-element ansatz\n(3_Oblateness_Expansions.nb)"] --> E["General-n radial term\nFIXED — issues #2, #4"]
    F["2_Oblateness_Verifications.nb\nregression harness — issue #7 DONE"]
    B -->|"issue #1/#3 — DONE"| G["General-n Qi(n)\nvalidated n=2,3,4"]
    G --> F
    E -->|"issue #4 — DONE"| H["General-n dτ/dE(n)\nvalidated n=2,3,4"]
    G -->|"issue #6 — DONE"| K["RK4/NUM harness\nQi(n)/dtau(n) vs raw ODE\nvalidated n=2..6"]
    H --> K
    H -->|"issue #5 — DONE\n(differentiates back to dτ/dE)"| T["Integrated τ(E,n)\n(paper Eq. 8 analogue)\nvalidated n=2..6"]
    G -->|"issue #5 — DONE\n(4_Oblateness_Integration.nb)"| I["Integrated Δζi(E,n)\n(paper Eq. 9 analogue)\nexact checks, any n"]
```

## 5. Key Equations / Physics

- **Disturbing potential**: V(r,z) = (μ/r) Σₙ Jₙ(R/r)ⁿ Pₙ(z/r), z/r = sin δ.
- **Paper's Qᵢ, n=2 term (J₂), the ground-truth this repo checks against**
  (paper appendix, i=1, k=i+2=3):
  ```
  Qᵢ|_J2 = (μ/8w²) · 2J₂R²/r³ · [ uᵢ(1 − 6z²/r²) + u_{i+2}(3z/r) ]
  ```
- **Notebook's competing construction** (`U2`, transcribed verbatim from
  `1_Oblateness_Expressions.nb`):
  ```
  U2(n) = uᵢ·((n+1)Pₙ₊₁(z/r)·r·z − Pₙ(z/r)·(r²+z²))
        + u_{i+2}·((n+1)·(Pₙ₊₁(z/r)·r² − Pₙ(z/r)·r·z))

  dalfa[m] = μ/(2(r²−z²)) · Σₙ₌₂ᵐ [Rⁿ Jₙ/r^(n+1) · U2(n)] / (2w²)
  ```
  Expanded at n=2 and compared term-by-term to Qᵢ|_J2 above (sympy, exact
  symbolic simplification — not a numeric fit): the `u_{i+2}` coefficient
  comes out with the **exact opposite sign** (ratio ≡ −1, no residual r,z
  dependence); repeating at n=3 (J₃) gives ratio ≡ −3, again an exact
  constant — a systematic pattern, not a one-off typo. The `uᵢ` coefficient
  is worse: it retains an uncancelled `(r²−z²)` denominator and does not
  match the paper's polynomial at all, even up to a sign or scale factor.
  Numeric spot-check (r=2, z=0.3, u1=1.1, u3=0.7, R=μ=J=w=1): notebook gives
  0.003494 at n=2 vs. the paper's 0.039578; 0.021543 at n=3 vs. 0.0000127.
- **General-n integrated forms** (issue #5, `4_Oblateness_Integration.nb`),
  for one Jₙ term, with x = z/r, PI(x) = −nPₙ(x) − xPₙ′(x), PK(x) = Pₙ′(x)
  and 𝔅ₚ(X) = Σₘ Xₘ Λₚ^{m0} + Σₘ Yₘ Λₚ^{m1} for an array X = {X, Y}:
  ```
  Qᵢ      = μJₙRⁿ/(4w²r^(n+1)) · [ PI(x) uᵢ + PK(x) u_k ],      k = i+2 (u5=u1, u6=u2)
  Δζᵢ(E)  = μJₙRⁿ/(8w²a^(n+1)) · Σ_d [ PI_d 𝔅_(n+1+d)(q⁽ⁱ⁾A1^d) + PK_d 𝔅_(n+1+d)(q⁽ᵏ⁾A1^d) ]
  τ(E)    = μ/(8w³) · [ E + (n−1) Jₙ (R/a)ⁿ Σ_d P_(n,d) 𝔅_(n+d)(A1^d) ]
  ```
  PI_d, PK_d, P_(n,d) are the coefficients of x^d. Δαᵢ = [Δζᵢ] from E₀ to E₁
  with the sin(E/2) q-triples (βᵢ, −βᵢ, αᵢ); Δβᵢ = −[Δζᵢ] with the cos(E/2)
  triples (αᵢ, αᵢ, βᵢ). At n = 2, 3, 4 these are thesis 3.9–3.10 with the
  errata of §9 corrected.

## 6. Outputs

Symbolic closed-form expressions only — no file output exists. The output
is a general-n analogue of the paper's Eqs. (6)–(9): Qᵢ(n), dτ/dE(n), and
the integrated τ(E, n) and Δζᵢ(E, n) (`tauJ[n]`, `zetaJ[n]` in
`4_Oblateness_Integration.nb`; `tau_term(n)`, `zeta_term(n)` in
`analysis/tau_zeta_general_n_investigation.py`). They reduce to the paper's
n = 2, 3, 4 expressions once the paper's errata (§9) are corrected.

## 7. Complexity & Performance

Not applicable in the runtime sense — this is symbolic algebra, not a
numerical pipeline, and the shared `GitHub\CLAUDE.md` 4-core cap has nothing
to bound here (Mathematica kernel evaluation is single-threaded for these
derivations). **Fixed (issues #8, #9, 2026-08-27)**, previously worth
noting for whoever next opened these notebooks: nested `FullSimplify`
calls on sub-terms that were simplified again after being summed
(`1_Oblateness_Expressions.nb`, `uDV[i_]`) now build the raw sum once and
simplify once; the same `FullSimplify[TrigReduce[...]]` re-evaluated
three times under two variable names (`3_Oblateness_Expansions.nb`)
collapsed to a single `U2KS`; and the one `TrigExpand` cell whose output
grew past Mathematica's own front-end size limit (`OutputSizeLimit\`Skeleton`
markers in the saved `.nb`) was swapped to the otherwise consistently-used
`TrigReduce`, which stays compact. Headless, `tools/run_notebook.wls`
evaluates notebook 2 in 2 s and notebook 4 in about 75 s (70 s of it in
section 9's 120-digit multi-step run), with the kernel held to one thread.
Notebook 4 is generated by `tools/gen_nb4.py`.

## 8. Validation & Accuracy

Verification exists at three levels now: the original one-time manual pass
(the paper's Qᵢ formula extracted from the PDF's embedded text layer, not
re-OCR'd, then each notebook's generalized-n formula expanded symbolically
with sympy and compared term-by-term against ground truth — this is what
surfaced the defects in §9); the `analysis/*.py` sympy scripts, which make
that check repeatable and assert-based (issues #3, #4); and — **issue #7,
done** — `2_Oblateness_Verifications.nb` itself is now a standing,
re-runnable regression harness inside Mathematica, not just Python, so a
future change to the formula can't silently regress without a check
somewhere flagging it. `analysis/num_harness_general_n.py` (issue #6, done)
adds actual numerical integration on top of the symbolic checks — comparing
the raw regularized ODE against the Qᵢ(n)/dτ(n) system directly (~1e-11
agreement, n=2..6). Issue #5's closed forms are checked exactly in
`4_Oblateness_Integration.nb` and cross-checked in Python against direct
quadrature of Qᵢ(n) sin(E/2) and −Qᵢ(n) cos(E/2) (§9). The paper's own
Eq. (10) bilinear-relation check is in notebook 4, section 9: exact for the
structure (B is kept to first order for any n and any coefficients), and
run on the paper's multi-step trajectory with J₂–J₄ (|B| below 5e-9 km over
five revolutions). Because it holds for any coefficients, it cannot check
the coefficients of Eq. (9); the term-by-term comparison does that.
Notebook 2 was last re-run on 2026-12-06 (headless, residual 0 at n = 2, 3,
4). The FORTRAN code was checked by running its `delab` against direct
quadrature of the first-order integrands (§9, README §6).

## 9. Known Limitations

**The Qᵢ(n) and general-n radial-term defects are fixed (issues #1–#4).**
Three confirmed defects, all found by symbolic cross-check against
ground truth (not by inspection alone), have been corrected and
validated:

- ~~**`dalfa[m_]`/`U2` (1_Oblateness_Expressions.nb) does not reduce to the
  paper's Qᵢ at n=2 or n=3.**~~ **Fixed (issues #1, #3).** The `u_{i+2}`
  branch had an exact, r/z-independent sign flip (constant ratio −1 at
  n=2, −3 at n=3); the `uᵢ` branch was structurally wrong (uncancelled
  `(r²−z²)`, wrong-degree polynomial). Replaced with the validated
  `Qᵢ(n) = Λᵢ = (1/(2w²))·[(Vₙ/2)·uᵢ + (r/4)·∂Vₙ/∂uᵢ]` formula, rebuilt
  from the `DVu1`..`DVu4` direct-differentiation cells rather than the
  Legendre-recursion shortcut, and applied to notebook 1's `dalfa[m_]`
  (old construction kept as `U2old`, disconnected, for the record).
  Formally verified (`analysis/qi_general_n_investigation.py`,
  `verify_Qi_n234()`, assert-based): **not** against the 2018 paper's own
  n=3,4 closed forms (which finding 8 in that script proved are
  themselves wrong — n=3 missing a factor of 3, n=4 a genuine shape
  error), but against Sharma 1993's original Eq(11)/(12) (zero symbolic
  residual at n=3,4) and the bulletproof FORTRAN-sourced (`AJ234n.F`)
  target at n=2 (clean-constant shape match). **Then confirmed against
  the actual Mathematica 10.0 kernel (2026-08-27)** — found installed
  locally, extracted the real cell content via `Get[]`, and verified
  `Q1n[2]`, `Q1n[3]`, `Q1n[4]` all reduce exactly to 0 against ground
  truth. That run also caught a genuine (if non-fatal) implementation
  gap: `DVu1n[n_]`/`Vnrz[n_]` originally differentiated the u1..u4-native
  `Vn[n]` directly, and for concrete integer n `LegendreP`'s
  auto-expansion broke the `ksToRZ` substitution pattern before it could
  match — the formula was still correct (confirmed via constrained
  `FullSimplify` and a numeric spot-check), but a naive `Simplify` check
  showed a misleadingly large nonzero result. Fixed via the S,Z-placeholder
  chain-rule pattern notebook 2 already used; clean 0 via plain `Simplify`
  now. Both issue #1 and #3 are closed.
- ~~**The general-n radial term (3_Oblateness_Expansions.nb) is malformed
  and incomplete.**~~ **Fixed (issue #2), then amended (issue #4).**
  `LegendreP[z/r, {i,2,n}]` had the `Sum`'s own iterator pasted into the
  wrong argument slot and was missing the `R^i` equatorial-radius factor
  — fixed in #2 to `1 + Sum[(i+1)*J[i]*R^i/r^i*LegendreP[i, z/r], {i,2,n}]`,
  matching the 2018 paper's own Eq. (2) exactly. Issue #4's independent
  ground-truth validation then found the paper's own `(n+1)` coefficient
  is itself wrong: Sharma 1993's Eq(2)→Eq(8) chain and the thesis's
  Eq(2.56) both reduce, symbolically and exactly (zero residual), to
  coefficient `(n-1)` instead — the same class of error as the Qᵢ
  appendix-box errata above, this time in dτ/dE. Cell now reads
  `1 + Sum[(i-1)*J[i]*R^i/r^i*LegendreP[i, z/r], {i,2,n}]`. Full
  derivation: `analysis/dtau_general_n_investigation.py`. **Confirmed
  against the actual Mathematica 10.0 kernel (2026-08-27)**: extracted
  the cell directly from the file, evaluated it, matches
  `(k-1)*J[k]*(R/r)^k*P_k(z/r)` per degree exactly, 0 residual at
  n=2,3,4. Issues #2 and #4 (like #3) are both closed.
- ~~**`2_Oblateness_Verifications.nb`'s alternate Qᵢ construction is also
  unvalidated**~~ **Resolved (issue #7).** It likewise retained an
  uncancelled `(r²−z²)` term, same defect class as the old `U2`. Converted
  into a standing regression harness (kept as `dalfa_old`, disconnected,
  for the record) that re-derives the validated `Q1n[n]` independently and
  diffs it against ground truth at n=2,3,4 — zero residual, sympy-verified
  fresh outside the notebook too.
- **Integrated closed form: done (issue #5, 2026-12-05).**
  `4_Oblateness_Integration.nb` derives τ(E, n) and Δζᵢ(E, n), the general
  forms of the paper's Eqs. (8)–(9) (thesis 3.9–3.10), with the 2018
  paper, the thesis (Ch. 3) and `AJ234n.F` as the baseline:
  - Route (thesis Ch. 3): Qᵢ and τ′ from the potential (thesis 2.56, 2.59,
    3.1, 3.4); Qᵢ = cI·uᵢ + cK·u_k with cI, cK ∝ PI(x) = −nPₙ − xPₙ′ and
    PK(x) = Pₙ′, x = z/r; r = aΦ and z/r = A1/Φ (3.5); uᵢ sin(E/2),
    uᵢ cos(E/2) as ½(q₀ + q₁ cos E + q₂ sin E) (3.8); each degree d becomes
    a numerator q·A1^d (or A1^d for τ) over Φ^(n+1+d) (Φ^(n+d)), reduced
    to the basis {cos^m E} ∪ {sin E cos^m E} and integrated with Λ (§5).
  - The paper's A, B, C, D, F tables are one rule: multiplying an array by
    t₀ + t₁ cos E + t₂ sin E gives X′ₘ = t₀Xₘ + t₁Xₘ₋₁ + t₂(Yₘ − Yₘ₋₂),
    Y′ₘ = t₀Yₘ + t₁Yₘ₋₁ + t₂Xₘ, with (A00, A01, A02) or the q-triple. It
    generates every higher array (G = q·A1⁵, H = q·A1⁶, ...).
  - Exact checks in the notebook: each Λ recursion step holds for symbolic
    p and m (so every Λ it produces is right, by induction); d/dE of τ and
    Δζᵢ equals the integrands identically for n = 2–8; every Λ needed up to
    n = 8 (p ≤ 17) is reached by the recursion. The sympy script
    (`zeta_term(n)`, Stages 7–10) agrees, and its finite steps match
    quadrature of Qᵢ(n) sin(E/2), −Qᵢ(n) cos(E/2) differentiated from the
    potential to below 6e-44 (50 digits), n = 2–6.
  - Errata found against the derivation (each shown in the notebook):
    thesis 3.7 and 3.10 (paper Eqs. 7, 9) are twice the true value, since
    the ½ of thesis 3.8 was dropped; 3.10 also has C⁽ⁱ⁾ for C⁽ᵏ⁾ at J₂,
    +q⁽ᵏ⁾ for −q⁽ᵏ⁾ at J₃, and +70F, −30C for −70F, −15C at J₄, all of
    which disagree with its own 3.7; the printed Λₚ⁰⁰ recursion has
    (p−1)√(1−e²) where (p−1)(1−e²) belongs (it fails its step check);
    A30 is printed as A00A21 + A02A24 instead of A00A20 + A02A24; and
    tan⁻¹(… tan((E−σ)/2)) in Λ₁ drops by π at every apocentre, so a step
    across one was wrong (by 45–89% in the sympy checks) until a branch
    term π·⌊(E−σ+π)/2π⌋ was added. That fix also applies to τ(E, n).
    Thesis 3.9 (paper Eq. 8) is right and uses (n−1). Thesis 2.60,
    t = τ − (u·u*)/w with u* = du/dE, is right and is the time relation
    used with the closed form. Thesis 2.50–2.51 use the energy ℰ with the
    sign opposite to 2.53 (w² = −ℰ/2). With 2.53's sign, 2.50 reads
    τ = t − (u·u′)/ℰ, u′ = du/ds.
  - `AJ234n.F` (2018-01-09 version): equal to the derivation at J₂ and
    J₃, including the ½ that 3.7 dropped; at J₄ it implements the printed
    J₄ Qᵢ of thesis 3.4 (issue #1), so its B, D, F terms are half and its F
    term has the wrong sign. Its τ terms have thesis 3.9's coefficients.
    Its coding slips, each confirmed on 2026-12-06 by running `delab`
    against direct quadrature on its own geometry (README §6):
    - J₃: t7 pairs q₁ with Λ⁰¹ and q₂ with Λ¹⁰ (swapped), and AL40(8)
      (Λ₇⁴⁰, used in t5) is never set.
    - J₄: AL10(10) and AL20(10) (Λ₉¹⁰ and Λ₉²⁰, used in t8) are never set.
    - J₃ τ: the −3 term multiplies A1² (a10…a14) instead of A1.
    - τ terms: ttao, ttao2, ttao3 are stored at index `kk`, which `delab`
      never sets. gfortran's build of the original crashes there. The
      2018 run's times match a run with the τ sums dropped to within
      0.02 s, against 0.88 s with them kept, so that run had no τ
      correction.
    - A zeroing loop over i = 1–6 writes past the 4-row arrays, including
      the caller's DALFA or DBETA.
    - Driver: a is not reset between its single-step runs, so each run
      after the first started from the previous run's final osculating a
      (up to 14 km off).

    After the fixes it matches quadrature to 1e-12 (J₂), 5e-12 (J₃),
    7e-10 (J₄) and to 3e-14, 3e-12, 1e-10 for the τ terms at e = 0.2. A
    corrected copy (`AJ234n_corrected.F`, eight fixes, not in this repo)
    sits beside the original. An earlier copy (2017-08-19) lacks the `ANG`
    correction, so its Λ₁ has the wrong sign.
  - The paper's Eq. (10) check (notebook 4, section 9). B := α₄β₁ − α₃β₂ +
    α₂β₃ − α₁β₄ = bil(α, β), where bil is the KS bilinear form, and
    bil(u, u′) = wB, so B = 0 is the bilinear relation. Exact results:
    - Along the exact equations, dB/dE = bil(Q, u). That is 0 for
      Qᵢ = cI·uᵢ + cK·u_k whatever cI and cK are, so for every n; it was
      checked from thesis 2.59 for n = 2–8.
    - After a closed-form step, B(α + Δα, β + Δβ) = B + B1 + bil(Δα, Δβ).
      The first-order part B1 = bil(Δα, β) + bil(α, Δβ) is identically 0
      for Δζᵢ(E, n), n = 2–8, with every Λ and A left free. It is also 0
      for any coefficients that are common to all i and to α and β, because
      each q-slot cancels on its own.
    - Every version of Eq. (9) has that shape: the derivation, thesis 3.10
      as printed, and `AJ234n.F`, whose `delab` returns DALFA and DBETA from
      the same coefficients with the two triples. So none of the errata
      above changes B at first order, and Eq. (10) cannot detect them.
    - With β′ = +Qᵢ cos(E/2), as paper Eq. (3) prints it, B1 = 2c₂B + 2d₂K
      (K = α₂β₁ − α₁β₂ + α₄β₃ − α₃β₄). That is not 0 even when B = 0, so
      Eq. (10) would catch that sign.

    On the paper's multi-step run (Table 1 constants; Table 2 cases A and
    B at perigee, so E₀ = 0; J₂–J₄; 1° steps from the latest elements;
    1800 steps), with each step's geometry taken exactly from its starting
    elements:
    - |B| stays below 3.0e-9 km (A) and 4.6e-9 km (B).
    - B at the end of each revolution changes by about +1.8e-11 km (A) and
      −3.8e-11 km (B).
    - B − B₀ equals the sum of bil(Δα, Δβ) over the steps to 129 digits.
    - The runs at 120 and 80 digits (fixed precision) agree to 77 digits
      or more.
    - The paper quotes B ~ 1e-7 for its solution, run not stated.
  - Not done: the precision of the Λ recursion (which divides by e and,
    removably, by φ) for near-circular orbits in double precision. One
    data point from `AJ234n.F`, which builds the Λ from differences divided
    by eᵐ: at e = 0.0016 two builds of the same source (gfortran -O0 and
    -O2) differ by up to 0.14 km and 0.02 s over its single steps.
  - History: τ(E, n) was built in the sympy script on 2026-08-31; its
    n = 4 and n = 2–6 checks first ran on 2026-12-05 (unbound ξ, η, γ, φ,
    double-precision inputs and a `lambdify` memory error fixed).
- ~~**No numerical validation of any kind**~~ **Done at the differential
  level (issue #6).** `analysis/num_harness_general_n.py` numerically
  integrates two exactly-equivalent formulations of the same physics —
  the raw regularized `u_i'' + u_i/4 = ...` ODE (thesis Eq 2.55),
  independent of Qᵢ(n)/dτ(n); and the Qᵢ(n)/dτ(n) variation-of-parameters
  system — and confirms they agree to ~1e-11 relative error (scipy RK45,
  rtol=1e-12) for **n=2,3,4,5,6**, including n=5,6 where no published
  ground truth exists anywhere. This validates the differential-level
  formulas directly; it is not the paper's own bilinear-relation/Eq.(10)
  check on an *integrated* trajectory, which is now in notebook 4,
  section 9 (see #5 above). Two setup bugs were found and fixed along the way (not in the
  validated formulas): `w` is not a free parameter — it must satisfy
  `w² = (μ - r·Vₙ)/(2r + 8|u*|²)`, tying it to the chosen `(u0,u0*)`; and
  the first-choice initial condition produced a genuine near-collision
  trajectory once the Jₙ force was added, fixed with an orthogonal
  `u0·u0*=0` pair.
- ~~**Notebook cleanup: dedup, naming collisions, a blown-up cell,
  the unrelated lunar block, `g`→`E`, `PowerExpand` safety**~~
  **All fixed (issues #8–#13, 2026-08-27).** See §7 (dedup/blowup, #8/#9);
  §4 step 6 and §5's identifier list (naming, #10; lunar/tesseral split,
  #11). Notebook 3's independent variable is now `\[CapitalEpsilon]`, not
  `g` (#12, matching the paper's E without colliding with Mathematica's
  built-in Euler's-number constant). Every `PowerExpand` call in
  notebook 1 is now wrapped in `Assuming[zrAssumptions, ...]` (#13)
  instead of leaving the r>0/-r≤z≤r positivity assumption implicit. All
  structural/cosmetic — not new mathematical claims — closed without
  waiting on Mathematica-kernel confirmation, which #1/#2 got separately
  (see below).
- **Issues #1, #2 confirmed against the real Mathematica kernel
  (2026-08-27), then closed.** Mathematica 10.0 turned out to be
  installed locally on this machine; `NotebookEvaluate` needs a running
  FrontEnd this headless setup doesn't have, but `Get["file.nb"]` parses
  a notebook directly into its `Notebook[{Cell[...],...}]` expression
  (itself a free syntax-validity check), and extracting+evaluating an
  `"Input"` cell's `BoxData` via `ToExpression[boxes, StandardForm, HoldComplete]`
  reproduces exactly what Shift+Enter does. Confirmed #1's `Q1n[n]` and
  #2's general-n radial term both correct this way — see the two bullets
  above for detail, including the `DVu1n`/`Vnrz` implementation gap this
  run surfaced and fixed.
- Full defect writeup, sympy evidence, and the associated performance/
  structure findings are also captured in issues #1–#13 on this repo's
  tracker (all filed 2026-07-26; all closed as of 2026-12-05).

## 10. Dependencies

- **Source paper**: Sellamuthu & Sharma 2018 (DOI 10.2514/1.A34076) — the
  n=2,3,4 closed forms this project generalizes and validates against.
  Related lineage: Saji/Sellamuthu/Sharma (J2 short-term predictions) and
  Smibi/Sellamuthu/Sharma (J2 via eccentric anomaly) — same author group,
  same underlying KS methodology.
- **`KSROP` (sibling repo under `GitHub\`)** — production Fortran
  implementation of the fixed J₂–J₄ theory this repo generalizes
  (`src/Legendre.F` embeds the same Burkardt `p_polynomial_value` Legendre
  routine used conceptually here). No code is shared between the two repos
  today; a validated general-n result here would be the natural candidate
  for a future KSROP port.
- Mathematica (notebooks last saved from versions 10.0 and 13.2) or Wolfram
  Engine — the only toolchain dependency; no package manifest exists since
  there is no compiled/interpreted code.
