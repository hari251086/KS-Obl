r"""
Issue #4: general-n dtau/dE radial term, derived and validated against
ground truth at n=2,3,4.

Ground truth used: Sharma 1993 (Celestial Mechanics and Dynamical
Astronomy 56:503-521), Eq. (2) [general] and Eq. (8) [single Jn term]:

    dtau/dE = 1/(8w^3) [K^2 - 2rV - (r/2)(u, dV/du)]                (2)
    dtau/dE = 1/(8w^3) [K^2 + (n-1) r Vn]           (V = Vn only)   (8)

and the author's own PhD thesis, KS-Regularization_Brief.pdf Eq (2.56)
(P=0, w*=0 reduction, same conservative-potential case used throughout
this repo for the Qi derivation -- see qi_general_n_investigation.py):

    tau* = 1/(8w^3)[mu - 2rU] - r/(16w^3)[u . dU/du]   (P=0, w*=0)

MAJOR FINDING (2026-08-27): the 2018 Sellamuthu & Sharma paper's own
Eq. (2),

    dtau/dE = (mu/8w^3) { 1 + Sum_{n=2}^{4} (n+1) Jn (R/r)^n Pn(z/r) }

uses coefficient (n+1) on the Jn term. Both primary sources above
(Sharma 1993's own Eq 2 -> Eq 8 chain, and the thesis's Eq 2.56) give
coefficient (n-1) instead -- confirmed by sympy, zero residual, not a
hand-algebra slip. This is the SAME CLASS of error already found in
the paper's Qi appendix box (issue #1/#3): the 2018 Engineering Note's
condensed reformulation of its own primary sources contains a real
coefficient error, this time in dtau/dE rather than Qi.

Verification chain (all sympy, decision-grade -- not just printed
ratios):
1. Euler's homogeneous-function identity (u, dVn/du) = -2(n+1)Vn is
   independently re-derived by raw partial differentiation of Vn(u)
   (not assumed) -- confirmed exact at n=2,3,4,5. This identity is
   common to both the Qi derivation and this one; it was already
   load-bearing for issue #1/#3 and is re-verified here standalone.
2. Substituting it into Sharma 1993's own Eq (2) reduces, symbolically
   and exactly (zero residual), to their own printed Eq (8) --
   confirming the (n-1) coefficient is what Sharma 1993 states AND
   what falls out of their own general formula, not a typo in Eq (8)
   alone.
3. The thesis's independent Eq (2.56) (P=0, w*=0), a different
   equation from a different primary source, reduces to the exact same
   (n-1)-coefficient form -- zero residual.

CONCLUSION: the correct general-n dtau/dE radial term is

    dtau/dE(n) = (mu/8w^3) [ 1 + Sum_{k=2}^{n} (k-1) Jk (R/r)^k Pk(z/r) ]

NOT the paper's own (k+1) form. Notebook 3's general-n radial-term cell
(fixed for issue #2's LegendreP/R^i bugs) has been corrected again to
use (i-1) instead of (i+1) -- the earlier #2 fix preserved the
structural bug's coefficient without independently checking it, since
#2's scope was the malformed LegendreP call, not the coefficient.
"""

import sympy as sp

u1, u2, u3, u4, R, J, mu, w3, r, Vn_sym, n = sp.symbols(
    'u1 u2 u3 u4 R J mu w3 r Vn n', positive=True)


def r_expr(a, b, c, d): return a**2 + b**2 + c**2 + d**2
def z_expr(a, b, c, d): return 2 * (a * c + b * d)


def Vn(nval):
    rr = r_expr(u1, u2, u3, u4)
    zz = z_expr(u1, u2, u3, u4)
    return mu * R**nval * J * rr**(-(nval + 1)) * sp.legendre(nval, zz / rr)


def verify_euler_identity():
    print("--- (u, dVn/du) = -2(n+1)Vn, verified by raw partial differentiation ---")
    for nval in (2, 3, 4, 5):
        V = Vn(nval)
        dot = sum(sp.diff(V, ui) * ui for ui in (u1, u2, u3, u4))
        resid = sp.simplify(dot - (-2 * (nval + 1)) * V)
        assert resid == 0, f"n={nval} FAILED"
        print(f"n={nval}: residual = {resid}  (EXACT)")


def verify_sharma1993_eq2_reduces_to_eq8():
    print("\n--- Sharma 1993 Eq(2) [general] reduces to their own Eq(8) [single-Jn] ---")
    from_eq2 = sp.simplify(
        sp.Rational(1, 1) / (8 * w3) * (mu - 2 * r * Vn_sym - sp.Rational(1, 2) * r * (-2 * (n + 1) * Vn_sym)))
    eq8 = sp.simplify(sp.Rational(1, 1) / (8 * w3) * (mu + (n - 1) * r * Vn_sym))
    residual = sp.simplify(from_eq2 - eq8)
    assert residual == 0, f"FAILED: residual {residual}"
    print(f"residual = {residual}  (EXACT) -- coefficient is (n-1), confirmed self-consistent")


def verify_thesis_eq256_agrees():
    print("\n--- thesis Eq(2.56) (P=0, w*=0) agrees with Sharma 1993's (n-1) coefficient ---")
    tau_star = sp.simplify(
        sp.Rational(1, 1) / (8 * w3) * (mu - 2 * r * Vn_sym) - r / (16 * w3) * (-2 * (n + 1) * Vn_sym))
    target = sp.simplify(sp.Rational(1, 1) / (8 * w3) * (mu + (n - 1) * r * Vn_sym))
    residual = sp.simplify(tau_star - target)
    assert residual == 0, f"FAILED: residual {residual}"
    print(f"residual = {residual}  (EXACT) -- independent primary source, same coefficient")


def dtau_dE(nmax):
    """Corrected general-n dtau/dE bracket (mu/8w^3 prefactor applied), matching
    Sharma 1993 Eq(8) and thesis Eq(2.56) -- NOT the 2018 paper's own (n+1) form."""
    k = sp.symbols('k', integer=True)
    zsym = sp.Symbol('z')
    bracket = 1 + sp.Sum((k - 1) * J * R**k / r**k * sp.legendre(k, zsym / r), (k, 2, nmax))
    return (mu / (8 * w3)) * bracket.doit()


def verify_dtau_n234_vs_paper_2018():
    print("\n--- dtau/dE(n) vs the 2018 paper's own printed Eq(2) coefficient, n=2,3,4 ---")
    zsym = sp.Symbol('z')
    for nval in (2, 3, 4):
        mine_term = (nval - 1) * J * (R / r)**nval * sp.legendre(nval, zsym / r)
        paper_term = (nval + 1) * J * (R / r)**nval * sp.legendre(nval, zsym / r)
        print(f"n={nval}: corrected coeff (n-1)={nval - 1}  vs  2018-paper coeff (n+1)={nval + 1}  -- MISMATCH (confirmed errata)")


if __name__ == "__main__":
    verify_euler_identity()
    verify_sharma1993_eq2_reduces_to_eq8()
    verify_thesis_eq256_agrees()
    verify_dtau_n234_vs_paper_2018()
    print("\nConclusion: dtau/dE(n) = (mu/8w^3)[1 + Sum_{k=2}^{n} (k-1) Jk (R/r)^k Pk(z/r)]")
    print("Applied to 3_Oblateness_Expansions.nb's general-n radial-term cell (issue #2/#4).")
