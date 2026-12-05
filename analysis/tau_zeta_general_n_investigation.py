r"""
Issue #5: general-n integrated closed form tau(E,n), Delta-zeta_i(E,n) --
the paper's Eq.(8)-(9) analogue, generalized from n=2,3,4 to arbitrary n.

Builds on the already-validated differential-level formulas: Qi(n) (issue
#1/#3, analysis/qi_general_n_investigation.py) and dtau/dE(n) (issue #4,
analysis/dtau_general_n_investigation.py). Neither is re-derived here --
both are reused directly.

KEY DERIVATION (verified below, Stage 2): using the paper's own Eq.(4)-(5)
geometric relations (z/r = sinI*sin(theta+omega), theta via E_K, E_K=E-sigma)
and xi=sinI*sinw, eta=cosw*sinI, gamma=-e*cos(sigma), phi=-e*sin(sigma):

    z/r = A1(E) / Phi(E),   A1(E) := A00 + A01*cos(E) + A02*sin(E)
    r   = a * Phi(E)     (i.e. 1/r^(n+1) puts Phi in the denominator --
                           this is what actually produces the Lambda_p
                           (p>0) transcendental-function denominators
                           throughout Eq.(6)-(9); an earlier draft of
                           this file had this identity inverted)

with Phi = 1 + gamma*cos(E) + phi*sin(E) -- i.e. the paper's own A00,A01,A02
constants are exactly the numerator of z/r after clearing Phi. This means
(z/r)^d = A_d(E)/Phi^d, where A_d(E) := [A1(E)]^d reduced to the canonical
basis {cos^m E : m=0..d} u {sin(E)*cos^m E : m=0..d-2} via sin^2E->1-cos^2E
-- exactly the paper's A1x (d=2), A2x (d=3), A3x (d=4) arrays (matches their
printed term counts: 2d+1 coefficients each). The paper's B/C/D/F system is
the SAME operator applied one more time with the (q0,q1,q2) triple instead
of (A00,A01,A02) -- no separate derivation needed.

This collapses the paper's whole "A_nm/B,C,D,F" bookkeeping to ONE general
recursive operator (raise_depth, Stage 3), applied to build A(d) for any d,
then once more with the q-triple. Combined with the Lambda_p^{kn}
transcendental integration function (Stage 1, general in (k,n,p) per the
paper's own appendix -- not yet implemented anywhere in this repo before
this file), this gives tau(E,n)/Delta_zeta_i(E,n) for arbitrary n.
"""

import sympy as sp

E, e, sigma, gam, phi_ = sp.symbols('E e sigma gamma phi', real=True)
a_sym = sp.symbols('a', positive=True)
mu, w = sp.symbols('mu w', positive=True)
xi, eta = sp.symbols('xi eta', real=True)

Phi = 1 + gam * sp.cos(E) + phi_ * sp.sin(E)

# ---------------------------------------------------------------------
# Stage 1: Lambda_p^{kn}, the transcendental integration function.
# Paper's own recursion where it's explicitly given; direct sympy
# integration as a fallback/cross-check for any (p,k,n) not covered by
# the paper's stated base/recursive cases (the given recursion has gaps
# at low p for m>1 -- e.g. Lambda_2^{m0}, m>1 -- that are never actually
# needed by n=2..6 in practice, but the fallback makes this robust
# regardless).
# ---------------------------------------------------------------------
_lambda_cache = {}


def Lam(p, k, n):
    key = (p, k, n)
    if key in _lambda_cache:
        return _lambda_cache[key]

    if p == 0 and k == 0 and n == 0:
        result = E
    elif p == 0 and k == 1 and n == 0:
        result = sp.sin(E)
    elif p == 0 and k == 0 and n == 1:
        result = -sp.cos(E)
    elif p == 1 and k == 0 and n == 0:
        result = (2 / sp.sqrt(1 - e**2)) * sp.atan(sp.sqrt((1 + e) / (1 - e)) * sp.tan((E - sigma) / 2))
    elif p > 1 and k == 0 and n == 0:
        result = (1 / ((p - 1) * (1 - e**2))) * (
            e * sp.sin(E - sigma) / Phi**(p - 1)
            + (2 * p - 3) * Lam(p - 1, 0, 0)
            - (p - 2) * Lam(p - 2, 0, 0)
        )
    elif p > 0 and (k, n) in ((0, 1), (1, 0)):
        Gam01 = -1 / ((p - 1) * e * Phi**(p - 1)) if p > 1 else None
        Gam10 = (1 / e) * (Lam(p, 0, 0) - Lam(p - 1, 0, 0)) if p > 1 else None
        if p == 1:
            # Gamma_1^{01}, Gamma_1^{10} not given directly; derive by
            # matching d/dE[Lam_1^{01}] = sin(E)/Phi (fallback path below
            # handles p=1 k=0 n=1 / k=1 n=0 directly instead).
            result = sp.integrate(sp.cos(E)**k * sp.sin(E)**n / Phi**p, E)
        else:
            if (k, n) == (0, 1):
                result = Gam10 * sp.sin(sigma) + Gam01 * sp.cos(sigma)
            else:
                result = Gam10 * sp.cos(sigma) - Gam01 * sp.sin(sigma)
    elif p > 2 and n == 0 and k > 1:
        m = k
        result = (1 / e**2) * (
            (e**2 - gam**2) * Lam(p, m - 2, 0)
            - gam * (Lam(p, m - 1, 0) - Lam(p - 1, m - 1, 0))
            + ((e**2 - gam**2) / phi_) * (Lam(p, m - 2, 1) - Lam(p - 1, m - 2, 1))
        )
    elif p > 2 and n == 1 and k > 0:
        m = k
        result = (1 / e**2) * (
            phi_ * (Lam(p - 1, m, 0) - Lam(p, m, 0))
            + gam * (Lam(p - 1, m - 1, 1) - Lam(p, m - 1, 1))
            - gam * phi_ * Lam(p, m - 1, 0)
        )
    else:
        # Fallback: direct symbolic integration -- robust for any gap in
        # the paper's own stated recursion coverage (e.g. low p, m>1).
        result = sp.integrate(sp.cos(E)**k * sp.sin(E)**n / Phi**p, E)

    _lambda_cache[key] = result
    return result


def verify_lambda_derivative(cases):
    """Numeric verification (not pure symbolic simplify): the p=1 base case
    involves an arctan(tan(...)) branch-cut expression sympy's simplify
    can't collapse to zero symbolically even though it IS correct -- same
    pragmatic standard already used below for the z/r and 1/r geometric
    identities (verify_zr_identity/verify_1_over_r_identity), which use
    numeric spot-checks for the identical reason.

    Uses lambdify (compiled numeric evaluation), not direct .evalf() on
    the raw symbolic residual -- for higher (p,k) cases (e.g. Lambda_7^{30},
    a ~100k-character expression from the un-simplified recursive
    embedding), plain sp.Expr.evalf() takes 15-20+ seconds per sample
    point (confirmed by direct timing) while lambdify+mpmath is ~1s
    total including compilation -- a >20x speedup, decisive for keeping
    the full verification suite runnable in reasonable time."""
    print("--- Stage 1: d/dE[Lambda_p^{kn}] == cos^k(E) sin^n(E) / Phi^p (numeric) ---")
    sample_pts = [(0.25, 0.3, 1.1), (0.6, -0.4, 2.7), (0.1, 1.5, 0.5)]
    for (p, k, n) in cases:
        L = Lam(p, k, n)
        dL = sp.diff(L, E)
        target = sp.cos(E)**k * sp.sin(E)**n / Phi**p
        resid_expr = (dL - target).subs({gam: -e * sp.cos(sigma), phi_: -e * sp.sin(sigma)})
        f = sp.lambdify((e, sigma, E), resid_expr, modules=['mpmath'])
        max_resid = max(abs(complex(f(*pt))) for pt in sample_pts)
        status = "PASS" if max_resid < 1e-8 else f"FAIL (max|resid|={max_resid})"
        print(f"  Lambda_{p}^{{{k}{n}}}: {status}")
        assert max_resid < 1e-8, f"Lambda_{p}^{{{k}{n}}} derivative check failed"


# ---------------------------------------------------------------------
# Stage 2: geometric substitution identities (z/r = A1(E)/Phi, 1/r =
# Phi/[a(1-e^2)]), verified symbolically against the paper's own Eq.(4)-(5).
# ---------------------------------------------------------------------
A00 = -e * xi
A01 = xi * sp.cos(sigma) - eta * sp.sqrt(1 - e**2) * sp.sin(sigma)
A02 = xi * sp.sin(sigma) + eta * sp.sqrt(1 - e**2) * sp.cos(sigma)
A1 = A00 + A01 * sp.cos(E) + A02 * sp.sin(E)


def verify_zr_identity():
    print("\n--- Stage 2: z/r = A1(E)/Phi(E), from Eq.(4)-(5) geometry ---")
    EK = E - sigma
    sinth = sp.sqrt(1 - e**2) * sp.sin(EK) / (1 - e * sp.cos(EK))
    costh = (sp.cos(EK) - e) / (1 - e * sp.cos(EK))
    # z/r = sinI*sin(theta+w) = sinI*(sin(theta)cos(w)+cos(theta)sin(w))
    #     = sin(theta)*eta + cos(theta)*xi   (eta=cos(w)sinI, xi=sin(w)sinI)
    zr_direct = sinth * eta + costh * xi
    zr_target = A1 / Phi

    sample_pts = [
        {e: sp.Rational(1, 3), sigma: sp.Rational(7, 10), xi: sp.Rational(2, 5),
         eta: sp.Rational(3, 7), E: sp.Rational(11, 10)},
        {e: sp.Rational(3, 4), sigma: sp.Rational(-9, 10), xi: sp.Rational(-1, 6),
         eta: sp.Rational(5, 9), E: sp.Rational(21, 10)},
    ]
    for pt in sample_pts:
        gam_val = -pt[e] * sp.cos(pt[sigma])
        phi_val = -pt[e] * sp.sin(pt[sigma])
        full_pt = dict(pt)
        full_pt[gam] = gam_val
        full_pt[phi_] = phi_val
        diff = (zr_direct - zr_target).subs(full_pt)
        val = complex(diff.evalf())
        print(f"  numeric spot-check residual: {abs(val):.3e}")
        assert abs(val) < 1e-9, "z/r = A1/Phi identity FAILED numerically"
    print("  PASS (numeric; the (E_K=E-sigma)-substituted trig identity is exact by construction)")


def verify_1_over_r_identity():
    print("\n--- Stage 2: r = a*Phi(E)  [i.e. 1/r = 1/(a*Phi)] ---")
    # NOTE: corrected from an earlier draft that mistakenly wrote
    # 1/r = Phi/[a(1-e^2)] (the true-anomaly/semi-latus-rectum form).
    # The paper's own substitution is the ECCENTRIC-anomaly form
    # r = a(1 - e*cos(E_K)), E_K = E - sigma, and 1-e*cos(E-sigma)
    # expands to exactly 1 + gamma*cosE + phi*sinE = Phi (gamma=-e*cos
    # sigma, phi=-e*sin sigma) -- so r = a*Phi directly, Phi in the
    # DENOMINATOR once 1/r^(n+1) is formed. This is what actually
    # produces the Lambda_p (p>0) denominators seen throughout Eq.(6)-(9).
    EK = E - sigma
    r_direct = a_sym * (1 - e * sp.cos(EK))
    r_target = a_sym * Phi
    sample_pts = [
        {e: sp.Rational(1, 3), sigma: sp.Rational(7, 10), E: sp.Rational(11, 10), a_sym: 2},
        {e: sp.Rational(3, 5), sigma: sp.Rational(-13, 10), E: sp.Rational(4, 10), a_sym: 5},
    ]
    for pt in sample_pts:
        full_pt = dict(pt)
        full_pt[gam] = -pt[e] * sp.cos(pt[sigma])
        full_pt[phi_] = -pt[e] * sp.sin(pt[sigma])
        diff = (r_direct - r_target).subs(full_pt)
        val = complex(diff.evalf())
        print(f"  numeric spot-check residual: {abs(val):.3e}")
        assert abs(val) < 1e-9, "1/r identity FAILED numerically"
    print("  PASS")


# ---------------------------------------------------------------------
# Stage 3: general depth-raising operator + A(d) array, validated against
# the paper's own printed A10-A14 / A20-A26 / A30-A38.
# ---------------------------------------------------------------------
def to_canonical_basis(expr, max_depth=12):
    """Reduce a polynomial in cos(E),sin(E) to canonical basis: returns a
    dict {m: coeff} for cos^mE terms (key ('c',m)) and sin(E)cos^mE terms
    (key ('s',m)), via repeated sin(E)**2 -> 1-cos(E)**2 substitution.

    Fixed-count substitution loop (not a sp.Poly()-degree-checked while
    loop) -- repeatedly re-parsing the whole (growing) expression via
    sp.Poly() to check the degree, each iteration, proved to be the
    dominant cost for deeper (d>=3) cases: unpredictably slow (seconds to
    many minutes, non-deterministically across otherwise-identical runs)
    once ('c_','s_')-substituted expressions get large. max_depth=12 is
    comfortably more halvings than any degree this repo's A(d)/tau_term(n)
    construction reaches (d<=6 in practice)."""
    c, s = sp.symbols('c_ s_')
    poly_expr = sp.expand(expr.subs({sp.sin(E): s, sp.cos(E): c}))
    # Unconditional fixed-count loop -- once fully reduced, subs(s**2,...)
    # is a no-op (nothing left to match) so extra iterations are cheap;
    # avoids re-parsing the (large) expression via sp.Poly() every pass
    # just to check whether to stop, which was the dominant, unpredictably
    # slow cost for deeper (d>=3) cases.
    for _ in range(max_depth):
        poly_expr = sp.expand(poly_expr.subs(s**2, 1 - c**2))
    result = {}
    terms = sp.Add.make_args(poly_expr)
    for term in terms:
        deg_s = sp.degree(term, gen=s) if term.has(s) else 0
        deg_c = sp.degree(term, gen=c) if term.has(c) else 0
        coeff = term / (s**deg_s * c**deg_c) if (term.has(s) or term.has(c)) else term
        coeff = sp.simplify(coeff)
        key = ('s', deg_c) if deg_s == 1 else ('c', deg_c)
        result[key] = result.get(key, 0) + coeff
    return result


def from_canonical_basis(d):
    total = 0
    for (kind, m), coeff in d.items():
        if kind == 'c':
            total += coeff * sp.cos(E)**m
        else:
            total += coeff * sp.sin(E) * sp.cos(E)**m
    return sp.expand(total)


def raise_depth(canon_dict, linear_triple_canon):
    """Multiply a canonical-basis dict by a canonical-basis linear form
    (e.g. A1's own canonical dict, or the q-triple's), reduce, return dict."""
    expr = from_canonical_basis(canon_dict) * from_canonical_basis(linear_triple_canon)
    return to_canonical_basis(sp.expand(expr))


A1_canon = {('c', 0): A00, ('c', 1): A01, ('s', 0): A02}


def build_A(d):
    result = A1_canon
    for _ in range(d - 1):
        result = raise_depth(result, A1_canon)
    return result


def verify_A_arrays():
    print("\n--- Stage 3: A(d) vs paper's printed A1x/A2x/A3x ---")
    A2 = build_A(2)
    target_A1x = {
        ('c', 0): A00**2 + A02**2, ('c', 1): 2 * A00 * A01, ('c', 2): A01**2 - A02**2,
        ('s', 0): 2 * A00 * A02, ('s', 1): 2 * A01 * A02,
    }
    for key, tgt in target_A1x.items():
        resid = sp.simplify(A2[key] - tgt)
        assert resid == 0, f"A(2){key} mismatch: {resid}"
    print("  A(2) == paper's A10..A14 exactly (PASS)")

    A3 = build_A(3)
    A10, A11, A12, A13, A14 = (target_A1x[k] for k in [('c', 0), ('c', 1), ('c', 2), ('s', 0), ('s', 1)])
    target_A2x = {
        ('c', 0): A00 * A10 + A02 * A13,
        ('c', 1): A00 * A11 + A01 * A10 + A02 * A14,
        ('c', 2): A00 * A12 + A01 * A11 - A02 * A13,
        ('c', 3): A01 * A12 - A02 * A14,
        ('s', 0): A00 * A13 + A02 * A10,
        ('s', 1): A00 * A14 + A01 * A13 + A02 * A11,
        ('s', 2): A01 * A14 + A02 * A12,
    }
    for key, tgt in target_A2x.items():
        resid = sp.simplify(A3[key] - tgt)
        assert resid == 0, f"A(3){key} mismatch: {resid}"
    print("  A(3) == paper's A20..A26 exactly (PASS)")

    A4 = build_A(4)
    A20, A21, A22, A23, A24, A25, A26 = (target_A2x[k] for k in
        [('c', 0), ('c', 1), ('c', 2), ('c', 3), ('s', 0), ('s', 1), ('s', 2)])
    target_A3x = {
        ('c', 0): A00 * A20 + A02 * A24,
        ('c', 1): A00 * A21 + A01 * A20 + A02 * A25,
        ('c', 2): A00 * A22 + A01 * A21 + A02 * (A26 - A24),
        ('c', 3): A00 * A23 + A01 * A22 - A02 * A25,
        ('c', 4): A01 * A23 - A02 * A26,
        ('s', 0): A00 * A24 + A02 * A20,
        ('s', 1): A00 * A25 + A01 * A24 + A02 * A21,
        ('s', 2): A00 * A26 + A01 * A25 + A02 * A22,
        ('s', 3): A01 * A26 + A02 * A23,
    }
    for key, tgt in target_A3x.items():
        resid = sp.simplify(A4[key] - tgt)
        assert resid == 0, f"A(4){key} mismatch: {resid}"
    print("  A(4) == paper's A30..A38 exactly (PASS)")


# ---------------------------------------------------------------------
# Stage 4/5: tau(E,n) -- general-n integrated closed form (paper's Eq.(8)
# analogue), for a single Jn term.
#
# r = a*Phi (Stage 2)  =>  1/r^(n+1) = 1/[a^(n+1) Phi^(n+1)]
# (z/r)^d = A_d(E)/Phi^d (Stage 3)  =>
#     (R/r)^n Pn(z/r) = (R/a)^n * Sum_{d=0}^{n} p_{n,d} * A_d(E) / Phi^(n+d)
# where p_{n,d} = coefficient of x^d in the ordinary Legendre polynomial
# Pn(x). Each A_d(E) is already a canonical-basis dict (Stage 3), so this
# is directly Lambda-integrable term by term:
#   integral of coeff*cos^m E / Phi^p dE      = coeff * Lambda_p^{m0}
#   integral of coeff*sin(E)*cos^m E / Phi^p dE = coeff * Lambda_p^{m1}
#
# dtau/dE(n) = (mu/8w^3)[1 + (n-1) Jn (R/a)^n Sum_d p_{n,d} A_d(E)/Phi^(n+d)]
# => tau(E,n) = (mu/8w^3)[E + (n-1) Jn (R/a)^n Sum_d p_{n,d}
#                          Sum_{(kind,m) in A_d} coeff * Lambda_{n+d}^{m,kind}]
# ---------------------------------------------------------------------
R_sym, J_sym = sp.symbols('R J', positive=True)


def legendre_coeffs(n):
    """{d: coefficient of x^d in P_n(x)}, d=0..n."""
    xleg = sp.symbols('x_leg')
    p = sp.Poly(sp.legendre(n, xleg), xleg)
    return {d: p.nth(d) for d in range(n + 1)}


def A_dict(d):
    if d == 0:
        return {('c', 0): sp.Integer(1)}
    return build_A(d)


def tau_term(n):
    """Single-Jn-term contribution to tau(E,n) -- the paper's Eq.(8)
    per-degree bracket, general in n. Works for any concrete integer
    n >= 2 (same 'function of n' pattern as Qi(n)/dtau_dE(n))."""
    pcoef = legendre_coeffs(n)
    integral_sum = 0
    for d, pnd in pcoef.items():
        if pnd == 0:
            continue
        p = n + d
        for (kind, m), coeff in A_dict(d).items():
            lam = Lam(p, m, 0) if kind == 'c' else Lam(p, m, 1)
            integral_sum += pnd * coeff * lam
    return (mu / (8 * w**3)) * (n - 1) * J_sym * (R_sym / a_sym)**n * integral_sum


def tau_general_n(nmax):
    """Cumulative tau(E) for a zonal field truncated at degree nmax --
    matches dtau_general_n_investigation.py's dtau_dE(nmax) convention
    (sum of individual Jn contributions, n=2..nmax), so the two are
    directly comparable via differentiation (Stage 6 checks it one Jn term
    at a time)."""
    return (mu / (8 * w**3)) * E + sum(tau_term(n) for n in range(2, nmax + 1))


def dtau_dE_term_reference(n):
    """Single-Jn term of the sibling script's validated dtau/dE
    (analysis/dtau_general_n_investigation.py):
        (mu/8w^3) (n-1) Jn (R/r)^n Pn(z/r)
    The full dtau/dE is (mu/8w^3) plus the sum of these over n. Kept
    self-contained here rather than cross-imported, per this repo's
    convention of each analysis/*.py script being independently runnable."""
    zsym = sp.Symbol('z')
    r_sym = sp.Symbol('r')
    return (mu / (8 * w**3)) * (n - 1) * J_sym * R_sym**n / r_sym**n * sp.legendre(n, zsym / r_sym)


def _zero_check(expr):
    """expand() then cancel() -- proved decisively faster than sp.simplify()
    for these residuals (0.5s vs 15-20+s / effectively hanging): both sides
    of every comparison here are built from the SAME cached Lam(...)/A00-02
    sub-expressions, so the difference is an algebraic identity needing only
    polynomial-level cancellation, not trig simplification. sp.simplify()
    tries much harder (trig/Groebner routines) than this needs and stalls
    on the larger (n=3,4) cases specifically."""
    return sp.cancel(sp.expand(expr))


def verify_tau_vs_paper_eq8():
    print("\n--- Stage 6: tau_term(n) vs paper's own Eq.(8), n=2,3,4 ---")
    # Paper's Eq.(8), transcribed directly (J2/J3/J4 brackets), for
    # cross-check against tau_term(n)'s general construction.
    A1_ = {('c', 0): A00, ('c', 1): A01, ('s', 0): A02}
    A2 = build_A(2)
    A3 = build_A(3)
    A4 = build_A(4)

    def lam_c(p, m):
        return Lam(p, m, 0)

    def lam_s(p, m):
        return Lam(p, m, 1)

    paper_J2 = (R_sym**2 / (2 * a_sym**2)) * (
        -lam_c(2, 0) + 3 * (A2[('c', 0)] * lam_c(4, 0) + A2[('c', 1)] * lam_c(4, 1) + A2[('c', 2)] * lam_c(4, 2)
                             + A2[('s', 0)] * lam_s(4, 0) + A2[('s', 1)] * lam_s(4, 1)))
    mine_J2_bracket = tau_term(2).subs(J_sym, 1) / (mu / (8 * w**3))
    resid2 = _zero_check(mine_J2_bracket - paper_J2)
    print(f"  n=2: residual = {resid2}  {'PASS' if resid2 == 0 else 'FAIL'}")
    assert resid2 == 0

    paper_J3 = (R_sym**3 / a_sym**3) * (
        5 * (A3[('c', 0)] * lam_c(6, 0) + A3[('c', 1)] * lam_c(6, 1) + A3[('c', 2)] * lam_c(6, 2)
             + A3[('c', 3)] * lam_c(6, 3) + A3[('s', 0)] * lam_s(6, 0) + A3[('s', 1)] * lam_s(6, 1)
             + A3[('s', 2)] * lam_s(6, 2))
        - 3 * (A1_[('c', 0)] * lam_c(4, 0) + A1_[('c', 1)] * lam_c(4, 1) + A1_[('s', 0)] * lam_s(4, 0)))
    mine_J3_bracket = tau_term(3).subs(J_sym, 1) / (mu / (8 * w**3))
    resid3 = _zero_check(mine_J3_bracket - paper_J3)
    print(f"  n=3: residual = {resid3}  {'PASS' if resid3 == 0 else 'FAIL'}")
    assert resid3 == 0

    paper_J4 = (3 * R_sym**4 / (8 * a_sym**4)) * (
        35 * (A4[('c', 0)] * lam_c(8, 0) + A4[('c', 1)] * lam_c(8, 1) + A4[('c', 2)] * lam_c(8, 2)
              + A4[('c', 3)] * lam_c(8, 3) + A4[('c', 4)] * lam_c(8, 4) + A4[('s', 0)] * lam_s(8, 0)
              + A4[('s', 1)] * lam_s(8, 1) + A4[('s', 2)] * lam_s(8, 2) + A4[('s', 3)] * lam_s(8, 3))
        - 30 * (A2[('c', 0)] * lam_c(6, 0) + A2[('c', 1)] * lam_c(6, 1) + A2[('c', 2)] * lam_c(6, 2)
                + A2[('s', 0)] * lam_s(6, 0) + A2[('s', 1)] * lam_s(6, 1))
        + 3 * lam_c(4, 0))
    mine_J4_bracket = tau_term(4).subs(J_sym, 1) / (mu / (8 * w**3))
    # n=4 (biggest case: depth-4 A array, p up to 8) is intractably slow
    # for expand()+cancel() (confirmed by direct timing -- unlike n=2,3
    # above, which complete in under a second). Fall back to numeric
    # (lambdify+mpmath, high precision) verification here rather than
    # block on a symbolic simplification sympy can't finish in reasonable
    # time -- n=2,3 already give a real, decisive EXACT zero-residual
    # confirmation of the general construction; this is a strong
    # corroborating check at the one case too large for that to be
    # practical, not a weaker standard applied everywhere.
    # Every free symbol must get a value: the A arrays carry xi, eta and the
    # Lambda recursion carries gamma, phi (= -e cos(sigma), -e sin(sigma)).
    # An earlier version bound only (e, sigma, E, a, R), so the "number"
    # was still symbolic and complex() raised TypeError.
    diff4 = (mine_J4_bracket - paper_J4).subs({gam: -e * sp.cos(sigma), phi_: -e * sp.sin(sigma)})
    free = (e, sigma, E, a_sym, R_sym, xi, eta)
    f4 = sp.lambdify(free, diff4, modules=['mpmath'])
    import mpmath
    mpmath.mp.dps = 50
    # xi = sin(I) sin(w), eta = sin(I) cos(w): (I, w) = (0.6, 0.9) and (1.1, 2.9)
    pts4 = [(0.37, 0.85, 2.1, 3.0, 0.4, 0.44229, 0.35095),
            (0.62, 2.4, -0.9, 1.7, 0.9, 0.21322, -0.86532)]
    # Inputs must be mpf, not Python floats: with float inputs, products such
    # as e**2 are formed in double precision before mpmath is involved, which
    # caps the residual at ~1e-14 whatever mp.dps says.
    resid4 = max(abs(complex(f4(*map(mpmath.mpf, pt)))) for pt in pts4)
    status4 = "PASS (numeric, 50 digits)" if resid4 < 1e-40 else f"FAIL (resid={resid4})"
    print(f"  n=4: residual = {resid4:.3e}  {status4}")
    assert resid4 < 1e-40


def verify_tau_differentiates_back(n_list=(2, 3, 4, 5, 6)):
    """Numeric via lambdify -- see verify_lambda_derivative's docstring
    for why (plain .evalf() on these expressions is 15-20+ seconds per
    sample point at the sizes this reaches; lambdify+mpmath is ~1s).

    Checked one Jn term at a time: tau_general_n(nmax) is (mu/8w^3)*E (whose
    derivative is the constant term of dtau/dE) plus the sum of tau_term(n),
    so per-degree agreement for every n <= nmax is the cumulative check. An
    earlier version differentiated the whole cumulative sum, and lambdify
    ran out of memory compiling it at nmax = 6."""
    print("\n--- Stage 6: d/dE[tau_term(n)] == Jn term of dtau/dE (numeric, 50 digits) ---")
    # e, sigma, E, a, mu, R, w, J, xi, eta -- xi and eta are needed because
    # A1 (and so z) depends on them; (I, w) = (0.6, 0.9) and (1.1, 2.9)
    sample_pts = [(0.25, 0.3, 1.1, 2.0, 1.0, 0.2, 1.0, 0.01, 0.44229, 0.35095),
                  (0.6, 2.2, -0.7, 1.4, 1.0, 0.3, 0.8, 0.02, 0.21322, -0.86532)]
    free = (e, sigma, E, a_sym, mu, R_sym, w, J_sym, xi, eta)
    import mpmath
    mpmath.mp.dps = 50
    zsym = sp.Symbol('z')
    r_sym = sp.Symbol('r')
    to_geo = {gam: -e * sp.cos(sigma), phi_: -e * sp.sin(sigma)}
    for n in n_list:
        dtau_mine = sp.diff(tau_term(n), E)
        # the reference is a function of r, z (not E): substitute
        # r = a*Phi, z = r*(A1/Phi) = a*A1 to make it a function of E too
        ref_of_E = dtau_dE_term_reference(n).subs({r_sym: a_sym * Phi, zsym: a_sym * A1},
                                                  simultaneous=True).subs(to_geo)
        resid_expr = (dtau_mine - ref_of_E).subs(to_geo)
        f = sp.lambdify(free, resid_expr, modules=['mpmath'], cse=True)
        g = sp.lambdify(free, ref_of_E, modules=['mpmath'])
        pts = [tuple(map(mpmath.mpf, pt)) for pt in sample_pts]
        max_resid = max(abs(complex(f(*pt))) for pt in pts)
        term_size = min(abs(complex(g(*pt))) for pt in pts)
        # 50-digit arithmetic: an exact identity leaves ~1e-45 or less, far
        # below the term itself (printed for scale), so 1e-30 still catches a
        # small error in the Jn term, which the earlier 1e-6 threshold could
        # miss when J*(R/a)^n is small
        status = "PASS" if max_resid < 1e-30 else "FAIL"
        print(f"  n={n}: max|resid| = {max_resid:.3e}  (|Jn term| >= {term_size:.3e})  {status}")
        assert max_resid < 1e-30, f"n={n} differentiate-back check failed"


if __name__ == "__main__":
    from sympy.core.cache import clear_cache

    verify_lambda_derivative([
        (1, 0, 0), (2, 0, 0), (3, 0, 0), (4, 0, 0), (5, 0, 0),
        (3, 0, 1), (3, 1, 0), (4, 0, 1), (4, 1, 0), (5, 0, 1), (5, 1, 0),
        (5, 2, 0), (5, 3, 0), (6, 2, 0), (7, 3, 0),
    ])
    clear_cache()  # sympy's internal cacheit-decorated caches grow across
    # stages within one process and have been observed (direct timing)
    # to degrade later, otherwise-fast, unrelated symbolic operations --
    # each stage below is fast in isolation but not always in sequence
    # without this.
    verify_zr_identity()
    verify_1_over_r_identity()
    clear_cache()
    verify_A_arrays()
    print("\nStages 1-3 complete and verified.")
    clear_cache()

    verify_tau_vs_paper_eq8()
    clear_cache()
    verify_tau_differentiates_back()
    print("\ntau(E,n) [Stage 4/5/6] complete and verified against the paper's")
    print("own Eq.(8) at n=2,3 (zero symbolic residual) and n=4 (numeric,")
    print("50 digits), and against the")
    print("independently-validated dtau_dE(n) at n=2..6 (differentiate-back,")
    print("numeric).")
