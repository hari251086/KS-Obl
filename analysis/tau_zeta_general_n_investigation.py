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

Delta-zeta_i(E,n) (Stages 7-10, zeta_term): the Jn term of Eq.(7) is
mu Jn R^n/(8 w^2 r^(n+1)) [ci(z/r) q^(i)(E) + ck(z/r) q^(k)(E)], with
ci = -n Pn - x Pn', ck = Pn'; each degree d of ci, ck becomes the block
[q A_d] / Phi^(n+1+d) (the paper's q, C, B, D, F for d = 0..4) and
integrates with Lambda_(n+1+d). Findings against the 2018 paper:
  - Eq.(7) and Eq.(9) are twice the integral of Qi sin(E/2) (Stage 8/10);
    the paper's own FORTRAN uses the correct factor.
  - Eq.(9) also disagrees with Eq.(7) in 4 places (EQ9_CORRECTIONS): J2
    C^(i) for C^(k), J3 +q^(k) for -q^(k), J4 +70F for -70F, J4 -30C for -15C.
  - Lambda_1 as printed (atan of tan) jumps at every apocentre; it now
    carries a branch count nrev, which fixes tau(E,n) as well (Stage 6b).

Usage: py -3 analysis/tau_zeta_general_n_investigation.py [tau|zeta|all]
"""

import sympy as sp

E, e, sigma, gam, phi_ = sp.symbols('E e sigma gamma phi', real=True)
a_sym = sp.symbols('a', positive=True)
mu, w = sp.symbols('mu w', positive=True)
xi, eta = sp.symbols('xi eta', real=True)
nrev = sp.Symbol('nrev', integer=True)  # apocentre-crossing count, see Lam(1,0,0)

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
        # atan(tan(...)) drops by pi at every apocentre (E - sigma = pi mod
        # 2 pi); + pi*nrev, nrev = floor((E - sigma + pi)/(2 pi)), makes it
        # continuous. nrev is a separate symbol, filled in only when
        # evaluating numbers (nrev_value), so it is constant under d/dE and
        # no derivative check sees it. Every Lambda_p^{00} inherits the jump
        # through the recursion below, so without this tau(E,n) and
        # Delta-zeta_i(E,n) are wrong for any step that crosses apocentre.
        result = (2 / sp.sqrt(1 - e**2)) * (
            sp.atan(sp.sqrt((1 + e) / (1 - e)) * sp.tan((E - sigma) / 2)) + sp.pi * nrev)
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
    # nrev enters both sides identically, so any value will do
    diff4 = (mine_J4_bracket - paper_J4).subs({gam: -e * sp.cos(sigma), phi_: -e * sp.sin(sigma), nrev: 0})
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


# =====================================================================
# Stages 7-10: Delta-zeta_i(E,n) -- the paper's Eq.(9), for any n.
#
# Baseline: the 2018 paper's Eq.(7) (dzeta_i/dE), Eq.(9) (Delta-zeta_i) and
# its appendix (B, C, D, F). zeta_i = alpha_i, zeta_(i+4) = beta_i,
# k = i + 2 (u5 = u1, u6 = u2), and
#     u_l sin(E/2) = (q0 + q1 cosE + q2 sinE)/2,  q = (beta_l, -beta_l, alpha_l)
#     u_l cos(E/2) = (q0 + q1 cosE + q2 sinE)/2,  q = (alpha_l, alpha_l, beta_l)
#
# The Jn term of Qi (issues #1/#3), in x = z/r:
#     Qi = mu Jn R^n / (4 w^2 r^(n+1)) [ ci(x) u_i + ck(x) u_k ],
#     ci = -n Pn(x) - x Pn'(x),   ck = Pn'(x)
# (Stage 10 checks this against Qi built by differentiating Vn(u)).
# So, for one Jn term,
#     dalpha_i/dE =  Qi sin(E/2) =  Z'(E), sin(E/2) q-triples
#     dbeta_i/dE  = -Qi cos(E/2) = -Z'(E), cos(E/2) q-triples
#     Z'(E) = mu Jn R^n / (8 w^2 r^(n+1)) [ ci(x) q^(i)(E) + ck(x) q^(k)(E) ].
# With r = a Phi and x^d = A_d(E)/Phi^d, degree d of ci or ck becomes
# [q A_d](E) / Phi^(n+1+d). The paper's q, C, B, D, F (d = 0..4) are
# exactly [q A_d] -- raise_depth with the q-triple -- and each canonical
# term integrates to one Lambda_(n+1+d). Summing gives Z(E) for any n:
#     Delta-alpha_i =  Z(E1) - Z(E0)    (sin(E/2) q-triples)
#     Delta-beta_i  = -(Z(E1) - Z(E0))  (cos(E/2) q-triples)
# The arrays use placeholder symbols A00p..A02p for A00..A02, so the same
# expressions serve the symbolic comparisons with the paper (whose B..F are
# written in the A's) and the numeric checks on a concrete (alpha, beta).
# =====================================================================
qi0, qi1, qi2 = sp.symbols('qi0 qi1 qi2', real=True)   # q^(i)
qk0, qk1, qk2 = sp.symbols('qk0 qk1 qk2', real=True)   # q^(k)
Ap0, Ap1, Ap2 = sp.symbols('A00p A01p A02p', real=True)
QI_canon = {('c', 0): qi0, ('c', 1): qi1, ('s', 0): qi2}
QK_canon = {('c', 0): qk0, ('c', 1): qk1, ('s', 0): qk2}
A1p_canon = {('c', 0): Ap0, ('c', 1): Ap1, ('s', 0): Ap2}
_Ap_cache = {}
_qA_cache = {}


def A_p(d):
    """A_d(E) as a canonical dict in the placeholders A00p..A02p."""
    if d not in _Ap_cache:
        if d == 0:
            _Ap_cache[d] = {('c', 0): sp.Integer(1)}
        elif d == 1:
            _Ap_cache[d] = dict(A1p_canon)
        else:
            _Ap_cache[d] = raise_depth(A_p(d - 1), A1p_canon)
    return _Ap_cache[d]


def qA(d, part):
    """[q A_d](E): the paper's q (d=0), C (1), B (2), D (3), F (4), built
    with q^(i) (part 'i') or q^(k) (part 'k')."""
    if (d, part) not in _qA_cache:
        _qA_cache[(d, part)] = raise_depth(A_p(d), QI_canon if part == 'i' else QK_canon)
    return _qA_cache[(d, part)]


def zeta_poly_coeffs(n):
    """{('i', d): coefficient of x^d in ci, ('k', d): coefficient in ck}."""
    xleg = sp.symbols('x_leg')
    Pn = sp.legendre(n, xleg)
    ci = sp.Poly(sp.expand(-n * Pn - xleg * sp.diff(Pn, xleg)), xleg)
    ck = sp.Poly(sp.expand(sp.diff(Pn, xleg)), xleg)
    out = {}
    for d in range(n + 1):
        if ci.nth(d) != 0:
            out[('i', d)] = ci.nth(d)
        if ck.nth(d) != 0:
            out[('k', d)] = ck.nth(d)
    return out


def zeta_prefactor(n):
    return mu * J_sym * R_sym**n / (8 * w**2 * a_sym**(n + 1))


def zeta_integrand_term(n, Phi_expr=Phi):
    """Z'(E) for one Jn term: the general-n Eq.(7)."""
    total = 0
    for (part, d), c in zeta_poly_coeffs(n).items():
        total += c * from_canonical_basis(qA(d, part)) / Phi_expr**(n + 1 + d)
    return zeta_prefactor(n) * total


def zeta_block(n, part, d):
    """Integral of [q A_d](E) / Phi^(n+1+d): one bracketed sum of Eq.(9)."""
    p = n + 1 + d
    return sum(coef * (Lam(p, m, 0) if kind == 'c' else Lam(p, m, 1))
               for (kind, m), coef in qA(d, part).items())


def zeta_term(n):
    """Z(E) for one Jn term: the general-n Eq.(9)."""
    return zeta_prefactor(n) * sum(c * zeta_block(n, part, d)
                                   for (part, d), c in zeta_poly_coeffs(n).items())


# Compiled (mpmath) forms of zeta_term(n) and tau_term(n), shared by the
# numeric stages; compiling is the slow part at n = 5, 6.
_ZARGS = (E, e, sigma, gam, phi_, a_sym, mu, w, J_sym, R_sym, Ap0, Ap1, Ap2,
          qi0, qi1, qi2, qk0, qk1, qk2, nrev)
_TARGS = (E, e, sigma, gam, phi_, a_sym, mu, w, J_sym, R_sym, xi, eta, nrev)
_Zf_cache, _Tf_cache = {}, {}


def _Zf(n):
    if n not in _Zf_cache:
        _Zf_cache[n] = sp.lambdify(_ZARGS, zeta_term(n), modules=['mpmath'], cse=True)
    return _Zf_cache[n]


def _Tf(n):
    if n not in _Tf_cache:
        _Tf_cache[n] = sp.lambdify(_TARGS, tau_term(n), modules=['mpmath'], cse=True)
    return _Tf_cache[n]


def verify_q_arrays():
    print("\n--- Stage 7: [q A_d] vs the paper's appendix C, B, D, F ---")
    A2, A3, A4 = A_p(2), A_p(3), A_p(4)
    A10, A11, A12, A13, A14 = (A2[k] for k in [('c', 0), ('c', 1), ('c', 2), ('s', 0), ('s', 1)])
    A20, A21, A22, A23, A24, A25, A26 = (A3[k] for k in
        [('c', 0), ('c', 1), ('c', 2), ('c', 3), ('s', 0), ('s', 1), ('s', 2)])
    A30, A31, A32, A33, A34, A35, A36, A37, A38 = (A4[k] for k in
        [('c', 0), ('c', 1), ('c', 2), ('c', 3), ('c', 4), ('s', 0), ('s', 1), ('s', 2), ('s', 3)])
    P00, P01, P02 = Ap0, Ap1, Ap2
    q0, q1, q2 = qi0, qi1, qi2
    # transcribed from the appendix; index m runs over the cos^m E terms
    # first, then the sin(E) cos^(m-...) E terms, as in Eq.(9)'s sums
    paper = {
        'C': (1, [P00 * q0 + P02 * q2, P00 * q1 + P01 * q0, P01 * q1 - P02 * q2,
                  P00 * q2 + P02 * q0, P01 * q2 + P02 * q1]),
        'B': (2, [A10 * q0 + A13 * q2, A10 * q1 + A11 * q0 + A14 * q2, A11 * q1 + A12 * q0 - A13 * q2,
                  A12 * q1 - A14 * q2, A10 * q2 + A13 * q0, A11 * q2 + A13 * q1 + A14 * q0,
                  A12 * q2 + A14 * q1]),
        'D': (3, [A20 * q0 + A24 * q2, A20 * q1 + A21 * q0 + A25 * q2,
                  A21 * q1 + A22 * q0 + (A26 - A24) * q2, A22 * q1 + A23 * q0 - A25 * q2,
                  A23 * q1 - A26 * q2, A20 * q2 + A24 * q0, A21 * q2 + A24 * q1 + A25 * q0,
                  A22 * q2 + A25 * q1 + A26 * q0, A23 * q2 + A26 * q1]),
        'F': (4, [A35 * q2 + A30 * q0, A30 * q1 + A31 * q0 + A36 * q2,
                  A31 * q1 + A32 * q0 + (A37 - A35) * q2, A32 * q1 + A33 * q0 + (A38 - A36) * q2,
                  A33 * q1 + A34 * q0 - A37 * q2, A34 * q1 - A38 * q2, A30 * q2 + A35 * q0,
                  A31 * q2 + A35 * q1 + A36 * q0, A32 * q2 + A36 * q1 + A37 * q0,
                  A33 * q2 + A37 * q1 + A38 * q0, A34 * q2 + A38 * q1]),
    }
    assert qA(0, 'i') == QI_canon
    for name, (d, arr) in paper.items():
        mine = qA(d, 'i')
        keys = [('c', m) for m in range(d + 2)] + [('s', m) for m in range(d + 1)]
        assert len(arr) == len(keys) and set(mine) <= set(keys)
        for idx, key in enumerate(keys):
            resid = sp.expand(mine.get(key, 0) - arr[idx])
            assert resid == 0, f"{name}_{idx} mismatch: {resid}"
        print(f"  {name}_0..{name}_{len(arr) - 1} == [q A_{d}] exactly (PASS)")


def verify_integrand_vs_eq7():
    print("\n--- Stage 8: Z'(E) vs the paper's Eq.(7), n=2,3,4 ---")
    # Phi kept as its own symbol Ps: both sides are polynomials in 1/Ps with
    # coefficients polynomial in cosE, sinE, so after clearing Ps the
    # residual only has to vanish modulo sin^2 + cos^2 = 1
    Ps = sp.Symbol('Ps', positive=True)
    qI, qK = from_canonical_basis(QI_canon), from_canonical_basis(QK_canon)
    Ad = {d: from_canonical_basis(A_p(d)) for d in range(5)}
    pre, r_ = mu / (8 * w**2), a_sym * Ps
    paper = {
        2: pre * 2 * J_sym * R_sym**2 / r_**3 * (
            qI * (1 - 6 * Ad[2] / Ps**2) + 3 * qK * Ad[1] / Ps),
        3: pre * 3 * J_sym * R_sym**3 / r_**4 * (
            qI * (4 * Ad[1] / Ps - 10 * Ad[3] / Ps**3) + qK * (5 * Ad[2] / Ps**2 - 1)),
        4: pre * J_sym * R_sym**4 / r_**5 * (
            qI * (-3 + 45 * Ad[2] / Ps**2 - 70 * Ad[4] / Ps**4) + qK * (35 * Ad[3] / Ps**3 - 15 * Ad[1] / Ps)),
    }
    c_, s_ = sp.symbols('c_ s_')
    for n, pap in paper.items():
        mine = zeta_integrand_term(n, Phi_expr=Ps)
        for factor in (1, 2):
            resid = sp.expand((pap - factor * mine) * Ps**(2 * n + 1)).subs({sp.sin(E): s_, sp.cos(E): c_})
            resid = sp.expand(sp.rem(resid, s_**2 + c_**2 - 1, s_))
            if resid == 0:
                break
        assert resid == 0, f"n={n}: Eq.(7) is not a constant multiple of Z'(E)"
        print(f"  n={n}: Eq.(7) == {factor} x Z'(E) exactly")
    print("  Eq.(7) matches the general-n integrand at n=2,3,4 up to the same overall")
    print("  factor; Stage 10 decides which normalisation is right")


# Eq.(9) as printed, and the paper's own FORTRAN (AJ234n.F, subroutine
# delab; not in this repo), as {n: (factor, [(coef, part, d, p), ...])}:
# the Jn bracket is factor * Sum coef * [block of [q^(part) A_d] Lambda_p],
# relative to mu Jn R^n / (8 w^2 a^(n+1)). Eq.(9) has mu/(8w^2) outside and
# 2 J2 R^2/a^3, 3 J3 R^3/a^4, J4 R^4/a^5 on the brackets. AJ234n.F scales
# by acj(n) = mu Jn R^n / (2^(n+1) w^2 a^(n+1)), times 3 for n = 3 (its w2
# is w^2: W2 = 0.5*h, h = 2w^2).
PAPER_EQ9 = {
    2: (2, [(1, 'i', 0, 3), (-6, 'i', 2, 5), (3, 'i', 1, 4)]),
    3: (3, [(4, 'i', 1, 5), (-10, 'i', 3, 7), (5, 'k', 2, 6), (1, 'k', 0, 4)]),
    4: (1, [(70, 'i', 4, 9), (45, 'i', 2, 7), (-3, 'i', 0, 5), (35, 'k', 3, 8), (-30, 'k', 1, 6)]),
}
FORTRAN_DELAB = {
    2: (1, [(1, 'i', 0, 3), (-6, 'i', 2, 5), (3, 'k', 1, 4)]),
    3: (sp.Rational(3, 2), [(4, 'i', 1, 5), (-10, 'i', 3, 7), (5, 'k', 2, 6), (-1, 'k', 0, 4)]),
    4: (sp.Rational(1, 4), [(70, 'i', 4, 9), (45, 'i', 2, 7), (-6, 'i', 0, 5), (35, 'k', 3, 8), (-30, 'k', 1, 6)]),
}
# The corrections that make Eq.(9) consistent with its own Eq.(7)
# (Stage 8) and with Z(E): (n, part, d) -> corrected (coef, part)
EQ9_CORRECTIONS = {
    (2, 'i', 1): (3, 'k'),     # J2: C^(i) printed, C^(k) meant (Eq.(7): q^(k) A0)
    (3, 'k', 0): (-1, 'k'),    # J3: +q^(k) printed, Eq.(7) has 5A/Phi^2 - 1
    (4, 'i', 4): (-70, 'i'),   # J4: +70 F printed, Eq.(7) has -70
    (4, 'k', 1): (-15, 'k'),   # J4: -30 C printed, Eq.(7) has -15
}
_BLOCK = {0: 'q', 1: 'C', 2: 'B', 3: 'D', 4: 'F'}


def _effective(table, n, corrections=None):
    factor, terms = table[n]
    out = {}
    for coef, part, d, p in terms:
        assert p == n + 1 + d, f"n={n}: Lambda_{p} printed for d={d}, expected Lambda_{n + 1 + d}"
        if corrections and (n, part, d) in corrections:
            coef, part = corrections[(n, part, d)]
        out[(part, d)] = factor * coef
    return out


def verify_zeta_vs_eq9():
    print("\n--- Stage 9: Z(E) vs the paper's Eq.(9) and its FORTRAN, n=2,3,4 ---")
    print("  Each Eq.(9) bracket is a coefficient times a block Sum X_m Lambda_p, with")
    print("  X = q, C, B, D, F = [q A_d] (Stage 7) and p = n+1+d (asserted). Coefficients")
    print("  are relative to mu Jn R^n / (8 w^2 a^(n+1)); ratio = source / Z(E).")
    for n in (2, 3, 4):
        mine = zeta_poly_coeffs(n)
        eq9 = _effective(PAPER_EQ9, n)
        ftn = _effective(FORTRAN_DELAB, n)
        print(f"  n={n}:  block      Z(E)     Eq.(9)  ratio    AJ234n.F  ratio")
        for key in sorted(set(mine) | set(eq9) | set(ftn), key=lambda k: (k[1], k[0])):
            part, d = key
            m, a9, af = mine.get(key, 0), eq9.get(key, 0), ftn.get(key, 0)
            r9 = str(a9 / m) if m != 0 else ("-" if a9 == 0 else "absent in Z")
            rf = str(af / m) if m != 0 else ("-" if af == 0 else "absent in Z")
            print(f"        {_BLOCK[d] + '^(' + part + ')':8s} {str(m):>8s} {str(a9):>8s}  {r9:8s} {str(af):>8s}  {rf}")
        corrected = _effective(PAPER_EQ9, n, EQ9_CORRECTIONS)
        assert set(corrected) == set(mine) and all(corrected[k] / mine[k] == 2 for k in mine), \
            f"n={n}: corrected Eq.(9) is not 2 x Z(E)"
    for n in (2, 3):
        ftn = _effective(FORTRAN_DELAB, n)
        assert set(ftn) == set(zeta_poly_coeffs(n)) and all(ftn[k] == zeta_poly_coeffs(n)[k] for k in ftn)
    print("  With the 4 corrections in EQ9_CORRECTIONS, Eq.(9) == 2 x Z(E) at n=2,3,4,")
    print("  i.e. it agrees with its own Eq.(7) (Stage 8). AJ234n.F == Z(E) exactly at n=2,3")
    print("  (coefficients); its n=4 differs in the B, D, F blocks (its J4 Qi, issue #1).")


def u_space_Qi(n):
    """Jn term of Q_i, i = 1..4, by differentiating Vn(u) directly:
        Qi = (1/(2 w^2)) [ (Vn/2) u_i + (r/4) dVn/du_i ],
        Vn = (mu/r) Jn (R/r)^n Pn(z/r),  r = |u|^2,  z = 2(u1 u3 + u2 u4)
    -- the KS element equations behind the paper's Eq.(3) (the formula
    issue #1 validated and issue #6's harness integrates). Independent of
    the ci/ck polynomials used to build Z(E)."""
    u = sp.symbols('u1:5', real=True)
    r = sum(ui**2 for ui in u)
    z = 2 * (u[0] * u[2] + u[1] * u[3])
    V = (mu / r) * J_sym * (R_sym / r)**n * sp.legendre(n, z / r)
    return u, [(V / 2 * u[i] + r / 4 * sp.diff(V, u[i])) / (2 * w**2) for i in range(4)]


def ks_orbit(alpha, beta):
    """Unperturbed KS orbit u(E) = alpha cos(E/2) + beta sin(E/2): a, gamma,
    phi, e, sigma from r = |u|^2 = a Phi(E), and A00..A02 from
    z = 2(u1 u3 + u2 u4) = a A1(E). Holds for any (alpha, beta)."""
    import mpmath
    al2 = sum(x * x for x in alpha)
    be2 = sum(x * x for x in beta)
    ab = sum(x * y for x, y in zip(alpha, beta))
    a_v = (al2 + be2) / 2
    g_v, f_v = (al2 - be2) / (2 * a_v), ab / a_v
    P = alpha[0] * alpha[2] + alpha[1] * alpha[3]
    Q = beta[0] * beta[2] + beta[1] * beta[3]
    X = alpha[0] * beta[2] + beta[0] * alpha[2] + alpha[1] * beta[3] + beta[1] * alpha[3]
    return dict(a=a_v, gam=g_v, phi=f_v, e=mpmath.sqrt(g_v**2 + f_v**2),
                sigma=mpmath.atan2(-f_v, -g_v), A0=(P + Q) / a_v, A1=(P - Q) / a_v, A2=X / a_v)


def nrev_value(Ev, sig):
    """Branch count for Lam(1,0,0): apocentre passages E - sigma = pi mod 2 pi."""
    import mpmath
    return mpmath.floor((Ev - sig + mpmath.pi) / (2 * mpmath.pi))


# Two test orbits as KS (alpha, beta), beta projected by _test_orbit:
# e = 0.264 and e = 0.797, sigma generic. Steps relative to sigma: one
# short, and one of 8 rad that crosses apocentre (E - sigma = pi).
_TEST_ORBITS = {
    'e~0.26': (('0.83', '-0.41', '0.27', '0.56'), ('0.12', '0.74', '-0.63', '0.19')),
    'e~0.80': (('1.1', '0.2', '-0.3', '0.4'), ('0.1', '-0.35', '0.2', '0.15')),
}
_TEST_STEPS = (('0.3', '1.4'), ('-1.0', '7.0'))
_TEST_CONSTS = dict(mu='1', w='0.7', R='0.3', J='1')


def _test_orbit(al_s, be_s):
    """(alpha, beta) as mpf, with beta projected onto the KS bilinear relation
    alpha4 beta1 - alpha3 beta2 + alpha2 beta3 - alpha1 beta4 = 0. Z(E) is an
    identity for any (alpha, beta), but the appendix's Keplerian form of the
    A's (A00 = -e xi, ...), which tau_term uses, holds only on a physical KS
    orbit: for the raw pairs above the xi mismatch is ~0.1."""
    import mpmath
    al = [mpmath.mpf(x) for x in al_s]
    be = [mpmath.mpf(x) for x in be_s]
    v = [al[3], -al[2], al[1], -al[0]]
    lam = sum(x * y for x, y in zip(v, be)) / sum(x * x for x in v)
    return al, [b - lam * vj for b, vj in zip(be, v)]


def verify_zeta_quadrature(n_list=(2, 3, 4, 5, 6)):
    """The decisive check, and the only exact one beyond J4: over a finite
    step, Delta-alpha_i and Delta-beta_i from Z(E) must equal direct
    quadrature of Qi(n) sin(E/2) and -Qi(n) cos(E/2) along the same
    unperturbed orbit, with Qi from u_space_Qi (Vn differentiated in u).
    This fixes the overall normalisation (Eq.(7)/(9) vs Z(E), Stage 8/9),
    the minus sign on dbeta/dE, the q-triples, k = i+2, and the apocentre
    branch of Lambda_1."""
    print("\n--- Stage 10: Z(E1) - Z(E0) vs quadrature of Qi(n) sin(E/2), -Qi(n) cos(E/2) (50 digits) ---")
    import mpmath
    mpmath.mp.dps = 50
    mpf = mpmath.mpf
    cst = {k: mpf(v) for k, v in _TEST_CONSTS.items()}
    for n in n_list:
        Zf = _Zf(n)
        u_syms, Qs = u_space_Qi(n)
        Qf = [sp.lambdify(u_syms + (mu, w, J_sym, R_sym), Qi, modules=['mpmath'], cse=True) for Qi in Qs]
        worst, smallest, no_branch = mpf(0), None, None
        for label, (al_s, be_s) in _TEST_ORBITS.items():
            al, be = _test_orbit(al_s, be_s)
            ob = ks_orbit(al, be)

            def Z(Ev, tq_i, tq_k, nr=None):
                return Zf(Ev, ob['e'], ob['sigma'], ob['gam'], ob['phi'], ob['a'], cst['mu'], cst['w'],
                          cst['J'], cst['R'], ob['A0'], ob['A1'], ob['A2'], *tq_i, *tq_k,
                          nrev_value(Ev, ob['sigma']) if nr is None else nr)

            for i in range(4):
                k = (i + 2) % 4
                for branch in ('alpha', 'beta'):
                    if branch == 'alpha':
                        def tri(l):
                            return (be[l], -be[l], al[l])
                        half, sign = mpmath.sin, 1
                    else:
                        def tri(l):
                            return (al[l], al[l], be[l])
                        half, sign = mpmath.cos, -1

                    def integrand(Ev):
                        c, s = mpmath.cos(Ev / 2), mpmath.sin(Ev / 2)
                        u = [al[j] * c + be[j] * s for j in range(4)]
                        return sign * Qf[i](*u, cst['mu'], cst['w'], cst['J'], cst['R']) * half(Ev / 2)

                    for (d0, d1) in _TEST_STEPS:
                        E0, E1 = ob['sigma'] + mpf(d0), ob['sigma'] + mpf(d1)
                        closed = sign * (Z(E1, tri(i), tri(k)) - Z(E0, tri(i), tri(k)))
                        quad = mpmath.quad(integrand, mpmath.linspace(E0, E1, 9))
                        worst = max(worst, abs(closed - quad) / abs(quad))
                        smallest = abs(quad) if smallest is None else min(smallest, abs(quad))
                        if no_branch is None and d0 == '-1.0':
                            # same step with Lambda_1's branch term left out
                            raw = sign * (Z(E1, tri(i), tri(k), 0) - Z(E0, tri(i), tri(k), 0))
                            no_branch = abs(raw - quad) / abs(quad)
        status = "PASS" if worst < 1e-30 else "FAIL"
        print(f"  n={n}: max rel. residual {mpmath.nstr(worst, 3)} over 2 orbits x 4 i x (alpha, beta) x 2 steps"
              f"  (|Delta| >= {mpmath.nstr(smallest, 3)})  {status}")
        print(f"        same apocentre-crossing step without the branch term: rel. error {mpmath.nstr(no_branch, 3)}")
        assert worst < 1e-30, f"n={n}: Z(E) does not integrate Qi(n)"


def verify_tau_across_apocentre(n_list=(2, 3, 4, 5, 6)):
    """tau_term(n) over the same finite steps as Stage 10 (including one
    across apocentre) vs quadrature of its dtau/dE term. Stage 6's
    differentiate-back check cannot see a constant jump, so this is the
    check on Lambda_1's branch term for tau. tau_term is written in
    (e, sigma, xi, eta); xi and eta come from A00..A02 via the appendix's
    own A00 = -e xi, A01, A02, and the redundant one is checked."""
    print("\n--- Stage 6b: tau_term(n) over finite steps (incl. apocentre) vs quadrature (50 digits) ---")
    import mpmath
    mpmath.mp.dps = 50
    mpf = mpmath.mpf
    cst = {k: mpf(v) for k, v in _TEST_CONSTS.items()}
    for n in n_list:
        Tf = _Tf(n)
        worst = mpf(0)
        for label, (al_s, be_s) in _TEST_ORBITS.items():
            al, be = _test_orbit(al_s, be_s)
            ob = ks_orbit(al, be)
            sig, ecc = ob['sigma'], ob['e']
            xi_v = -ob['A0'] / ecc
            assert abs(xi_v - (ob['A1'] * mpmath.cos(sig) + ob['A2'] * mpmath.sin(sig))) < mpf(10)**-40
            eta_v = (-ob['A1'] * mpmath.sin(sig) + ob['A2'] * mpmath.cos(sig)) / mpmath.sqrt(1 - ecc**2)

            def T(Ev):
                return Tf(Ev, ecc, sig, ob['gam'], ob['phi'], ob['a'], cst['mu'], cst['w'], cst['J'], cst['R'],
                          xi_v, eta_v, nrev_value(Ev, sig))

            def integrand(Ev):
                c, s = mpmath.cos(Ev / 2), mpmath.sin(Ev / 2)
                u = [al[j] * c + be[j] * s for j in range(4)]
                r = sum(x * x for x in u)
                z = 2 * (u[0] * u[2] + u[1] * u[3])
                return (cst['mu'] / (8 * cst['w']**3)) * (n - 1) * cst['J'] * (cst['R'] / r)**n \
                    * mpmath.legendre(n, z / r)

            for (d0, d1) in _TEST_STEPS:
                E0, E1 = sig + mpf(d0), sig + mpf(d1)
                quad = mpmath.quad(integrand, mpmath.linspace(E0, E1, 9))
                worst = max(worst, abs(T(E1) - T(E0) - quad) / abs(quad))
        status = "PASS" if worst < 1e-30 else "FAIL"
        print(f"  n={n}: max rel. residual {mpmath.nstr(worst, 3)} over 2 orbits x 2 steps  {status}")
        assert worst < 1e-30, f"n={n}: tau_term fails over a finite step"


if __name__ == "__main__":
    import sys
    from sympy.core.cache import clear_cache

    which = sys.argv[1] if len(sys.argv) > 1 else "all"   # tau | zeta | all
    if which not in ("tau", "zeta", "all"):
        sys.exit("usage: tau_zeta_general_n_investigation.py [tau|zeta|all]")
    if which == "zeta":
        verify_q_arrays()
        clear_cache()
        verify_integrand_vs_eq7()
        clear_cache()
        verify_zeta_vs_eq9()
        clear_cache()
        verify_zeta_quadrature()
        print("\nDelta-zeta_i(E,n) [Stages 7-10] complete and verified.")
        sys.exit(0)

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
    clear_cache()
    verify_tau_across_apocentre()
    print("\ntau(E,n) [Stage 4/5/6] complete and verified against the paper's")
    print("own Eq.(8) at n=2,3 (zero symbolic residual) and n=4 (numeric,")
    print("50 digits), and against the")
    print("independently-validated dtau_dE(n) at n=2..6 (differentiate-back,")
    print("and over finite steps including apocentre, numeric).")

    if which == "all":
        clear_cache()
        verify_q_arrays()
        clear_cache()
        verify_integrand_vs_eq7()
        clear_cache()
        verify_zeta_vs_eq9()
        clear_cache()
        verify_zeta_quadrature()
        print("\nDelta-zeta_i(E,n) [Stages 7-10] complete and verified.")
