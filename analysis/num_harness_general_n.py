r"""
Issue #6: numerical validation harness for the general-n differential-level
formulas (Qi(n) from issue #1/#3, dtau/dE(n) from issue #4).

Per the scoping decision on issue #5 (see comments on #5/#6): the RK4/NUM
harness does NOT need issue #5's integrated closed form to exist. It can
validate the differential-level equations directly, self-contained in
u-space, by comparing two numerically-equivalent formulations of the exact
same physics:

1. EXACT system -- the raw regularized 2nd-order KS equation of motion
   for a single Jn zonal-harmonic term (thesis KS-Regularization_Brief.pdf
   Eq 2.55, P=0 and w*=0 -- the same conservative, time-independent-
   potential case established throughout this repo's Qi investigation):

       u_i'' + u_i/4 = -(1/(4w^2)) [ (Vn/2) u_i + (r/4) dVn/du_i ]     (i=1..4)
       dt/dE = r/(2w)                                    (thesis Eq 2.49+2.52)

   This does NOT use Qi(n) or dtau/dE(n) at all -- it is a direct,
   independent statement of the physics (raw Newton's-2nd-law-equivalent
   regularized ODE), so it is valid ground truth to check the VOP system
   below against.

2. VOP system -- the variation-of-parameters first-order system this repo
   has validated (thesis Eq 2.59, P=0, w*=0):

       dalpha_i/dE = Qi(n) sin(E/2)
       dbeta_i/dE  = -Qi(n) cos(E/2)
       dtau/dE     = (mu/8w^3) [1 + (n-1) J (R/r)^n Pn(z/r)]      (issue #4)

   with u(E) = alpha(E) cos(E/2) + beta(E) sin(E/2) reconstructed at each
   E, and t(E) = tau(E) - (1/w)(u . u*)   (thesis Eq 2.60).

Variation of parameters is an EXACT reformulation (not an approximation)
of system 1 into system 2 -- if Qi(n) and dtau/dE(n) are correct, the two
numerically-integrated trajectories must agree to numerical-integration
accuracy (solver tolerance), not just approximately. This is a decisive,
self-contained check requiring no Cartesian round-trip and no closed form.

At n=2,3,4 this exercises formulas already validated symbolically
(zero-residual sympy checks) against Sharma 1993 / the thesis -- a
regression check via an independent method. At n=5,6 (beyond anything
Sharma or the 2018 paper ever published) this is the ONLY ground truth
available, per the issue #5 scoping discussion.
"""

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

u1, u2, u3, u4, R, J, mu, w = sp.symbols('u1 u2 u3 u4 R J mu w', positive=True)
uvec = (u1, u2, u3, u4)

_xsym = sp.Symbol('x')
legendre_coeffs = {
    n: [float(c) for c in sp.Poly(sp.legendre(n, _xsym), _xsym).all_coeffs()[::-1]]
    for n in range(2, 8)
}


def r_expr(a, b, c, d): return a**2 + b**2 + c**2 + d**2
def z_expr(a, b, c, d): return 2 * (a * c + b * d)


def build_n(nval):
    """Symbolic Vn(u), DVu_i(u) (i=1..4), lambdified to fast numeric callables."""
    rr = r_expr(*uvec)
    zz = z_expr(*uvec)
    Vn_expr = mu * R**nval * J * rr**(-(nval + 1)) * sp.legendre(nval, zz / rr)
    dV = [sp.diff(Vn_expr, ui) for ui in uvec]

    f_Vn = sp.lambdify(uvec + (R, J, mu), Vn_expr, 'numpy')
    f_dV = [sp.lambdify(uvec + (R, J, mu), d, 'numpy') for d in dV]
    f_r = sp.lambdify(uvec, rr, 'numpy')
    return f_Vn, f_dV, f_r


def exact_rhs_factory(nval, Rv, Jv, muv, wv):
    f_Vn, f_dV, f_r = build_n(nval)

    def rhs(E, y):
        u = y[0:4]
        ustar = y[4:8]
        Vn = f_Vn(*u, Rv, Jv, muv)
        dV = np.array([f(*u, Rv, Jv, muv) for f in f_dV])
        r = f_r(*u)
        uacc = -u / 4 - (1.0 / (4 * wv**2)) * ((Vn / 2) * u + (r / 4) * dV)
        dt = r / (2 * wv)
        return np.concatenate([ustar, uacc, [dt]])
    return rhs


def vop_rhs_factory(nval, Rv, Jv, muv, wv):
    f_Vn, f_dV, f_r = build_n(nval)

    def rhs(E, y):
        alpha = y[0:4]
        beta = y[4:8]
        c, s = np.cos(E / 2), np.sin(E / 2)
        u = alpha * c + beta * s
        Vn = f_Vn(*u, Rv, Jv, muv)
        dV = np.array([f(*u, Rv, Jv, muv) for f in f_dV])
        r = f_r(*u)
        Qi = (1.0 / (2 * wv**2)) * ((Vn / 2) * u + (r / 4) * dV)
        dalpha = Qi * s
        dbeta = -Qi * c
        z = z_expr(*u)
        x = z / r
        Pn_val = sum(c_ * x**k for k, c_ in enumerate(legendre_coeffs[nval]))
        dtau = (muv / (8 * wv**3)) * (1 + (nval - 1) * Jv * (Rv / r)**nval * Pn_val)
        return np.concatenate([dalpha, dbeta, [dtau]])
    return rhs


def consistent_w(u0, ustar0, Rv, Jv, muv, nval):
    """w is NOT a free parameter -- it must satisfy the KS energy relation
    tying it to the chosen (u0, u0*) and the potential, w^2 = (mu - r*Vn) /
    (2r + 8|u*|^2) (derived from Sharma 1993's w=[1/2(K^2/r-1/2|xdot|^2-V)]^(1/2)
    plus the KS identity |L(u)v|^2 = r|v|^2 and xdot_i(u,u*,w) -- see comment
    on issue #6). Picking w independently of u0,u0* (as an earlier draft of
    this harness did) breaks the tau/t relation, NOT the Qi(n)/dtau(n)
    formulas -- verified by isolating J=0 (pure Kepler) and finding the
    same break there too."""
    f_Vn, f_dV, f_r = build_n(nval)
    r0 = f_r(*u0)
    V0 = f_Vn(*u0, Rv, Jv, muv)
    w2 = (muv - r0 * V0) / (2 * r0 + 8 * np.dot(ustar0, ustar0))
    return np.sqrt(w2)


def run_case(nval, Rv=0.2, Jv=1.0e-3, muv=1.0, Emax=16 * np.pi, npts=200):
    # u0, ustar0 chosen mutually orthogonal (u0 . ustar0 = 0) so that the
    # unperturbed r(E) = |u0|^2 cos^2(E/2) + 4|ustar0|^2 sin^2(E/2) stays
    # bounded well away from 0 for the whole oscillation (r_min ~ 0.49,
    # r_max ~ 8.69) -- an earlier, non-orthogonal choice let r(E) dip
    # toward a near-collision (r -> 1e-4) once the Jn force was added,
    # which is a genuine trajectory singularity for that IC, not a bug.
    # R is kept small relative to r_min so (R/r)^n stays a true small
    # perturbation up through n=6, where the physics itself (not just
    # this repo's formulas) has never been checked against anything.
    u0 = np.array([2.0, 1.0, 1.5, 1.2])
    ustar0 = np.array([0.09662558, -0.32887421, 0.05796199, 0.04056672])
    wv = consistent_w(u0, ustar0, Rv, Jv, muv, nval)
    t0 = 0.0
    y0_exact = np.concatenate([u0, ustar0, [t0]])

    alpha0 = u0.copy()
    beta0 = 2 * ustar0.copy()
    tau0 = (1.0 / wv) * np.dot(u0, ustar0)
    y0_vop = np.concatenate([alpha0, beta0, [tau0]])

    Es = np.linspace(0, Emax, npts)

    sol_exact = solve_ivp(exact_rhs_factory(nval, Rv, Jv, muv, wv), [0, Emax], y0_exact,
                           t_eval=Es, method='RK45', rtol=1e-12, atol=1e-13, dense_output=False)
    sol_vop = solve_ivp(vop_rhs_factory(nval, Rv, Jv, muv, wv), [0, Emax], y0_vop,
                         t_eval=Es, method='RK45', rtol=1e-12, atol=1e-13, dense_output=False)

    assert sol_exact.success and sol_vop.success, f"n={nval}: integration failed"

    u_exact = sol_exact.y[0:4, :]
    t_exact = sol_exact.y[8, :]

    alpha = sol_vop.y[0:4, :]
    beta = sol_vop.y[4:8, :]
    tau = sol_vop.y[8, :]
    c, s = np.cos(Es / 2), np.sin(Es / 2)
    u_vop = alpha * c[None, :] + beta * s[None, :]
    ustar_vop = 0.5 * (-alpha * s[None, :] + beta * c[None, :])
    t_vop = tau - (1.0 / wv) * np.sum(u_vop * ustar_vop, axis=0)

    u_err = np.max(np.linalg.norm(u_exact - u_vop, axis=0) / np.linalg.norm(u_exact, axis=0))
    t_err = np.max(np.abs(t_exact - t_vop) / np.maximum(np.abs(t_exact), 1e-12))
    return u_err, t_err


if __name__ == "__main__":
    print("--- issue #6: EXACT (raw u'' ODE) vs VOP (Qi(n)/dtau(n)) numerical agreement ---")
    print(f"{'n':>3} {'max rel u error':>18} {'max rel t error':>18}")
    for nval in (2, 3, 4, 5, 6):
        u_err, t_err = run_case(nval)
        status = "PASS" if (u_err < 1e-8 and t_err < 1e-8) else "FAIL"
        print(f"{nval:>3} {u_err:>18.3e} {t_err:>18.3e}  {status}")
        assert u_err < 1e-8 and t_err < 1e-8, f"n={nval}: VOP system diverges from exact ODE beyond solver tolerance"
    print("\nAll n=2..6 PASS: the Qi(n)/dtau(n) VOP system reproduces the raw regularized")
    print("u'' equation of motion to numerical-integration accuracy, including n=5,6 where")
    print("no published (Sharma 1993 / 2018 paper) ground truth exists at all.")
