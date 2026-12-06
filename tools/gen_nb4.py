"""Writes the input form of 4_Oblateness_Integration.nb (text and code cells,
no outputs) from the cell list below.

Usage, from the repo root (the output path is yours to choose):
    py -3 tools/gen_nb4.py nb4_input.nb
Then evaluate it and save it with its outputs using tools/run_notebook.wls
(README section 3). The committed notebook is that runner's output.

Code cells hold one Wolfram Language expression each, stored as
Cell[BoxData["..."], "Input"] (the format notebook 2 uses). Text uses
\\[Name] escapes so the file stays ASCII."""
import sys

E = r"\[CapitalEpsilon]"

cells = []


def title(t): cells.append(("Title", t))
def section(t): cells.append(("Section", t))
def text(t): cells.append(("Text", t))
def code(t): cells.append(("Input", t.replace("EE", E)))


title("Integrated KS element expressions for a zonal harmonic J_n of any degree")
text(r"Issue #5. Derives \[Tau](E, n) and \[CapitalDelta]\[Zeta]_i(E, n) for one J_n term of any degree n: the general "
     r"form of the 2018 paper's Eqs. (8)-(9), which are the thesis's Eqs. (3.9)-(3.10). The route is the thesis's "
     r"Chapter 3: \[Alpha]_i', \[Beta]_i' and \[Tau]' from the potential (2.56, 2.59, 3.1, 3.4); the Keplerian "
     r"substitution r = a \[CapitalPhi], z/r = A1/\[CapitalPhi] (3.5); u_i sin(E/2) and u_i cos(E/2) as q-triples (3.8); "
     r"reduction to cos^m E and sin E cos^m E over powers of \[CapitalPhi]; and integration with the transcendental "
     r"functions \[CapitalLambda]_p^kn. Every step is checked with exact symbolic identities. Section 7 compares "
     r"n = 2, 3, 4 with the thesis, the paper and the FORTRAN code (AJ234n.F, subroutine delab). Section 9 runs "
     r"the paper's bilinear-relation check, Eq. (10). "
     r"E is written \[CapitalEpsilon] here, since E is Euler's number in Mathematica. Evaluate top to bottom in a fresh "
     r"kernel, never in the same kernel as notebooks 1-3.")

section("1. KS element equations for one J_n term")
text(r"r = |u|^2 and z = x3 = 2(u1 u3 + u2 u4). V is the J_n term of the zonal potential (thesis 3.1). "
     r"\[Alpha]_i' = Q_i sin(E/2) and \[Beta]_i' = -Q_i cos(E/2), with "
     r"Q_i = (1/(2 w^2)) [(V/2) u_i + (r/4) \[PartialD]V/\[PartialD]u_i] (thesis 2.59 and 3.4, for P = 0 and w' = 0); "
     r"\[Tau]' is thesis 2.56.")
code('ClearAll["Global`*"]')
code("{uvec = {u1, u2, u3, u4}, rKS = u1^2 + u2^2 + u3^2 + u4^2, zKS = 2 (u1 u3 + u2 u4)};")
code("V[n_][r_, z_] := mu/r J[n] (R/r)^n LegendreP[n, z/r]")
code("Qu[n_, i_] := 1/(2 w^2) (V[n][rKS, zKS]/2 uvec[[i]] + rKS/4 D[V[n][rKS, zKS], uvec[[i]]])")
code("tauStar[n_] := 1/(8 w^3) (mu - 2 rKS V[n][rKS, zKS]) - rKS/(16 w^3) uvec . D[V[n][rKS, zKS], {uvec}]")
text(r"V depends on u only through r and z, so \[PartialD]V/\[PartialD]u_i = 2 u_i \[PartialD]V/\[PartialD]r + "
     r"2 u_k \[PartialD]V/\[PartialD]z with k = i + 2 (u5 = u1, u6 = u2), i.e. Q_i = cI u_i + cK u_k. With x = z/r, "
     r"cI and cK are \[Mu] J_n R^n/(4 w^2 r^(n+1)) times polynomials PI(x) and PK(x).")
code("cI[n_] := 1/(2 w^2) (V[n][r, z]/2 + r/2 D[V[n][r, z], r])")
code("cK[n_] := 1/(2 w^2) r/2 D[V[n][r, z], z]")
code("kOf[i_] := Mod[i + 1, 4] + 1")
code("PI[n_] := Expand[Together[cI[n] 4 w^2 r^(n + 1)/(mu J[n] R^n) /. z -> x r]]")
code("PK[n_] := Expand[Together[cK[n] 4 w^2 r^(n + 1)/(mu J[n] R^n) /. z -> x r]]")
text(r"Checks, each {0}: the split of Q_i for n = 2..6, i = 1..4; PI = -n P_n(x) - x P_n'(x) and PK = P_n'(x) for "
     r"n = 2..10; and \[Tau]' = (\[Mu]/8w^3)[1 + (n - 1) J_n (R/r)^n P_n(z/r)] for n = 2..6. The coefficient is "
     r"(n - 1), not the (n + 1) printed in thesis 3.3 and paper Eq. 2 (issue #4).")
code("Union[Flatten[Table[Together[Qu[n, i] - (cI[n] uvec[[i]] + cK[n] uvec[[kOf[i]]] /. {r -> rKS, z -> zKS})], "
     "{n, 2, 6}, {i, 1, 4}]]]")
code("Union[Flatten[Table[{PI[n] - Expand[-n LegendreP[n, x] - x D[LegendreP[n, x], x]], "
     "PK[n] - Expand[D[LegendreP[n, x], x]]}, {n, 2, 10}]]]")
code("Union[Table[Together[tauStar[n] - mu/(8 w^3) (1 + (n - 1) J[n] (R/rKS)^n LegendreP[n, zKS/rKS])], {n, 2, 6}]]")

section(r"2. The printed Q_i and d\[Zeta]_i/dE at J2, J3, J4")
text(r"Thesis 3.4 (the paper's Q_i) and thesis 3.7 (paper Eq. 7) as printed, as {coefficient of u_i, of u_k} and "
     r"{of q^(i), of q^(k)}, divided by the derivation. 3.4 is right at J2, a factor 3 short at J3 and the wrong "
     r"shape at J4 (issue #1). 3.7 has the right shape at all three degrees but is exactly twice Q_i sin(E/2): "
     r"u_i sin(E/2) = (1/2)(q0 + q1 cos E + q2 sin E) (thesis 3.8), and the 1/2 was dropped. AJ234n.F keeps it "
     r"(section 7).")
code("QOurs[n_] := mu J[n] R^n/(4 w^2 r^(n + 1)) {PI[n], PK[n]}")
code("QPrinted = {mu/(8 w^2) 2 J[2] R^2/r^3 {1 - 6 x^2, 3 x}, mu/(8 w^2) J[3] R^3/r^4 {4 x - 10 x^3, 5 x^2 - 1}, "
     "mu/(8 w^2) 3 J[4] R^4/r^5 {70 x^4 + 45 x^2 - 6, 35 x^3 - 30 x}};")
code("dzPrinted = {mu/(8 w^2) 2 J[2] R^2/r^3 {1 - 6 x^2, 3 x}, mu/(8 w^2) 3 J[3] R^3/r^4 {4 x - 10 x^3, 5 x^2 - 1}, "
     "mu/(8 w^2) J[4] R^4/r^5 {-3 + 45 x^2 - 70 x^4, 35 x^3 - 15 x}};")
code('Grid[Prepend[Table[{n, Together[QPrinted[[n - 1]]/QOurs[n]], Together[dzPrinted[[n - 1]]/(QOurs[n]/2)]}, '
     '{n, 2, 4}], {"n", "thesis 3.4 / Q_i", "thesis 3.7 / (Q_i sin(E/2))"}], Frame -> All]')

section("3. Keplerian substitution and the q-triples")
text(r"Thesis 3.5: with E_K = E - \[Sigma], r = a(1 - e cos E_K) = a \[CapitalPhi] and z/r = sin I sin(\[Theta] + "
     r"\[Omega]) = \[Xi] cos \[Theta] + \[Eta] sin \[Theta] = A1/\[CapitalPhi], where \[CapitalPhi] = 1 + \[Gamma] cos E + "
     r"\[CurlyPhi] sin E and A1 = A00 + A01 cos E + A02 sin E. Thesis 3.8: with u_i = \[Alpha]_i cos(E/2) + "
     r"\[Beta]_i sin(E/2), u_i sin(E/2) and u_i cos(E/2) are (1/2)(q0 + q1 cos E + q2 sin E) with (q0, q1, q2) = "
     r"(\[Beta]_i, -\[Beta]_i, \[Alpha]_i) and (\[Alpha]_i, \[Alpha]_i, \[Beta]_i). Checks, each {0, 0}.")
code("Phi = 1 + gam Cos[EE] + phi Sin[EE];")
code("A1 = A00 + A01 Cos[EE] + A02 Sin[EE];")
code("geo = {gam -> -e Cos[sig], phi -> -e Sin[sig]};")
code("Avals = {A00 -> -e xi, A01 -> xi Cos[sig] - eta Sqrt[1 - e^2] Sin[sig], "
     "A02 -> xi Sin[sig] + eta Sqrt[1 - e^2] Cos[sig]};")
code("With[{EK = EE - sig}, Simplify[TrigExpand[{a (1 - e Cos[EK]) - (a Phi /. geo), "
     "xi (Cos[EK] - e) + eta Sqrt[1 - e^2] Sin[EK] - (A1 /. Avals)}]]]")
code("Simplify[TrigReduce[{(al Cos[EE/2] + be Sin[EE/2]) Sin[EE/2] - (be - be Cos[EE] + al Sin[EE])/2, "
     "(al Cos[EE/2] + be Sin[EE/2]) Cos[EE/2] - (al + al Cos[EE] + be Sin[EE])/2}]]")
code("qE[q0_, q1_, q2_] := q0 + q1 Cos[EE] + q2 Sin[EE]")
text(r"So for one J_n term, with 1/r^(n+1) = 1/(a \[CapitalPhi])^(n+1) and x^d = A1^d/\[CapitalPhi]^d: "
     r"d\[Zeta]_i/dE = (1/2)[cI q^(i)(E) + cK q^(k)(E)], where \[Zeta]_i = \[Alpha]_i takes the sin(E/2) triples and "
     r"d\[Beta]_i/dE is minus the same expression with the cos(E/2) triples; and d\[Tau]/dE = (\[Mu]/8w^3)[1 + (n - 1) "
     r"J_n (R/r)^n P_n(x)]. Degree d of PI or PK gives a term q(E) A1^d/\[CapitalPhi]^(n+1+d); degree d of P_n gives "
     r"A1^d/\[CapitalPhi]^(n+d). Check: {{0, 0}}.")
code("dzetadE[n_] := mu J[n] R^n/(8 w^2 a^(n + 1)) Sum[(Coefficient[PI[n], x, d] qE[qi0, qi1, qi2] + "
     "Coefficient[PK[n], x, d] qE[qk0, qk1, qk2]) A1^d/Phi^(n + 1 + d), {d, 0, n}]")
code("dtaudE[n_] := mu/(8 w^3) (1 + (n - 1) J[n] (R/a)^n Sum[Coefficient[LegendreP[n, x], x, d] A1^d/Phi^(n + d), "
     "{d, 0, n}])")
code("Union[Table[Together[{dzetadE[n] - (1/2 (cI[n] qE[qi0, qi1, qi2] + cK[n] qE[qk0, qk1, qk2]) /. "
     "{r -> a Phi, z -> a A1}), dtaudE[n] - (mu/(8 w^3) (1 + (n - 1) J[n] (R/r)^n LegendreP[n, z/r]) /. "
     "{r -> a Phi, z -> a A1})}], {n, 2, 6}]]")

section("4. Coefficient arrays for any degree")
text(r"Each numerator A1^d or q(E) A1^d is reduced, with sin^2 E = 1 - cos^2 E, to an array {X, Y}: "
     r"\[Sum]_m X_m cos^m E + sin E \[Sum]_m Y_m cos^m E. Multiplying an array by t0 + t1 cos E + t2 sin E gives "
     r"X'_m = t0 X_m + t1 X_(m-1) + t2 (Y_m - Y_(m-2)) and Y'_m = t0 Y_m + t1 Y_(m-1) + t2 X_m. With (t0, t1, t2) = "
     r"(A00, A01, A02) this generates the thesis's A arrays (A_(d-1)m is the array of A1^d); with the q-triple it "
     r"generates its B, C, D, F (the arrays of q A1^2, q A1, q A1^3, q A1^4), and every higher one. raise is this "
     r"rule; canon reduces a product directly. Check: True.")
code("raise[{X_List, Y_List}, {t0_, t1_, t2_}] := Module[{xx, yy}, xx[m_] := If[0 <= m < Length[X], X[[m + 1]], 0]; "
     "yy[m_] := If[0 <= m < Length[Y], Y[[m + 1]], 0]; {Table[Expand[t0 xx[m] + t1 xx[m - 1] + t2 (yy[m] - yy[m - 2])], "
     "{m, 0, Length[X]}], Table[Expand[t0 yy[m] + t1 yy[m - 1] + t2 xx[m]], {m, 0, Length[X] - 1}]}]")
code("Aarr[0] = {{1}, {}};")
code("Aarr[d_Integer?Positive] := Aarr[d] = raise[Aarr[d - 1], {A00, A01, A02}]")
code("qarr[d_, q_List] := raise[Aarr[d], q]")
code("canon[expr_] := Module[{c, s, rem}, rem = Expand[PolynomialRemainder[Expand[expr /. {Cos[EE] -> c, "
     "Sin[EE] -> s}], s^2 + c^2 - 1, s]]; {CoefficientList[Coefficient[rem, s, 0], c], "
     "CoefficientList[Coefficient[rem, s, 1], c]}]")
code("sameArr[u_, v_] := Length[u[[1]]] == Length[v[[1]]] && Length[u[[2]]] == Length[v[[2]]] && "
     "Union[Expand[Flatten[u] - Flatten[v]]] === {0}")
code("And @@ Table[sameArr[Aarr[d], canon[A1^d]] && sameArr[qarr[d, {q0, q1, q2}], canon[qE[q0, q1, q2] A1^d]], "
     "{d, 1, 8}]")
text(r"The printed arrays (thesis Ch. 3, identical in the paper's appendix), resolved through the printed "
     r"definitions of A10..A38, against raise. Listed are the {part, index} entries that differ (part 1: "
     r"cos^m E terms, part 2: sin E cos^m E terms). As printed, A30 = A00 A21 + A02 A24, so A30 (and F0, F1, F6, "
     r"which contain it) differ; with A30 = A00 A20 + A02 A24 every array agrees. AJ234n.F computes "
     r"A30 = A10^2 + A13^2, which is the corrected value.")
code("printedA = {A10 -> A00^2 + A02^2, A11 -> 2 A00 A01, A12 -> A01^2 - A02^2, A13 -> 2 A00 A02, "
     "A14 -> 2 A01 A02, A20 -> A00 A10 + A02 A13, A21 -> A00 A11 + A01 A10 + A02 A14, "
     "A22 -> A00 A12 + A01 A11 - A02 A13, A23 -> A01 A12 - A02 A14, A24 -> A00 A13 + A02 A10, "
     "A25 -> A00 A14 + A01 A13 + A02 A11, A26 -> A01 A14 + A02 A12, A30 -> A00 A21 + A02 A24, "
     "A31 -> A00 A21 + A01 A20 + A02 A25, A32 -> A00 A22 + A01 A21 + A02 (A26 - A24), "
     "A33 -> A00 A23 + A01 A22 - A02 A25, A34 -> A01 A23 - A02 A26, A35 -> A00 A24 + A02 A20, "
     "A36 -> A00 A25 + A01 A24 + A02 A21, A37 -> A00 A26 + A01 A25 + A02 A22, A38 -> A01 A26 + A02 A23};")
code("correctedA = printedA /. HoldPattern[A30 -> _] :> (A30 -> A00 A20 + A02 A24);")
code('printedArr = <|"A1x" -> {{A10, A11, A12}, {A13, A14}}, "A2x" -> {{A20, A21, A22, A23}, {A24, A25, A26}}, '
     '"A3x" -> {{A30, A31, A32, A33, A34}, {A35, A36, A37, A38}}, '
     '"C" -> {{A00 q0 + A02 q2, A00 q1 + A01 q0, A01 q1 - A02 q2}, {A00 q2 + A02 q0, A01 q2 + A02 q1}}, '
     '"B" -> {{A10 q0 + A13 q2, A10 q1 + A11 q0 + A14 q2, A11 q1 + A12 q0 - A13 q2, A12 q1 - A14 q2}, '
     '{A10 q2 + A13 q0, A11 q2 + A13 q1 + A14 q0, A12 q2 + A14 q1}}, '
     '"D" -> {{A20 q0 + A24 q2, A20 q1 + A21 q0 + A25 q2, A21 q1 + A22 q0 + (A26 - A24) q2, '
     'A22 q1 + A23 q0 - A25 q2, A23 q1 - A26 q2}, {A20 q2 + A24 q0, A21 q2 + A24 q1 + A25 q0, '
     'A22 q2 + A25 q1 + A26 q0, A23 q2 + A26 q1}}, '
     '"F" -> {{A35 q2 + A30 q0, A30 q1 + A31 q0 + A36 q2, A31 q1 + A32 q0 + (A37 - A35) q2, '
     'A32 q1 + A33 q0 + (A38 - A36) q2, A33 q1 + A34 q0 - A37 q2, A34 q1 - A38 q2}, '
     '{A30 q2 + A35 q0, A31 q2 + A35 q1 + A36 q0, A32 q2 + A36 q1 + A37 q0, A33 q2 + A37 q1 + A38 q0, '
     'A34 q2 + A38 q1}}|>;')
code('derivedArr = <|"A1x" -> Aarr[2], "A2x" -> Aarr[3], "A3x" -> Aarr[4], "C" -> qarr[1, {q0, q1, q2}], '
     '"B" -> qarr[2, {q0, q1, q2}], "D" -> qarr[3, {q0, q1, q2}], "F" -> qarr[4, {q0, q1, q2}]|>;')
code("diffPos[name_, rules_] := Position[Expand[FixedPoint[Expand[# /. rules] &, printedArr[name]] - "
     "derivedArr[name]], Except[0], {2}, Heads -> False]")
code('Grid[Prepend[Table[{name, diffPos[name, printedA], diffPos[name, correctedA]}, {name, Keys[printedArr]}], '
     '{"array", "differs as printed", "differs with A30 corrected"}], Frame -> All]')

section(r"5. The transcendental functions \[CapitalLambda]_p^kn")
text(r"\[CapitalLambda]_p^kn = \[Integral] cos^k E sin^n E/\[CapitalPhi]^p dE, by the recursion printed in the "
     r"thesis and the paper, with two corrections, both checked below. \[CapitalLambda]_p^00 has (p - 1)(1 - e^2) in "
     r"its denominator, not the printed (p - 1) Sqrt[1 - e^2] (AJ234n.F has ETA2 = 1 - e^2). \[CapitalLambda]_1^00 "
     r"carries + \[Pi] nrev, nrev = Floor[(E - \[Sigma] + \[Pi])/(2 \[Pi])]: tan^-1(... tan((E - \[Sigma])/2)) drops "
     r"by \[Pi] at every apocentre, every \[CapitalLambda]_p^00 inherits the drop, and a step across one is otherwise "
     r"wrong. In the recursion, (e^2 - \[Gamma]^2)/\[CurlyPhi] = \[CurlyPhi], so \[CurlyPhi] = 0 is a removable 0/0.")
code("ig[p_, k_, n_] := Cos[EE]^k Sin[EE]^n/Phi^p")
code("{Lam[0, 0, 0] = EE, Lam[0, 1, 0] = Sin[EE], Lam[0, 0, 1] = -Cos[EE]};")
code("Lam[1, 0, 0] = 2/Sqrt[1 - e^2] (ArcTan[Sqrt[(1 + e)/(1 - e)] Tan[(EE - sig)/2]] + Pi nrev);")
code("Lam[p_Integer, 0, 0] /; p > 1 := Lam[p, 0, 0] = 1/((p - 1) (1 - e^2)) (e Sin[EE - sig]/Phi^(p - 1) + "
     "(2 p - 3) Lam[p - 1, 0, 0] - (p - 2) Lam[p - 2, 0, 0])")
code("Gam01[p_] := -1/((p - 1) e Phi^(p - 1))")
code("Gam10[p_] := (Lam[p, 0, 0] - Lam[p - 1, 0, 0])/e")
code("Lam[p_Integer, 0, 1] /; p > 1 := Lam[p, 0, 1] = Gam10[p] Sin[sig] + Gam01[p] Cos[sig]")
code("Lam[p_Integer, 1, 0] /; p > 1 := Lam[p, 1, 0] = Gam10[p] Cos[sig] - Gam01[p] Sin[sig]")
code("Lam[p_Integer, m_Integer, 0] /; p > 2 && m > 1 := Lam[p, m, 0] = 1/e^2 ((e^2 - gam^2) Lam[p, m - 2, 0] - "
     "gam (Lam[p, m - 1, 0] - Lam[p - 1, m - 1, 0]) + (e^2 - gam^2)/phi (Lam[p, m - 2, 1] - Lam[p - 1, m - 2, 1]))")
code("Lam[p_Integer, m_Integer, 1] /; p > 2 && m > 0 := Lam[p, m, 1] = 1/e^2 (phi (Lam[p - 1, m, 0] - Lam[p, m, 0]) + "
     "gam (Lam[p - 1, m - 1, 1] - Lam[p, m - 1, 1]) - gam phi Lam[p, m - 1, 0])")
text(r"Checks. Base: d\[CapitalLambda]_1^00/dE - 1/\[CapitalPhi] = 0, and with the branch term \[CapitalLambda]_1^00 "
     r"is continuous through apocentre (both one-sided limits \[Pi]/2). Recursion: each step is verified for "
     r"symbolic p and m. Its right-hand side is differentiated with every \[CapitalLambda] on it replaced by a "
     r"function LL whose derivative is its integrand, and the result must equal the integrand of the left-hand "
     r"side. By induction this covers every \[CapitalLambda] the recursion produces. Expected: 0, {\[Pi]/2, \[Pi]/2}, "
     r"then True for the five steps, and False for the step with the printed Sqrt[1 - e^2].")
code("FullSimplify[D[Lam[1, 0, 0], EE] - (1/Phi /. geo), 0 < e < 1]")
code("{Limit[ArcTan[Sqrt[(1 + e)/(1 - e)] Tan[th/2]], th -> Pi, Direction -> 1, Assumptions -> 0 < e < 1], "
     "Limit[ArcTan[Sqrt[(1 + e)/(1 - e)] Tan[th/2]] + Pi, th -> Pi, Direction -> -1, Assumptions -> 0 < e < 1]}")
code("dLL[expr_] := D[expr, EE] /. Derivative[1][LL[pp_, kk_, nn_]][EE] :> ig[pp, kk, nn]")
code("stepResidual[integrand_, rhs_, mult_] := Expand[((dLL[rhs] - integrand) /. Phi -> Ps) Ps^p mult] /. Ps -> Phi")
code("trigZeroQ[expr_] := Module[{c, s, num}, num = Numerator[Together[expr /. {Cos[EE] -> c, Sin[EE] -> s}]]; "
     "Expand[PolynomialRemainder[Expand[num], s^2 + c^2 - 1, s]] === 0]")
code('{"Lambda_p^00", Simplify[TrigExpand[stepResidual[ig[p, 0, 0], 1/((p - 1) (1 - e^2)) (e Sin[EE - sig]/'
     'Phi^(p - 1) + (2 p - 3) LL[p - 1, 0, 0][EE] - (p - 2) LL[p - 2, 0, 0][EE]), 1] /. geo]] === 0}')
code('{"Lambda_p^01", Simplify[TrigExpand[stepResidual[ig[p, 0, 1], (LL[p, 0, 0][EE] - LL[p - 1, 0, 0][EE])/e '
     'Sin[sig] - 1/((p - 1) e Phi^(p - 1)) Cos[sig], 1] /. geo]] === 0}')
code('{"Lambda_p^10", Simplify[TrigExpand[stepResidual[ig[p, 1, 0], (LL[p, 0, 0][EE] - LL[p - 1, 0, 0][EE])/e '
     'Cos[sig] + 1/((p - 1) e Phi^(p - 1)) Sin[sig], 1] /. geo]] === 0}')
code('{"Lambda_p^m0", trigZeroQ[stepResidual[ig[p, m, 0], 1/e^2 ((e^2 - gam^2) LL[p, m - 2, 0][EE] - '
     'gam (LL[p, m - 1, 0][EE] - LL[p - 1, m - 1, 0][EE]) + (e^2 - gam^2)/phi (LL[p, m - 2, 1][EE] - '
     'LL[p - 1, m - 2, 1][EE])), Cos[EE]^(2 - m)] /. e -> Sqrt[gam^2 + phi^2]]}')
code('{"Lambda_p^m1", trigZeroQ[stepResidual[ig[p, m, 1], 1/e^2 (phi (LL[p - 1, m, 0][EE] - LL[p, m, 0][EE]) + '
     'gam (LL[p - 1, m - 1, 1][EE] - LL[p, m - 1, 1][EE]) - gam phi LL[p, m - 1, 0][EE]), Cos[EE]^(1 - m)] /. '
     'e -> Sqrt[gam^2 + phi^2]]}')
code('{"Lambda_p^00 as printed", Simplify[TrigExpand[stepResidual[ig[p, 0, 0], 1/((p - 1) Sqrt[1 - e^2]) '
     '(e Sin[EE - sig]/Phi^(p - 1) + (2 p - 3) LL[p - 1, 0, 0][EE] - (p - 2) LL[p - 2, 0, 0][EE]), 1] /. geo]] === 0}')

section(r"6. \[Tau](E, n) and \[CapitalDelta]\[Zeta]_i(E, n) for any n")
text(r"LamI[p, k, n] stands for \[CapitalLambda]_p^kn (Lam evaluates it). blocks[{X, Y}, p] is the bracket of thesis "
     r"3.9-3.10, \[Sum]_m X_m \[CapitalLambda]_p^m0 + \[Sum]_m Y_m \[CapitalLambda]_p^m1. tauJ[n] and zetaJ[n] are the "
     r"J_n terms of \[Tau](E) and \[CapitalDelta]\[Zeta]_i(E), the general forms of thesis 3.9 and 3.10: "
     r"\[CapitalDelta]\[Zeta]_i = \[Mu] J_n R^n/(8 w^2 a^(n+1)) \[Sum]_d [PI_d blocks(q^(i) A1^d, n+1+d) + "
     r"PK_d blocks(q^(k) A1^d, n+1+d)], \[Tau] = (\[Mu]/8w^3)[E + (n - 1) J_n (R/a)^n \[Sum]_d P_(n,d) "
     r"blocks(A1^d, n+d)], with PI_d, PK_d, P_(n,d) the coefficients of x^d in PI, PK, P_n. A step from E0 to E1: "
     r"\[Tau]_f = \[Tau]_0 + [\[Tau]] from E0 to E1; \[Alpha]_if = \[Alpha]_i0 + [zetaJ] with the sin(E/2) triples; "
     r"\[Beta]_if = \[Beta]_i0 - [zetaJ] with the cos(E/2) triples (the minus of thesis 3.4; AJ234n.F applies it "
     r"as BETA - DBETA).")
code("blocks[{X_List, Y_List}, p_] := Sum[X[[m + 1]] LamI[p, m, 0], {m, 0, Length[X] - 1}] + "
     "Sum[Y[[m + 1]] LamI[p, m, 1], {m, 0, Length[Y] - 1}]")
code("tauJ[n_] := mu/(8 w^3) (n - 1) J[n] (R/a)^n Sum[Coefficient[LegendreP[n, x], x, d] blocks[Aarr[d], n + d], "
     "{d, 0, n}]")
code("zetaJ[n_] := mu J[n] R^n/(8 w^2 a^(n + 1)) Sum[Coefficient[PI[n], x, d] blocks[qarr[d, {qi0, qi1, qi2}], "
     "n + 1 + d] + Coefficient[PK[n], x, d] blocks[qarr[d, {qk0, qk1, qk2}], n + 1 + d], {d, 0, n}]")
text(r"Checks. d/dE of tauJ[n] and zetaJ[n], each \[CapitalLambda] differentiated to its integrand, equals the J_n "
     r"terms of d\[Tau]/dE and d\[Zeta]_i/dE of section 3 identically, n = 2..8 (\[CapitalPhi] is kept as a symbol Ps, "
     r"which makes this a stronger identity): True. And every \[CapitalLambda] those need is reached by the "
     r"recursion: {number needed, number in the closure, highest p, True}.")
code("toLL[expr_] := expr /. LamI[pp_, kk_, nn_] :> LL[pp, kk, nn][EE]")
code("And @@ Table[trigZeroQ[(dLL[toLL[tauJ[n]]] - (dtaudE[n] - mu/(8 w^3))) /. Phi -> Ps] && "
     "trigZeroQ[(dLL[toLL[zetaJ[n]]] - dzetadE[n]) /. Phi -> Ps], {n, 2, 8}]")
code("refs[{p_, 0, 0}] /; p > 1 := {{p - 1, 0, 0}, {p - 2, 0, 0}}")
code("refs[{p_, 0, 1}] /; p > 1 := {{p, 0, 0}, {p - 1, 0, 0}}")
code("refs[{p_, 1, 0}] /; p > 1 := {{p, 0, 0}, {p - 1, 0, 0}}")
code("refs[{p_, m_, 0}] /; p > 2 && m > 1 := {{p, m - 2, 0}, {p, m - 1, 0}, {p - 1, m - 1, 0}, {p, m - 2, 1}, "
     "{p - 1, m - 2, 1}}")
code("refs[{p_, m_, 1}] /; p > 2 && m > 0 := {{p - 1, m, 0}, {p, m, 0}, {p - 1, m - 1, 1}, {p, m - 1, 1}, {p, m - 1, 0}}")
code("refs[{0, 0, 0} | {0, 1, 0} | {0, 0, 1} | {1, 0, 0}] := {}")
code("refs[t_] := {undefined[t]}")
code("With[{needed = Union[Cases[Table[{tauJ[n], zetaJ[n]}, {n, 2, 8}], LamI[pp_, kk_, nn_] :> {pp, kk, nn}, "
     "Infinity]]}, Module[{cl = FixedPoint[Union[#, Select[Flatten[refs /@ #, 1], ListQ]] &, needed]}, "
     "{Length[needed], Length[cl], Max[cl[[All, 1]]], FreeQ[refs /@ cl, undefined]}]]")

section("7. n = 2, 3, 4 against the thesis, the paper and AJ234n.F")
text(r"Every term of zetaJ[n] and tauJ[n] is a coefficient times one bracket (array, \[CapitalLambda] order p), so "
     r"the comparison is a table of coefficients, relative to \[Mu] J_n R^n/(8 w^2 a^(n+1)) for "
     r"\[CapitalDelta]\[Zeta] and to (\[Mu]/8w^3) J_n (R/a)^n for \[Tau]. The printed \[CapitalLambda] orders are "
     r"checked to be n + 1 + d (\[CapitalDelta]\[Zeta]) and n + d (\[Tau]). Thesis 3.10 = paper Eq. 9 as printed: "
     r"2x the derivation throughout (the 1/2 of thesis 3.8, as in 3.7), and, against its own 3.7, C^(i) for C^(k) "
     r"at J2, +q^(k) for -q^(k) at J3, +70 F for -70 F and -30 C for -15 C at J4. AJ234n.F (delab: t1..t12 times "
     r"acj(n), w2 = w^2): equal to the derivation at J2 and J3; at J4 it implements the printed J4 Q_i of thesis "
     r"3.4 (section 2). Its coding slips do not show in the table; running delab against quadrature confirms each "
     r"(README section 6): t7 pairs q1 with \[CapitalLambda]^01 and q2 with \[CapitalLambda]^10 (swapped); AL40(8) "
     r"(\[CapitalLambda]_7^40, J3, in t5) and AL10(10), AL20(10) (\[CapitalLambda]_9^10, \[CapitalLambda]_9^20, J4, "
     r"in t8) are never set. Thesis 3.9 = paper Eq. 8: equal to \[Tau](E, n), which uses (n - 1). AJ234n.F's tao "
     r"terms have the same coefficients, but its J3 term multiplies the -3 by the A1^2 array instead of A1, and all "
     r"three are stored at an index (kk) that delab never sets.")
code('arrName = {"q", "C", "B", "D", "F", "G", "H", "K", "L"};')
code('printedZ = <|2 -> {2, {{1, "i", 0, 3}, {-6, "i", 2, 5}, {3, "i", 1, 4}}}, 3 -> {3, {{4, "i", 1, 5}, '
     '{-10, "i", 3, 7}, {5, "k", 2, 6}, {1, "k", 0, 4}}}, 4 -> {1, {{70, "i", 4, 9}, {45, "i", 2, 7}, {-3, "i", 0, 5}, '
     '{35, "k", 3, 8}, {-30, "k", 1, 6}}}|>;')
code('fortranZ = <|2 -> {1, {{1, "i", 0, 3}, {-6, "i", 2, 5}, {3, "k", 1, 4}}}, 3 -> {3/2, {{4, "i", 1, 5}, '
     '{-10, "i", 3, 7}, {5, "k", 2, 6}, {-1, "k", 0, 4}}}, 4 -> {1/4, {{70, "i", 4, 9}, {45, "i", 2, 7}, '
     '{-6, "i", 0, 5}, {35, "k", 3, 8}, {-30, "k", 1, 6}}}|>;')
code('printedT = <|2 -> {1/2, {{-1, 0, 2}, {3, 2, 4}}}, 3 -> {1, {{5, 3, 6}, {-3, 1, 4}}}, '
     '4 -> {3/8, {{35, 4, 8}, {-30, 2, 6}, {3, 0, 4}}}|>;')
code("And @@ Flatten[{Table[#[[4]] == n + 1 + #[[3]] & /@ tab[n][[2]], {tab, {printedZ, fortranZ}}, {n, 2, 4}], "
     "Table[#[[3]] == n + #[[2]] & /@ printedT[n][[2]], {n, 2, 4}]}]")
code("coefZ[tab_, n_, part_, d_] := tab[n][[1]] Total[Cases[tab[n][[2]], {c_, part, d, _} :> c]]")
code("zetaRow[n_, part_, d_] := With[{o = Coefficient[If[part == \"i\", PI[n], PK[n]], x, d], "
     "p9 = coefZ[printedZ, n, part, d], f = coefZ[fortranZ, n, part, d]}, {arrName[[d + 1]] <> \"(\" <> part <> \")\", "
     "n + 1 + d, o, p9, If[o =!= 0, p9/o, \"-\"], f, If[o =!= 0, f/o, \"-\"]}]")
code('zetaTable[n_] := Grid[Prepend[Select[Flatten[Table[zetaRow[n, part, d], {part, {"i", "k"}}, {d, 0, n}], 1], '
     '#[[3]] =!= 0 || #[[4]] =!= 0 || #[[6]] =!= 0 &], {"J" <> ToString[n] <> " block", "Lambda order", "derived", '
     '"thesis 3.10", "ratio", "AJ234n.F", "ratio"}], Frame -> All]')
code("Column[{zetaTable[2], zetaTable[3], zetaTable[4]}, Spacings -> 1]")
code('tauTable[n_] := Grid[Prepend[Table[With[{o = (n - 1) Coefficient[LegendreP[n, x], x, d], '
     'pr = printedT[n][[1]] Total[Cases[printedT[n][[2]], {c_, d, _} :> c]]}, {"A1^" <> ToString[d], n + d, o, pr, '
     'pr/o}], {d, Select[Range[0, n], Coefficient[LegendreP[n, x], x, #] =!= 0 &]}], {"J" <> ToString[n] <> " block", '
     '"Lambda order", "derived", "thesis 3.9", "ratio"}], Frame -> All]')
code("Column[{tauTable[2], tauTable[3], tauTable[4]}, Spacings -> 1]")

section("8. J5, J6 and beyond")
text(r"No closed form beyond J4 has been published. The derivation gives every degree the same way: the "
     r"coefficients PI_d, PK_d (\[CapitalDelta]\[Zeta]) and (n - 1) P_(n,d) (\[Tau]) on the arrays q A1^d and "
     r"A1^d, with \[CapitalLambda] orders n + 1 + d and n + d. Arrays past F (G = q A1^5, H = q A1^6, ...) come "
     r"from raise. Below: Q_i at J5 and J6 in the form of thesis 3.4, then the \[CapitalDelta]\[Zeta]_i and \[Tau] "
     r"brackets, written with blk[array, p] for \[Sum]_m X_m \[CapitalLambda]_p^m0 + \[Sum]_m Y_m "
     r"\[CapitalLambda]_p^m1.")
code("Table[{n, QOurs[n]}, {n, 5, 6}] // TableForm")
code('zetaBrackets[n_] := mu J[n] R^n/(8 w^2 a^(n + 1)) Total[Flatten[Table[Coefficient[If[part == "i", PI[n], PK[n]], '
     'x, d] blk[arrName[[d + 1]] <> "(" <> part <> ")", n + 1 + d], {part, {"i", "k"}}, {d, 0, n}]]]')
code('tauBrackets[n_] := mu/(8 w^3) (n - 1) J[n] (R/a)^n Total[Table[Coefficient[LegendreP[n, x], x, d] '
     'blk["A1^" <> ToString[d], n + d], {d, 0, n}]]')
code("Column[{zetaBrackets[5], zetaBrackets[6], tauBrackets[5], tauBrackets[6]}, Spacings -> 1]")

section("9. The bilinear relation check, paper Eq. (10)")
text(r"The paper validates its solution with B := \[Alpha]4 \[Beta]1 - \[Alpha]3 \[Beta]2 + \[Alpha]2 \[Beta]3 - "
     r"\[Alpha]1 \[Beta]4 = 0 (Eq. 10), and AJ234n.F prints the same quantity (CHECK) after every step of its "
     r"multi-step run. With bil[v1, v2] = v1_4 v2_1 - v1_3 v2_2 + v1_2 v2_3 - v1_1 v2_4, B = bil[\[Alpha], \[Beta]]. "
     r"Checks, each 0: bil is antisymmetric, and with u = \[Alpha] cos(E/2) + \[Beta] sin(E/2), bil[u, du/dE] = B/2. "
     r"So bil[u, u'] = w B (u' = du/ds = 2 w du/dE), and B = 0 is the bilinear relation of the KS transformation.")
code("bil[v1_, v2_] := v1[[4]] v2[[1]] - v1[[3]] v2[[2]] + v1[[2]] v2[[3]] - v1[[1]] v2[[4]]")
code("{alv = {al1, al2, al3, al4}, bev = {be1, be2, be3, be4}, vA = {g1, g2, g3, g4}, vB = {h1, h2, h3, h4}};")
code("With[{u = alv Cos[EE/2] + bev Sin[EE/2]}, {Expand[bil[vA, vB] + bil[vB, vA]], "
     "Simplify[bil[u, D[u, EE]] - bil[alv, bev]/2]}]")
text(r"The exact element equations keep B constant, for every n. Along \[Alpha]_i' = Q_i sin(E/2), \[Beta]_i' = "
     r"-Q_i cos(E/2), dB/dE = bil[Q, u]. With Q_i = cI u_i + cK u_k (section 1), bil[u, u] = 0 and "
     r"bil[(u3, u4, u1, u2), u] = 0, so dB/dE = 0 whatever cI and cK are. Checks: dB/dE - bil[Q, u] for a general Q; "
     r"bil[Q, u] for the split with free cI, cK; bil[Q, u] with Q_i from thesis 2.59 (Qu), n = 2..8. "
     r"Expected {0, 0, {0}}.")
code("With[{u = alv Cos[EE/2] + bev Sin[EE/2], qv = {Q1, Q2, Q3, Q4}}, {Expand[bil[qv Sin[EE/2], bev] + "
     "bil[alv, -qv Cos[EE/2]] - bil[qv, u]], Expand[bil[cIs uvec + cKs uvec[[kOf /@ Range[4]]], uvec]], "
     "Union[Table[Together[bil[Table[Qu[n, i], {i, 4}], uvec]], {n, 2, 8}]]}]")
text(r"The closed form keeps B to first order, identically. A step takes \[Alpha], \[Beta] to \[Alpha] + "
     r"\[CapitalDelta]\[Alpha], \[Beta] + \[CapitalDelta]\[Beta]. Since bil is bilinear, B after the step = B + B1 + "
     r"bil[\[CapitalDelta]\[Alpha], \[CapitalDelta]\[Beta]], with B1 = bil[\[CapitalDelta]\[Alpha], \[Beta]] + "
     r"bil[\[Alpha], \[CapitalDelta]\[Beta]] the first-order part. \[CapitalDelta]\[Alpha]_i is zetaJ[n] with the "
     r"sin(E/2) triples of u_i and u_k, and \[CapitalDelta]\[Beta]_i is minus zetaJ[n] with the cos(E/2) triples "
     r"(section 6). Checks: the expansion, then B1 of zetaJ[n] for n = 2..8, with a, A00, A01, A02 and every "
     r"\[CapitalLambda] left as free symbols (so it also holds between any two values of E). Expected {0, {0}}.")
code("sinRules[i_] := {qi0 -> bev[[i]], qi1 -> -bev[[i]], qi2 -> alv[[i]], qk0 -> bev[[kOf[i]]], "
     "qk1 -> -bev[[kOf[i]]], qk2 -> alv[[kOf[i]]]}")
code("cosRules[i_] := {qi0 -> alv[[i]], qi1 -> alv[[i]], qi2 -> bev[[i]], qk0 -> alv[[kOf[i]]], "
     "qk1 -> alv[[kOf[i]]], qk2 -> bev[[kOf[i]]]}")
code("dAl[expr_] := Table[expr /. sinRules[i], {i, 4}]")
code("dBe[expr_] := -Table[expr /. cosRules[i], {i, 4}]")
code("B1[expr_] := Expand[bil[dAl[expr], bev] + bil[alv, dBe[expr]]]")
code("{Expand[bil[alv + vA, bev + vB] - (bil[alv, bev] + bil[vA, bev] + bil[alv, vB] + bil[vA, vB])], "
     "Union[Table[B1[zetaJ[n]], {n, 2, 8}]]}")
text(r"Why B1 vanishes: each q-slot cancels on its own. For any coefficients c_j, d_j that are the same for every i "
     r"and for both \[Alpha] and \[Beta], B1 of \[Sum]_j (c_j q_j^(i) + d_j q_j^(k)) is 0 (first check, expected 0). "
     r"Every version of Eq. (9) has that shape: the derivation, thesis 3.10 = paper Eq. 9 as printed, and AJ234n.F, "
     r"whose delab returns DALFA and DBETA from the same coefficients with the two triples. So the errata of sections "
     r"2, 4, 5 and 7 (the factor 2, C^(i), the q^(k) sign, +70F and -30C, the J4 Q_i, A30, the \[CapitalLambda] "
     r"denominator and apocentre branch, the t7 swap, the unset AL10(10)) all leave B unchanged at first order: "
     r"Eq. (10) cannot detect them. It does detect the sign of the \[Beta] equation. With \[Beta]_i' = +Q_i cos(E/2), "
     r"as paper Eq. 3 prints it, B1 = 2 c2 B + 2 d2 K with K = \[Alpha]2 \[Beta]1 - \[Alpha]1 \[Beta]2 + "
     r"\[Alpha]4 \[Beta]3 - \[Alpha]3 \[Beta]4 (second check), which is not 0 even when B = 0: d2, the coefficient "
     r"of q2^(k), is not 0 for any n.")
code("B1[c0 qi0 + c1 qi1 + c2 qi2 + d0 qk0 + d1 qk1 + d2 qk2]")
code("With[{lin = c0 qi0 + c1 qi1 + c2 qi2 + d0 qk0 + d1 qk1 + d2 qk2}, Collect[Expand[bil[dAl[lin], bev] - "
     "bil[alv, dBe[lin]]], {c2, d2}, Factor]]")
text(r"So along any run of the closed form, B changes per step by exactly bil[\[CapitalDelta]\[Alpha], "
     r"\[CapitalDelta]\[Beta]], which is second order in J. Its size on the paper's multi-step run: J2 + J3 + J4 with "
     r"the constants of Table 1; cases A and B of Table 2 (position and velocity at perigee, M0 = 0, so E0 = 0); "
     r"steps of 1 deg in E, each starting from the elements at the end of the last (the paper's scheme for its Figs. 3 "
     r"and 4); five revolutions, 1800 steps. A step uses the exact geometry of its starting elements, a = "
     r"(|\[Alpha]|^2 + |\[Beta]|^2)/2, a \[Gamma] = (|\[Alpha]|^2 - |\[Beta]|^2)/2, a \[CurlyPhi] = "
     r"\[Alpha].\[Beta] and a A1 = z(E) from z = 2(u1 u3 + u2 u4) (check {0, 0}); \[CapitalLambda] from Lam "
     r"(section 5); and w from the total energy at the start, constant because the potential does not depend on "
     r"time. The initial KS state is checked against Table 2 (each entry 0; the zero fourth components are B = 0). "
     r"The arithmetic is fixed-precision at 120 digits, repeated at 80 to show that rounding does not reach the "
     r"digits printed; the \[CapitalLambda] recursion divides by e, which is 0.0016 (A) and 0.0005 (B).")
code("geoAB = {a -> (alv . alv + bev . bev)/2, gam -> (alv . alv - bev . bev)/(alv . alv + bev . bev), "
     "phi -> 2 alv . bev/(alv . alv + bev . bev), "
     "A00 -> 2 (al1 al3 + al2 al4 + be1 be3 + be2 be4)/(alv . alv + bev . bev), "
     "A01 -> 2 (al1 al3 + al2 al4 - be1 be3 - be2 be4)/(alv . alv + bev . bev), "
     "A02 -> 2 (al1 be3 + be1 al3 + al2 be4 + be2 al4)/(alv . alv + bev . bev)};")
code("With[{ur = Thread[uvec -> alv Cos[EE/2] + bev Sin[EE/2]]}, Simplify[TrigReduce[{(rKS /. ur) - "
     "(a Phi /. geoAB), (zKS /. ur) - (a A1 /. geoAB)}]]]")
code("tab1 = {mu -> 3986004415/10^4, R -> 63781363/10^4, J[2] -> 1082626612589298/10^18, "
     "J[3] -> -2532393223044096/10^21, J[4] -> -16191369/10^13};")
code('tab2 = <|"A" -> {{-58584199/10^4, 16407/10^4, 41702576/10^4}, {42465035/10^7, 1380392/10^6, 5964988/10^6}}, '
     '"B" -> {{-38057641/10^4, 49841585/10^4, 46780539/10^4}, {-48094354/10^7, 115928/10^5, -5147784/10^6}}|>;')
code("Lks[u_] := {{u[[1]], -u[[2]], -u[[3]], u[[4]]}, {u[[2]], u[[1]], -u[[4]], -u[[3]]}, "
     "{u[[3]], u[[4]], u[[1]], u[[2]]}, {u[[4]], -u[[3]], u[[2]], -u[[1]]}}")
code("ksOf[{xx_, vv_}] := Module[{rr = Norm[xx], s, u}, u = If[xx[[1]] >= 0, (s = Sqrt[(rr + xx[[1]])/2]; "
     "{s, xx[[2]]/(2 s), xx[[3]]/(2 s), 0}), (s = Sqrt[(rr - xx[[1]])/2]; {xx[[2]]/(2 s), s, 0, xx[[3]]/(2 s)})]; "
     "{u, Transpose[Lks[u]] . Append[vv, 0]/2}]")
code('Table[With[{k = ksOf[tab2[c]]}, Simplify[{Lks[k[[1]]] . k[[1]] - Append[tab2[c][[1]], 0], '
     '2 Lks[k[[1]]] . k[[2]]/(k[[1]] . k[[1]]) - Append[tab2[c][[2]], 0]}]], {c, {"A", "B"}}]')
code("initOf[c_, prec_] := Module[{k = ksOf[tab2[c]], rr = Norm[tab2[c][[1]]], wv}, wv = Sqrt[(mu/rr - "
     "tab2[c][[2]] . tab2[c][[2]]/2 - Sum[V[n][rr, tab2[c][[1, 3]]], {n, 2, 4}])/2] /. tab1; "
     "N[{k[[1]], k[[2]]/wv, wv}, prec]]")
code("lamNeed = Union[Cases[Table[zetaJ[n], {n, 2, 4}], LamI[pp_, kk_, nn_] :> {pp, kk, nn}, Infinity]];")
code("lamDV = DownValues[Lam];")
code("lamAt[Ev_, {ev_, sv_, gmv_, fiv_}] := Block[{Lam, EE = Ev, e = ev, sig = sv, gam = gmv, phi = fiv, "
     "nrev = Floor[(Ev - sv + Pi)/(2 Pi)]}, DownValues[Lam] = lamDV; Dispatch[(LamI @@ # -> Lam @@ #) & /@ lamNeed]]")
code("zetaLin = Table[Coefficient[Sum[zetaJ[n], {n, 2, 4}], qq], {qq, {qi0, qi1, qi2, qk0, qk1, qk2}}];")
code("stepOf[{al_, be_, Ev_}, h_, wv_] := Module[{s = al . al + be . be, gm, fi, ee, sg, l0, l1, ab, c, lin, dA, dB}, "
     "gm = (al . al - be . be)/s; fi = 2 al . be/s; ee = Sqrt[gm^2 + fi^2]; sg = ArcTan[-gm, -fi]; "
     "l1 = lamAt[Ev + h, {ee, sg, gm, fi}]; l0 = lamAt[Ev, {ee, sg, gm, fi}]; "
     "ab = Join[Thread[alv -> al], Thread[bev -> be]]; "
     "c = zetaLin /. Join[tab1, {w -> wv}, geoAB /. ab] /. LamI[pp_, kk_, nn_] :> "
     "(LamI[pp, kk, nn] /. l1) - (LamI[pp, kk, nn] /. l0); lin = c . {qi0, qi1, qi2, qk0, qk1, qk2}; "
     "{dA, dB} = {dAl[lin], dBe[lin]} /. ab; {{al + dA, be + dB, Ev + h}, bil[dA, dB]}]")
code("runB[c_, nst_, prec_] := Block[{$MinPrecision = prec, $MaxPrecision = prec}, Module[{ini = initOf[c, prec], "
     "st, h = N[Pi/180, prec], out, Bk = {}, s2 = 0}, st = {ini[[1]], ini[[2]], 0}; "
     "Do[out = stepOf[st, h, ini[[3]]]; st = out[[1]]; s2 = s2 + out[[2]]; AppendTo[Bk, bil[st[[1]], st[[2]]]], "
     "{nst}]; {bil[ini[[1]], ini[[2]]], Bk, s2}]]")
code('resB = Table[{c, runB[c, 1800, 120], runB[c, 1800, 80]}, {c, {"A", "B"}}];')
text(r"B in km (AJ234n.F's units; |\[Alpha]|^2 + |\[Beta]|^2 = 2a, about 1.4 10^4 km for A and 1.6 10^4 km for B): "
     r"at the start, after each of the five revolutions, and the largest |B| over all 1800 steps. Then B - B0 minus "
     r"the sum of bil[\[CapitalDelta]\[Alpha], \[CapitalDelta]\[Beta]] over the steps, which B1 = 0 makes 0, and the "
     r"number of digits in which the final B of the 120- and 80-digit runs agree.")
code('Grid[Prepend[Table[With[{r = res[[2]], r2 = res[[3]]}, {res[[1]], N[r[[1]], 3], N[r[[2, 360 #]] & /@ '
     'Range[5], 3], N[Max[Abs[r[[2]]]], 3], N[Last[r[[2]]] - r[[1]] - r[[3]], 3], Floor[-Log10[Abs[1 - '
     'SetPrecision[Last[r2[[2]]], Infinity]/SetPrecision[Last[r[[2]]], Infinity]]]]}], {res, resB}], '
     '{"case", "B0", "B after revolutions 1..5", "max |B|", '
     '"B - B0 - sum", "digits agreeing"}], Frame -> All]')


def esc(s):
    return s.replace('"', '\\"').replace("\n", "\\n")


out = ["(* Content-type: application/vnd.wolfram.mathematica *)", "",
       "(*** Wolfram Notebook File ***)", "(* http://www.wolfram.com/nb *)", "", "Notebook[{"]
body = []
for kind, t in cells:
    if kind == "Input":
        body.append(f'Cell[BoxData["{esc(t)}"], "Input"]')
    else:
        body.append(f'Cell["{esc(t)}", "{kind}"]')
out.append(",\n".join(body))
out.append("}]")
with open(sys.argv[1], "w", encoding="ascii") as fh:
    fh.write("\n".join(out) + "\n")
print(f"{len(cells)} cells, {sum(1 for k, _ in cells if k == 'Input')} input")
