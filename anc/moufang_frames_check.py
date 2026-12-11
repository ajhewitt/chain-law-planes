"""Exact checks of three sets of identities in the paper "Transition probabilities on
orthocomplemented projective planes" (chain_law_projective_planes.tex).
(0) Definition 3.3.  On J = H_3(O_Q, diag(1, 2, 3)) of moufang_polarity_check.py, for random X in J,
    the (i, i) entry of X^2 is g_i sum_k g_k n(X_ik / g_k).
(1) Proof of Theorem 2, the paragraph 'Pieces'.  On the same plane, at frames T = (e1, e2, e3) built
    from random points with the lattice operations, the components X_ii = U_{e_i} X and
    X_ij = 4 e_i o (e_j o X) of random elements X of J add up to X; X_ii lies in F e_i; X_ij lies in
    the Peirce space J_ij of T; and X_ij^2 = Q(X_ij)(e_i + e_j) with Q(Y) = tr(Y^2)/2, which is not 0
    at the elements tried.
(2) Proof of Theorem 3, case (a).  Over the rational quaternions (the octonions with coordinates
    1, e1, e2, e4 only), with Gamma = diag(1, 2, 3) and <u, v> = sum_i g_i conj(u_i) v_i: the form
    is Hermitian; <nu, conj zeta>, <nu', conj zeta> and <e_1, conj zeta> have the values stated in
    the proof; the points (a, b), (m), (infinity) lie on the lines y = x m + k, x = k and s_1 exactly
    when these values vanish; and <v', v> = 0 for the partners on the three sides.
The identities must hold on these models; the script guards the formulas against slips and does not
test the proofs.
Run:  python3 -I -B moufang_frames_check.py
"""
import contextlib, importlib.util, io, os, pathlib, random
from fractions import Fraction as Fr

spec = importlib.util.spec_from_file_location("mpc", pathlib.Path(os.path.abspath(__file__)).parent / "moufang_polarity_check.py")
with contextlib.redirect_stdout(io.StringIO()):
    mpc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mpc)
random.seed(20261130)
O, Z, ONE, G = mpc.O, mpc.Z, mpc.ONE, mpc.G
mat, jor, tr, meq, comp, join, meet, aff, ro, IDM = (mpc.mat, mpc.jor, mpc.tr, mpc.meq, mpc.comp,
                                                    mpc.join, mpc.meet, mpc.aff, mpc.ro, mpc.IDM)
FAILS = []
COUNT = [0]


def check(cond, msg):
    COUNT[0] += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL:", msg)


def scal(X, t):
    return mat(lambda i, j: X[i][j].sc(t))


def add(*Xs):
    return mat(lambda i, j: mpc.sum_o(X[i][j] for X in Xs))


ZERO = mat(lambda i, j: Z)


def random_J():
    """A random element of H_3(O_Q, Gamma): X_ji = (g_i / g_j) conj(X_ij)."""
    X = [[Z] * 3 for _ in range(3)]
    for i in range(3):
        X[i][i] = O.r(Fr(random.randint(-3, 3)))
        for j in range(i + 1, 3):
            X[i][j] = O([random.randint(-2, 2) for _ in range(8)])
            X[j][i] = X[i][j].conj().sc(G[i] / G[j])
    return X


def Q(Y):
    return tr(jor(Y, Y)) / 2


# (0) Definition 3.3: the diagonal of X^2
for _ in range(10):
    X = random_J()
    X2 = jor(X, X)
    check(all(X2[i][i] == O.r(G[i] * sum(G[k] * X[i][k].sc(1 / G[k]).n() for k in range(3)))
              for i in range(3)), "(X^2)_ii = g_i sum_k g_k n(X_ik / g_k)")


# (1) Peirce spaces of random frames of the octonion plane
for trial in range(3):
    e1 = aff(ro(), ro())
    x = aff(ro(), ro())
    while meq(x, e1):
        x = aff(ro(), ro())
    e2 = meet(join(x, e1), comp(e1))          # the foot of x on the line e1^perp
    e3 = comp(join(e1, e2))
    E = {1: e1, 2: e2, 3: e3}
    check(all(meq(jor(E[a], E[b]), ZERO) for a, b in ((1, 2), (1, 3), (2, 3))), "frame: orthogonal points")
    check(meq(add(e1, e2, e3), IDM) and all(tr(E[a]) == 1 for a in E), "frame: points of trace 1 summing to 1")
    for _ in range(2):
        X = random_J()
        comps = []
        for a in (1, 2, 3):
            ea = E[a]
            Ya = add(scal(jor(ea, jor(ea, X)), 2), scal(jor(ea, X), -1))           # U_{e_a} X
            check(meq(Ya, scal(ea, tr(Ya))), "X_%d%d lies in F e_%d" % (a, a, a))
            comps.append(Ya)
        for a, b in ((1, 2), (1, 3), (2, 3)):
            Y = scal(jor(E[a], jor(E[b], X)), 4)
            comps.append(Y)
            c = ({1, 2, 3} - {a, b}).pop()
            check(meq(jor(E[a], Y), scal(Y, Fr(1, 2))) and meq(jor(E[b], Y), scal(Y, Fr(1, 2)))
                  and meq(jor(E[c], Y), ZERO), "X_%d%d lies in J_%d%d" % (a, b, a, b))
            qY = Q(Y)
            check(qY != 0, "Q(X_%d%d) != 0" % (a, b))
            check(meq(jor(Y, Y), scal(add(E[a], E[b]), qY)), "X_%d%d^2 = Q(X_%d%d)(e_%d + e_%d)" % (a, b, a, b, a, b))
        check(meq(add(*comps), X), "the Peirce components add up to X")


# (2) Theorem 3, case (a), over the rational quaternions
def quat():
    while True:
        r = [random.randint(-3, 3) for _ in range(4)]
        if any(r):
            return O([r[0], r[1], r[2], 0, r[3], 0, 0, 0])


ip = mpc.ip                                   # <u, v> = sum_j g_j conj(u_j) v_j
g1, g2, g3 = G
check(g1 == 1, "gamma_1 = 1")
for trial in range(40):
    a, b, m, k, m2, al, be = (quat() for _ in range(7))
    u, v = [quat(), quat(), quat()], [quat(), quat(), quat()]
    check(ip([t * al for t in u], [t * be for t in v]) == al.conj() * ip(u, v) * be, "<u a, v b> = conj(a) <u, v> b")
    check(ip(v, u) == ip(u, v).conj(), "<v, u> = conj <u, v>")
    nu = [k.sc(-g3), m.sc(-g3 / g2), ONE]
    nu2 = [k.sc(-g2), ONE, Z]
    e_1 = [ONE, Z, Z]
    for zeta in ([ONE, a, b], [ONE, a, a * m + k], [ONE, k, b], [Z, ONE, m2], [Z, ONE, m], [Z, Z, ONE]):
        zb = [t.conj() for t in zeta]
        val = ip(nu, zb)
        check(val == (zeta[0] * k + zeta[1] * m - zeta[2]).conj().sc(-g3), "<nu, conj zeta>")
        check(ip(nu2, zb) == (zeta[0] * k - zeta[1]).conj().sc(-g2), "<nu', conj zeta>")
        check(ip(e_1, zb) == zeta[0].conj(), "<e_1, conj zeta>")
        on_ymk = (zeta[0] == ONE and zeta[2] == zeta[1] * m + k) or (zeta[0] == Z and zeta[1] == ONE and zeta[2] == m)
        on_xk = (zeta[0] == ONE and zeta[1] == k) or (zeta[0] == Z and zeta[1] == Z)
        check(val.zero() == on_ymk, "incidence with y = x m + k")
        check(ip(nu2, zb).zero() == on_xk, "incidence with x = k")
        check(ip(e_1, zb).zero() == (zeta[0] == Z), "incidence with s_1")
    for i in (1, 2, 3):
        lam = quat()
        lam2 = mpc.partner(mpc.KAPPA[i], lam)     # -(g_j / g_k) conj(lam)^{-1}
        vv = [t.conj() for t in mpc.labelled(i, lam)]
        vv2 = [t.conj() for t in mpc.labelled(i, lam2)]
        check(ip(vv2, vv).zero(), "partners on s_%d are orthogonal" % i)

print(COUNT[0], "exact checks,", "all checks passed" if not FAILS else "%d FAILED" % len(FAILS))
