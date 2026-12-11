"""Exact checks of identities used in the proof of Theorem 6 of the paper "Transition probabilities
on orthocomplemented projective planes" (chain_law_projective_planes.tex), on the octonion plane of
J = H_3(O_Q, diag(1, 2, 3)), p(x, y) = tr(x o y), taken unchanged from moufang_polarity_check.py.
All quantities are rational:
Bloch vectors beta_P(x) = 2x - P, the form <X, Y> = tr(X o Y)/2, the charts z_{P,u} of Appendix C
and their inverses.  Checked: Lemma C.8 (a), (b) and equation (6); the identity
<z_h(phi x), z_h(phi y)> = K <z_g(x), z_g(y)> of Proposition C.9 and phi(a) = b; equation (8); the
maps of step (iii) of Part A with the relation of Proposition C.11; equation (9); equation (7) for a
frame; Proposition C.11 for a chain of three foot maps.  The identities must hold on this plane;
the script tests the formulas, not the proofs.
Run:  python3 -I -B planes_charts_check.py SEED TRIALS SUB, with SUB in {C, H, O}: the random points
have entries in the rational complex numbers, quaternions or octonions, so the checks run on the
subplanes H_3(A, diag(1, 2, 3)) for A = Q(i), the rational quaternions, the rational octonions.
planes_charts_check_run.txt records seeds 11 and 2026, 6 trials each, for C, H and O.
"""
import contextlib, importlib.util, io, os, pathlib, random, sys
from fractions import Fraction as Fr

spec = importlib.util.spec_from_file_location("mpc", pathlib.Path(os.path.abspath(__file__)).parent / "moufang_polarity_check.py")
with contextlib.redirect_stdout(io.StringIO()):
    mpc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mpc)

random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 3011)
p, join, meet, comp, aff, ro, jor, tr, mat, meq = (mpc.p, mpc.join, mpc.meet, mpc.comp, mpc.aff,
                                                   mpc.ro, mpc.jor, mpc.tr, mpc.mat, mpc.meq)
FAILS, COUNT = [], [0]


def check(cond, msg):
    COUNT[0] += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL:", msg)


def add(X, Y):
    return mat(lambda i, j: X[i][j] + Y[i][j])


def sub(X, Y):
    return mat(lambda i, j: X[i][j] - Y[i][j])


def scal(t, X):
    return mat(lambda i, j: X[i][j].sc(Fr(t)))


def ip(X, Y):
    return tr(jor(X, Y)) / 2


def is_zero(X):
    return all(X[i][j].zero() for i in range(3) for j in range(3))


SUB = sys.argv[3] if len(sys.argv) > 3 else 'O'
COORDS = {'C': [0, 1], 'H': [0, 1, 2, 4], 'O': list(range(8))}[SUB]


def ro_sub():
    """random octonion with integer coordinates supported on the subalgebra SUB
    (C = span(1, e1), H = span(1, e1, e2, e4) since e1 e2 = e4); joins, meets and feet of points
    with such entries stay in the subplane over that subalgebra"""
    while True:
        c = [0] * 8
        for i in COORDS:
            c[i] = random.randint(-2, 2)
        x = mpc.O(c)
        if not x.zero():
            return x


def pt():
    return aff(ro_sub(), ro_sub())


def foot(x, line):
    return meet(join(x, comp(line)), line)


def on_line(x, line):
    return meq(jor(x, line), x)


def beta(x, P):
    return sub(scal(2, x), P)


def chart(x, P, u):
    bx, bu = beta(x, P), beta(u, P)
    c = ip(bx, bu)
    return scal(Fr(1) / (1 + c), sub(bx, scal(c, bu)))


def unchart(z, P, u):
    bu = beta(u, P)
    n = ip(z, z)
    b = scal(Fr(1) / (1 + n), add(scal(1 - n, bu), scal(2, z)))
    return scal(Fr(1, 2), add(b, P))


TRIALS = int(sys.argv[2]) if len(sys.argv) > 2 else 2
for trial in range(TRIALS):
    v = pt()
    s = comp(v)

    def star(t):
        return meet(s, comp(t))

    def ell(t):
        return join(v, t)

    def zc(x, t):
        return chart(x, ell(t), v)

    # stereographic chart, eq (chart), and inverse chart on a line
    l = join(pt(), pt())
    u = foot(pt(), l)
    a = meet(l, comp(u))
    x1, x2 = foot(pt(), l), foot(pt(), l)
    z1, z2 = chart(x1, l, u), chart(x2, l, u)
    check(ip(beta(x1, l), beta(x1, l)) == 1 and meq(beta(a, l), scal(-1, beta(u, l))), "Bloch vectors")
    check(ip(z1, z1) == p(x1, a) / p(x1, u), "|z|^2 = p(x,a)/p(x,u)")
    check(p(x1, x2) / (p(x1, u) * p(x2, u)) == 1 + 2 * ip(z1, z2) + ip(z1, z1) * ip(z2, z2), "eq (chart)")
    xr = unchart(z1, l, u)
    check(meq(xr, x1), "unchart o chart = id")

    # Proposition C.9 at a common point c
    c = pt()
    g, h = join(c, pt()), join(c, pt())
    ag, bh = meet(g, comp(c)), meet(h, comp(c))
    K = p(ag, bh)
    xg, yg = foot(pt(), g), foot(pt(), g)
    fx, fy = foot(xg, h), foot(yg, h)
    check(ip(chart(fx, h, c), chart(fy, h, c)) == K * ip(chart(xg, g, c), chart(yg, g, c)), "Prop C.9: <z_h(phi x), z_h(phi y)> = K <z_g(x), z_g(y)>")
    check(meq(foot(ag, h), bh), "Lemma C.2(a): phi(a) = b")

    # equation (8) in the pencil at v
    th, th2 = foot(pt(), s), foot(pt(), s)
    xa, yb = foot(pt(), ell(th)), foot(pt(), ell(th2))
    z, w = zc(xa, th), zc(yb, th2)
    Tz = zc(foot(xa, ell(th2)), th2)
    K = p(th, th2)
    check(p(xa, yb) * (1 + ip(z, z)) * (1 + ip(w, w)) == 1 + 2 * ip(Tz, w) + K * ip(z, z) * ip(w, w), "equation (8)")

    # the projectivity f : s -> ell(t2) through L = x0 v t1*
    t1, t2 = foot(pt(), s), foot(pt(), s)
    t1s = star(t1)
    x0 = foot(pt(), ell(t1))
    L = join(x0, t1s)

    def xeta(eta):
        return meet(L, ell(eta))

    def fch(eta):
        return zc(foot(xeta(eta), ell(t2)), t2)

    eta = foot(pt(), s)
    etas = star(eta)
    check(meq(foot(xeta(eta), ell(t1)), x0), "foot of x_eta on ell(t1) is x0")
    via_T = scal(Fr(1) / p(t1, eta), zc(foot(foot(x0, ell(eta)), ell(t2)), t2))
    check(meq(fch(eta), via_T), "f(eta) = T_{eta t2} T_{t1 eta} zeta / p(t1, eta)")
    check(meq(foot(t1s, ell(t2)), t2), "f(t1*) = t2")
    q = chart(eta, s, t1)
    nq = ip(q, q)
    check(1 / p(t1, eta) == 1 + nq, "1/p(t1, eta) = 1 + |q|^2")
    check(meq(chart(etas, s, t1), scal(-1 / nq, q)), "q(eta*) = -q/|q|^2")
    bary = sub(add(fch(eta), scal(nq, fch(etas))), scal(1 + nq, fch(t1)))
    check(is_zero(bary), "f(eta) + |q|^2 f(eta*) = (1 + |q|^2) f(t1)")
    # affine on a three-point combination with rational weights
    es = [foot(pt(), s) for _ in range(3)]
    qs = [chart(e, s, t1) for e in es]
    lam = [Fr(random.randint(-3, 3), 1) for _ in range(2)]
    lam.append(1 - lam[0] - lam[1])
    qq = add(add(scal(lam[0], qs[0]), scal(lam[1], qs[1])), scal(lam[2], qs[2]))
    e4 = unchart(qq, s, t1)
    check(on_line(e4, s) and meq(jor(e4, e4), e4) and tr(e4) == 1, "unchart gives a point of s")
    fs = [fch(e) for e in es]
    affc = add(add(scal(lam[0], fs[0]), scal(lam[1], fs[1])), scal(lam[2], fs[2]))
    check(meq(fch(e4), affc), "f affine on a three-point combination")

    # equation (9) and its case theta' = theta*
    t, tp = foot(pt(), s), foot(pt(), s)
    xt = foot(pt(), ell(t))
    e = foot(pt(), s)
    es_ = star(e)
    lhs = zc(foot(xt, ell(tp)), tp)
    rhs = add(zc(foot(foot(xt, ell(e)), ell(tp)), tp), zc(foot(foot(xt, ell(es_)), ell(tp)), tp))
    check(meq(lhs, rhs), "equation (9)")
    ts = star(t)
    r2 = add(zc(foot(foot(xt, ell(e)), ell(ts)), ts), zc(foot(foot(xt, ell(es_)), ell(ts)), ts))
    check(is_zero(r2), "equation (9) with theta' = theta*")

    # equation (7) for the frame (v, e, e*)
    T = [v, e, es_]
    S = [comp(tt) for tt in T]
    for (xx, yy) in [(pt(), pt()), (foot(pt(), s), pt()), (pt(), foot(pt(), s))]:
        rhs = sum((1 - p(xx, T[k])) * p(foot(xx, S[k]), yy) for k in range(3)) \
            - sum(p(xx, T[i]) * p(T[i], yy) for i in range(3))
        check(p(xx, yy) == rhs, "equation (7) for the frame (v, e, e*)")
    # Proposition C.11 for a chain of three foot maps g0 -> g1 -> g2 -> g3, f(u') = w'
    g0 = join(pt(), pt())
    chain = [g0]
    for _ in range(3):
        chain.append(join(foot(pt(), chain[-1]), pt()))

    def fchain(xx):
        for gl in chain[1:]:
            xx = foot(xx, gl)
        return xx
    uu = foot(pt(), g0)
    ws = fchain(meet(g0, comp(uu)))
    hh = chain[-1]
    ww = meet(hh, comp(ws))
    ps = [foot(pt(), g0) for _ in range(3)]
    qs = [chart(x_, g0, uu) for x_ in ps]
    l0, l1 = Fr(random.randint(-3, 3), 2), Fr(random.randint(-3, 3), 3)
    lam = [l0, l1, 1 - l0 - l1]
    p4 = unchart(add(add(scal(lam[0], qs[0]), scal(lam[1], qs[1])), scal(lam[2], qs[2])), g0, uu)
    im = [chart(fchain(x_), hh, ww) for x_ in ps]
    check(meq(chart(fchain(p4), hh, ww), add(add(scal(lam[0], im[0]), scal(lam[1], im[1])), scal(lam[2], im[2]))),
          "Prop C.11: chain of three foot maps")
    xb = foot(pt(), g0)
    xbs = meet(g0, comp(xb))
    bary = sub(add(scal(p(uu, xb), chart(fchain(xb), hh, ww)), scal(p(uu, xbs), chart(fchain(xbs), hh, ww))),
               chart(fchain(uu), hh, ww))
    check(is_zero(bary), "Prop C.11: relation for the chain")
    print(f"trial {trial}: done", flush=True)

print(f"subalgebra {SUB}: {COUNT[0]} checks")
print("all checks passed" if not FAILS else f"{len(FAILS)} checks FAILED")
