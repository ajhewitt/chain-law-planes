"""Exact checks of the identities used in the proof of Theorem 5 of the paper "Transition
probabilities on orthocomplemented projective planes" (chain_law_projective_planes.tex).
(a) Over the Gaussian rationals, on the complex projective plane, for the kernel
    q(x, y) = <x|y>^3 / (<y|x> <x|x> <y|y>), which is multiplicative on right triangles (the
    conclusion of Lemma C.1(b) holds exactly) but is neither symmetric nor additive: Lemma C.2(b), (c)
    and Lemma C.3.  These lemmas use only Lemma C.1(b) and incidence, and here they are tested with
    p(a,b) != p(b,a) in their places.
(b) On the octonion plane H_3(O_Q, diag(1, 2, 3)) with p(x, y) = tr(x o y), taken unchanged from
    moufang_polarity_check.py: Lemma C.2, Lemma C.3 (the transfer law and its product form),
    Lemma C.4 (the column partner and the column contraction), Lemma C.5 (i)-(iv), Proposition C.6
    and the set-up of the proof of Theorem 5.  On this plane p is symmetric.
The identities must hold on these planes; the script guards the formulas against slips and does
not test the proofs.
Run:  python3 -I -B planes_symmetry_check.py SEED TRIALS
planes_symmetry_check_run.txt records seeds 20261201 and 7, 2 trials each.
"""
import contextlib, importlib.util, io, os, pathlib, random, sys
from fractions import Fraction as Fr
spec = importlib.util.spec_from_file_location("mpc", pathlib.Path(os.path.abspath(__file__)).parent / "moufang_polarity_check.py")
with contextlib.redirect_stdout(io.StringIO()):
    mpc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mpc)
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 20261201)
TRIALS = int(sys.argv[2]) if len(sys.argv) > 2 else 2
p, join, meet, comp, aff, ro, meq = mpc.p, mpc.join, mpc.meet, mpc.comp, mpc.aff, mpc.ro, mpc.meq
fails = []
n = 0


def check(cond, msg):
    global n
    n += 1
    if not cond:
        fails.append(msg)
        print('FAIL', msg)


def pt():
    return aff(ro(), ro())


def foot(x, line):
    return meet(join(x, comp(line)), line)


def part(x, line):
    return meet(comp(x), line)


def on(x, line):
    return meq(meet(join(x, comp(line)), line), x)


# ---------------------------------------------------------------- part (a): a kernel that is not symmetric
class GQ:
    """Gaussian rationals"""
    __slots__ = ('re', 'im')

    def __init__(s, re, im=0):
        s.re = Fr(re)
        s.im = Fr(im)

    def __add__(s, o):
        o = _g(o)
        return GQ(s.re + o.re, s.im + o.im)
    __radd__ = __add__

    def __sub__(s, o):
        o = _g(o)
        return GQ(s.re - o.re, s.im - o.im)

    def __rsub__(s, o):
        return _g(o) - s

    def __mul__(s, o):
        o = _g(o)
        return GQ(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)
    __rmul__ = __mul__

    def __neg__(s):
        return GQ(-s.re, -s.im)

    def conj(s):
        return GQ(s.re, -s.im)

    def __truediv__(s, o):
        o = _g(o)
        d = o.re * o.re + o.im * o.im
        return s * GQ(o.re / d, -o.im / d)

    def __rtruediv__(s, o):
        return _g(o) / s

    def __eq__(s, o):
        o = _g(o)
        return s.re == o.re and s.im == o.im

    def zero(s):
        return s.re == 0 and s.im == 0


def _g(o):
    return o if isinstance(o, GQ) else GQ(o)


def herm(x, y):
    return sum((xi.conj() * yi for xi, yi in zip(x, y)), GQ(0))


def cross(x, y):
    return [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]


def conjv(v):
    return [vi.conj() for vi in v]


def join_c(x, y):          # pole vector of the line x v y
    return conjv(cross(x, y))


def foot_c(x, L):          # foot of x on the line with pole vector L
    f = herm(L, x) / herm(L, L)
    return [xi - f * Li for xi, Li in zip(x, L)]


def part_c(y, L):          # partner of y on the line with pole vector L
    return conjv(cross(y, L))


def same(x, y):
    return all(z.zero() for z in cross(x, y))


def q(x, y):               # <x|y>^3 / (<y|x> <x|x> <y|y>): multiplicative on right triangles
    z = herm(x, y)
    return z * z * z / (z.conj() * herm(x, x) * herm(y, y))


def rpt():
    while True:
        v = [GQ(random.randint(-3, 3), random.randint(-3, 3)) for _ in range(3)]
        if not all(z.zero() for z in v):
            return v


ntr = 0
while ntr < 6 * TRIALS:
    c = rpt()
    g, h = join_c(c, rpt()), join_c(c, rpt())
    if any(z.zero() for z in g) or any(z.zero() for z in h) or same(g, h) or herm(g, h).zero():
        continue
    a, b = part_c(c, g), part_c(c, h)
    phi = lambda u: foot_c(u, h)
    psi = lambda u: foot_c(u, g)
    D = lambda u: psi(phi(u))
    s, t, x = (foot_c(rpt(), g) for _ in range(3))
    pts = [s, t, x, D(s), D(t), D(x), phi(s), phi(t), phi(x)]
    if any(herm(u, a).zero() or herm(u, c).zero() or herm(u, b).zero() for u in pts):
        continue
    if any(herm(u, v).zero() for u in pts for v in pts):
        continue
    K, Kp = q(a, b), q(b, a)
    if K == Kp:            # keep only configurations with p(a,b) != p(b,a)
        continue
    ntr += 1
    Ng = lambda u: q(u, a) / q(u, c)
    Npg = lambda v: q(a, v) / q(c, v)
    Nh = lambda u: q(u, b) / q(u, c)
    Nph = lambda v: q(b, v) / q(c, v)
    kq = lambda u, v: q(u, v) / (q(u, c) * q(c, v))
    Gg = lambda u, v: (kq(u, v) - 1 - Ng(u) * Npg(v)) / 2
    Gh = lambda u, v: (kq(u, v) - 1 - Nh(u) * Nph(v)) / 2
    check(same(psi(part_c(phi(x), h)), part_c(x, g)), '(a) Lemma C.2(b): psi(phi(x)^h) = x^g')
    check(q(x, b) == q(x, a) * K and q(b, x) == Kp * q(a, x), '(a) Lemma C.2(c): projections at a')
    check(Nh(phi(x)) == K * Ng(x) and Nph(phi(x)) == Kp * Npg(x), '(a) Lemma C.2(c): odds under phi')
    check(Ng(psi(phi(x))) == Kp * Nh(phi(x)) and Npg(psi(phi(x))) == K * Nph(phi(x)), '(a) Lemma C.2(c): odds under psi')
    check(q(phi(s), phi(t)) * q(s, c) * q(c, D(t)) == q(s, D(t)) * q(phi(s), c) * q(c, phi(t)), '(a) Lemma C.3: product form')
    check(Gh(phi(s), phi(t)) == Gg(s, D(t)) and Gg(D(s), t) == Gg(s, D(t)), '(a) Lemma C.3: G identities')
    check(not (q(x, c) + q(x, a) == 1), '(a) control: q is not additive')


# ---------------------------------------------------------------- part (b): the octonion plane
for trial in range(TRIALS):
    # a general configuration of Lemma C.2: lines g != h through c
    c = pt()
    g, h = join(c, pt()), join(c, pt())
    a, b = part(c, g), part(c, h)
    kap = p(a, b) * p(b, a)
    phi = lambda t: foot(t, h)
    psi = lambda t: foot(t, g)
    phinv = lambda y: meet(join(y, comp(h)), g)      # inverse of phi
    psinv = lambda x: meet(join(x, comp(g)), h)      # inverse of psi
    D = lambda t: psi(phi(t))
    Dinv = lambda t: phinv(psinv(t))

    def tools(line, cen, par):
        N = lambda s: p(s, par) / p(s, cen)
        Np = lambda t: p(par, t) / p(cen, t)
        k = lambda s, t: p(s, t) / (p(s, cen) * p(cen, t))
        G = lambda s, t: (k(s, t) - 1 - N(s) * Np(t)) / 2
        sig = lambda t: p(cen, part(t, line)) / p(cen, t)
        return N, Np, k, G, sig
    Ng, Npg, kg, Gg, sg = tools(g, c, a)
    Nh, Nph, kh, Gh, sh = tools(h, c, b)
    lam = lambda t: sh(phi(t)) / sg(t)

    x, s, t = foot(pt(), g), foot(pt(), g), foot(pt(), g)
    xg = part(x, g)
    y = phi(x)
    yh = part(y, h)
    # Lemma C.2
    check(meq(phi(a), b) and meq(psi(b), a) and meq(phi(c), c), '(b) Lemma C.2(a): phi(a) = b, psi(b) = a, phi(c) = c')
    check(meq(yh, meet(comp(x), h)) and meq(psi(yh), xg), '(b) Lemma C.2(b): phi(x)^h = x^perp ^ h, psi(.) = x^g')
    check(meq(D(part(D(x), g)), xg), '(b) Lemma C.2(b): (Dx)^g = D^{-1}(x^g)')
    check(meq(Dinv(D(x)), x) and meq(D(Dinv(x)), x), '(b) inverse maps')
    check(p(x, b) == p(x, a) * p(a, b) and p(b, x) == p(b, a) * p(a, x), '(b) Lemma C.2(c): projections at a')
    check(Nh(y) == p(a, b) * Ng(x) and Nph(y) == p(b, a) * Npg(x), '(b) Lemma C.2(c): odds under phi')
    check(Ng(D(x)) == kap * Ng(x) and Npg(D(x)) == kap * Npg(x), '(b) Lemma C.2(c): odds under D')
    # Lemma C.3
    check(p(phi(s), phi(t)) * p(s, c) * p(c, D(t)) == p(s, D(t)) * p(phi(s), c) * p(c, phi(t)), '(b) Lemma C.3: product form')
    check(kh(phi(s), phi(t)) == kg(s, D(t)), '(b) Lemma C.3: k_h(phi s, phi t) = k_g(s, Dt)')
    check(Gh(phi(s), phi(t)) == Gg(s, D(t)), '(b) Lemma C.3: G_h(phi s, phi t) = G_g(s, Dt)')
    check(Gg(D(s), t) == Gg(s, D(t)), '(b) Lemma C.3: G_g(Ds, t) = G_g(s, Dt)')
    # Lemma C.4
    check(Gg(s, part(t, g)) == -Gg(s, t) / sg(t), '(b) Lemma C.4(a): column partner')
    xt = phinv(yh)
    check(meq(D(xt), xg), '(b) Lemma C.4(b): D(phi^{-1}(phi(x)^h)) = x^g')
    check(Gg(s, D(x)) == lam(x) * Gg(s, x), '(b) Lemma C.4(b): column contraction')
    # Lemma C.5
    check(Gg(x, x) > 0, '(b) Lemma C.5(i)')
    check(lam(xg) == lam(x) and lam(D(x)) == lam(x) and lam(Dinv(x)) == lam(x), '(b) Lemma C.5(ii)')
    check(Gg(D(x), D(x)) == lam(x) ** 2 * Gg(x, x), '(b) Lemma C.5(iii): G(Dx,Dx)')
    check(sg(D(x)) == lam(x) ** 2 * sg(x), '(b) Lemma C.5(iii): sigma(Dx)')
    check(2 * Gg(x, x) == (1 + Ng(x)) * (1 + sg(x)) - 1 - Ng(x) * Npg(x), '(b) Lemma C.5(iv)')
    # Proposition C.6
    check(lam(x) ** 2 == kap and sg(x) == Npg(x), '(b) Proposition C.6: lambda^2 = kappa, sigma = N\'')
    check(lam(x) == p(b, a) and p(c, x) + p(a, x) == 1, '(b) Proposition C.6: lambda = p(b,a), column additivity')
    # set-up of the proof of Theorem 5
    a2, b2 = pt(), pt()
    s2 = join(a2, b2)
    c2 = comp(s2)
    g2, h2 = join(c2, a2), join(c2, b2)
    check(meq(part(c2, g2), a2) and meq(part(c2, h2), b2), '(b) Theorem 5: a = c^g, b = c^h')
    check(not on(comp(h2), g2), '(b) Theorem 5: g and h not perpendicular')
    check(p(a2, b2) == p(b2, a2), '(b) Theorem 5: p(a,b) = p(b,a) in the model')
print('(a) %d configurations over Q(i), each with q(a,b) != q(b,a); (b) %d trials on the octonion plane' % (ntr, TRIALS))
print(n, 'exact checks,', 'all passed' if not fails else '%d FAILED' % len(fails))
