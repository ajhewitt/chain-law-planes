"""pappus_lemma_check.py -- checks behind Lemmas D.4 and D.5 (coordinates at a vertex, the distance-two Pappus lemma).

Standard library only.  Usage: python3 -I -B pappus_lemma_check.py [samples]

Part A. PG(2, 3): every Pappus hexagon (lines a != b, A1..A3 the points of a other than a^b, B1..B3 those of b, in
        every order) has nine distinct points and nine distinct lines; the points are the complement of a line l, the
        lines are the nine lines not through a point y of l, the lines AiBi pass through y, and a^b lies on l.  So each
        hexagon is adapted to exactly one flag (y, l), and each flag occurs equally often.
Part B. The chart AG(A): points (x, y), lines [m, k], (x, y) on [m, k] iff m x + y = k (Van Maldeghem's convention
        with T(m, x, y) = m x + y).  For A = Z/9 and A = F3[t]/(t^2): on random hexagons adapted to the flag at infinity
        (ai pairwise incongruent, bi = ai mod the maximal ideal, slopes of a and b congruent), the join and meet formulas
        agree with a search over all lines and points of the chart, the joined pairs have unit x-differences, and
        C3 lies on C1 C2.  Control: over the skew ring F9[t; Frobenius]/(t^2) (local, residue field F9, not
        commutative) the same formulas give C3 off C1 C2 in some configurations.
Part C. The lattice model (building of PGL3 over Q with the 3-adic valuation, vertex Z^3, quadrangle (0:0:1), (1:0:0),
        (0:1:0), (1:1:1) in Van Maldeghem's coordinates (x, y) -> (x:y:1), (m) -> (1:-m:0), (inf) -> (0:1:0),
        [m, k] -> m z1 + z2 - k z3, [k] -> z1 - k z3, [inf] -> z3): the definition of R+, the trace facts of the
        chart, Proposition 4.5.1 (1), (1)', (2), (2)', (3), the identity (*) v(0,a) + v(b,0) = v(c, ab + c) on R+, and
        the instance of Corollary 4.3.10 used for the uniformizer step.
"""
import itertools
import random
import sys
from collections import Counter
from fractions import Fraction as Fr

random.seed(91209)
SAMPLES = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
checks, fails = 0, Counter()


def check(ok, label):
    global checks
    checks += 1
    if not ok:
        fails[label] += 1


# ---------------------------------------------------------------- Part A: PG(2, 3)
def norm3(v):
    v = tuple(a % 3 for a in v)
    for a in v:
        if a:
            inv = 1 if a == 1 else 2
            return tuple((inv * b) % 3 for b in v)
    raise ValueError("zero vector")


PTS = sorted({norm3(v) for v in itertools.product(range(3), repeat=3) if any(v)})
IDX = {q: i for i, q in enumerate(PTS)}
N = len(PTS)


def on(l, p):
    return sum(a * b for a, b in zip(PTS[l], PTS[p])) % 3 == 0


def cross_idx(i, j):
    u, w = PTS[i], PTS[j]
    return IDX[norm3((u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]))]


flag_count = Counter()
nhex = 0
for a in range(N):
    for b in range(N):
        if a == b:
            continue
        O = cross_idx(a, b)
        Apts = [p for p in range(N) if on(a, p) and p != O]
        Bpts = [p for p in range(N) if on(b, p) and p != O]
        for A in itertools.permutations(Apts):
            for B in itertools.permutations(Bpts):
                nhex += 1
                L = {(i, j): cross_idx(A[i], B[j]) for i in range(3) for j in range(3) if i != j}
                C = [cross_idx(L[(1, 2)], L[(2, 1)]), cross_idx(L[(0, 2)], L[(2, 0)]), cross_idx(L[(0, 1)], L[(1, 0)])]
                pap = cross_idx(C[0], C[1])
                check(on(pap, C[2]), "A: Pappus in PG(2,3)")
                pts9 = set(A) | set(B) | set(C)
                lines9 = {a, b, pap} | set(L.values())
                check(len(pts9) == 9 and len(lines9) == 9, "A: nine points and nine lines")
                ells = [l for l in range(N) if not any(on(l, p) for p in pts9)]
                check(len(ells) == 1, "A: exactly one line misses the nine points")
                ell = ells[0]
                check(pts9 == {p for p in range(N) if not on(ell, p)}, "A: the points are the complement of that line")
                ys = [y for y in range(N) if on(ell, y) and not any(on(l, y) for l in lines9)]
                check(len(ys) == 1, "A: exactly one point of that line is on none of the nine lines")
                y = ys[0]
                check(lines9 == {l for l in range(N) if not on(l, y)}, "A: the lines are those not through that point")
                check(all(on(cross_idx(A[i], B[i]), y) for i in range(3)), "A: the lines AiBi pass through y")
                check(on(ell, O), "A: a^b lies on the line l")
                flag_count[(y, ell)] += 1
check(len(flag_count) == 52 and len(set(flag_count.values())) == 1, "A: all 52 flags, equally often")
print(f"Part A: {nhex} Pappus hexagons of PG(2,3); flags reached: {len(flag_count)}; "
      f"hexagons per flag: {sorted(set(flag_count.values()))}")


# ---------------------------------------------------------------- Part B: chart over finite local rings
class Ring:
    def __init__(self, label, elems, add, mul, neg, unit, res, zero, one):
        self.label, self.elems, self.add, self.mul, self.neg = label, elems, add, mul, neg
        self.unit, self.res, self.zero, self.one = unit, res, zero, one
        self.inv = {}
        for x in elems:
            if unit(x):
                self.inv[x] = next(y for y in elems if mul(x, y) == one and mul(y, x) == one)

    def sub(self, x, y):
        return self.add(x, self.neg(y))


Z9 = Ring("Z/9", list(range(9)), lambda x, y: (x + y) % 9, lambda x, y: (x * y) % 9, lambda x: (-x) % 9,
          lambda x: x % 3 != 0, lambda x: x % 3, 0, 1)
F3t = Ring("F3[t]/t^2", [(a, b) for a in range(3) for b in range(3)],
           lambda x, y: ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3),
           lambda x, y: ((x[0] * y[0]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3),
           lambda x: ((-x[0]) % 3, (-x[1]) % 3), lambda x: x[0] != 0, lambda x: x[0], (0, 0), (1, 0))


def f9mul(u, w):                                       # F9 = F3[i]/(i^2 + 1), elements (a, b) = a + b i
    return ((u[0] * w[0] - u[1] * w[1]) % 3, (u[0] * w[1] + u[1] * w[0]) % 3)


def f9frob(u):                                         # u -> u^3, the conjugation a + b i -> a - b i
    return (u[0], (-u[1]) % 3)


F9 = [(a, b) for a in range(3) for b in range(3)]
SKEW = Ring("F9[t;Frob]/t^2", [(al, be) for al in F9 for be in F9],
            lambda x, y: (((x[0][0] + y[0][0]) % 3, (x[0][1] + y[0][1]) % 3),
                          ((x[1][0] + y[1][0]) % 3, (x[1][1] + y[1][1]) % 3)),
            lambda x, y: (f9mul(x[0], y[0]),
                          tuple((s + r) % 3 for s, r in zip(f9mul(x[0], y[1]), f9mul(x[1], f9frob(y[0]))))),
            lambda x: (((-x[0][0]) % 3, (-x[0][1]) % 3), ((-x[1][0]) % 3, (-x[1][1]) % 3)),
            lambda x: x[0] != (0, 0), lambda x: x[0], ((0, 0), (0, 0)), ((1, 0), (0, 0)))
noncomm = any(SKEW.mul(x, y) != SKEW.mul(y, x) for x in SKEW.elems[:20] for y in SKEW.elems[:20])
check(noncomm, "B: the skew ring is not commutative")


def join(R, P, Q):                                     # the line [m, k] through P and Q: m (xP - xQ) = yQ - yP
    m = R.mul(R.sub(Q[1], P[1]), R.inv[R.sub(P[0], Q[0])])
    return (m, R.add(R.mul(m, P[0]), P[1]))


def meet(R, L, M):                                     # the point on [m, k] and [m', k']: (m - m') x = k - k'
    x = R.mul(R.inv[R.sub(L[0], M[0])], R.sub(L[1], M[1]))
    return (x, R.sub(L[1], R.mul(L[0], x)))


def inc(R, P, L):
    return R.add(R.mul(L[0], P[0]), P[1]) == L[1]


def adapted_hexagon(R):
    """Random hexagon adapted to the flag at infinity, with q = 3 residue classes on each line."""
    reps = {}
    for x in R.elems:
        reps.setdefault(R.res(x), []).append(x)
    classes = list(reps)
    mu = random.choice(R.elems)
    nu = random.choice(reps[R.res(mu)])                # slopes congruent: a and b meet on the line at infinity
    k1 = random.choice(R.elems)
    k2 = random.choice([k for k in R.elems if R.res(k) != R.res(k1)])
    cls = random.sample(classes, 3)
    av = [random.choice(reps[c]) for c in cls]
    bv = [random.choice(reps[c]) for c in cls]        # bi congruent to ai: AiBi points to the flag's point
    A = [(x, R.sub(k1, R.mul(mu, x))) for x in av]
    B = [(x, R.sub(k2, R.mul(nu, x))) for x in bv]
    return (mu, k1), (nu, k2), A, B


def pappus_defect(R, A, B, brute=False):
    for i in range(3):
        for j in range(3):
            if i != j:
                check(R.unit(R.sub(A[i][0], B[j][0])), f"B {R.label}: unit x-difference for AiBj")
    Ls = {(i, j): join(R, A[i], B[j]) for i in range(3) for j in range(3) if i != j}
    for (i, j), L in Ls.items():
        check(inc(R, A[i], L) and inc(R, B[j], L), f"B {R.label}: the join formula")
    pairs = {3: ((0, 1), (1, 0)), 2: ((0, 2), (2, 0)), 1: ((1, 2), (2, 1))}
    C = {}
    for k, (u, w) in pairs.items():
        check(R.unit(R.sub(Ls[u][0], Ls[w][0])), f"B {R.label}: unit slope difference for the meets")
        C[k] = meet(R, Ls[u], Ls[w])
        check(inc(R, C[k], Ls[u]) and inc(R, C[k], Ls[w]), f"B {R.label}: the meet formula")
    check(R.unit(R.sub(C[1][0], C[2][0])), f"B {R.label}: unit x-difference for C1C2")
    line = join(R, C[1], C[2])
    if brute:
        chart_lines = [(m, k) for m in R.elems for k in R.elems]
        for (i, j), L in Ls.items():
            through = [M for M in chart_lines if inc(R, A[i], M) and inc(R, B[j], M)]
            check(through == [L], f"B {R.label}: the join is the only chart line through Ai, Bj")
        for k, (u, w) in pairs.items():
            pts = [(x, y) for x in R.elems for y in R.elems if inc(R, (x, y), Ls[u]) and inc(R, (x, y), Ls[w])]
            check(pts == [C[k]], f"B {R.label}: the meet is the only chart point on both lines")
    return inc(R, C[3], line)


for R in (Z9, F3t):
    bad = 0
    for s in range(SAMPLES):
        a, b, A, B = adapted_hexagon(R)
        ok = pappus_defect(R, A, B, brute=(s < 300))
        bad += not ok
    check(bad == 0, f"B {R.label}: adapted Pappus closes")
    print(f"Part B: {R.label}: adapted hexagons {SAMPLES}, Pappus failed in {bad}")

bad = tried = 0
for s in range(SAMPLES // 4):
    mu, nu, k1, k2 = (random.choice(SKEW.elems) for _ in range(4))
    A = [(x, SKEW.sub(k1, SKEW.mul(mu, x))) for x in random.sample(SKEW.elems, 3)]
    B = [(x, SKEW.sub(k2, SKEW.mul(nu, x))) for x in random.sample(SKEW.elems, 3)]
    try:
        Ls = {(i, j): join(SKEW, A[i], B[j]) for i in range(3) for j in range(3) if i != j}
        C3 = meet(SKEW, Ls[(0, 1)], Ls[(1, 0)])
        C2 = meet(SKEW, Ls[(0, 2)], Ls[(2, 0)])
        C1 = meet(SKEW, Ls[(1, 2)], Ls[(2, 1)])
        line = join(SKEW, C1, C2)
    except KeyError:                                   # a needed difference is not a unit; skip
        continue
    tried += 1
    bad += not inc(SKEW, C3, line)
check(bad > 0, "B control: the skew ring fails Pappus somewhere")
print(f"Part B control: {SKEW.label}: Pappus failed in {bad} of {tried} configurations with unit denominators")


# ---------------------------------------------------------------- Part C: the lattice model over Q, 3-adic
INF = 10 ** 9


def v3(x):
    x = Fr(x)
    if x == 0:
        return INF
    n, d, k = x.numerator, x.denominator, 0
    while n % 3 == 0:
        n //= 3
        k += 1
    while d % 3 == 0:
        d //= 3
        k -= 1
    return k


def prim(vec):
    k = min(v3(x) for x in vec)
    return [Fr(x) / Fr(3) ** k for x in vec]


def cross(u, w):
    return [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]


def u_pp(p, q):
    return min(v3(c) for c in cross(prim(p), prim(q)))


def u_ll(f, g):
    return min(v3(c) for c in cross(prim(f), prim(g)))


def u_pl(p, f):
    return v3(sum(a * b for a, b in zip(prim(p), prim(f))))


def red(x):                                            # reduction mod 3 of x with v3(x) >= 0
    x = Fr(x)
    return (x.numerator * pow(x.denominator, -1, 3)) % 3


def trace(vec):                                        # the image in PG(2, 3) at the vertex Z^3
    return IDX[norm3(tuple(red(x) for x in prim(vec)))]


def pt(x, y):
    return [Fr(x), Fr(y), Fr(1)]


def slope(m):
    return [Fr(1), -Fr(m), Fr(0)]


YINF = [Fr(0), Fr(1), Fr(0)]
XPT, OPT, EPT = slope(0), pt(0, 0), pt(1, 1)


def line(m, k):
    return [Fr(m), Fr(1), -Fr(k)]


LINF = [Fr(0), Fr(0), Fr(1)]
OX, OY = line(0, 0), [Fr(1), Fr(0), Fr(0)]           # y = 0 is [0, 0]; x = 0 is the vertical [0]


def det3(a, b, c):
    return (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))


quad = [OPT, XPT, YINF, EPT]
for tri in itertools.combinations(quad, 3):
    check(abs(det3(*tri)) == 1, "C: each triangle of the quadrangle is a basis of Z^3 (Z^3 in its apartment)")
tq = [trace(v) for v in quad]
check(all(not on(cross_idx(p, q), r) for p, q, r in itertools.combinations(tq, 3)),
      "C: the traces of O, X, Y, E form a quadrangle in R(s)")
XY1 = cross_idx(trace(XPT), trace(YINF))
check(trace(LINF) == XY1 and trace(OY) == cross_idx(trace(OPT), trace(YINF)), "C: traces of the axes")


def rand_rat():
    k = random.choice([-3, -2, -1, 0, 0, 0, 1, 1, 2, 3])
    n = random.randint(-40, 40)
    while n % 3 == 0:
        n = random.randint(-40, 40)
    d = random.choice([1, 2, 4, 5, 7, 8, 10, 11])
    return Fr(n, d) * Fr(3) ** k if random.random() > 0.05 else Fr(0)


def rand_int3(min_v=0):                                # an element of Z_(3) of valuation >= min_v
    while True:
        r = rand_rat()
        if v3(r) >= min_v:
            return r


def Rplus(r):                                          # Van Maldeghem's definition at s = Z^3
    return trace(pt(0, r)) != trace(YINF)


def v_def(r, s):                                       # v(r, s) = u((0, r), (0, s)) on R+ x R+
    return u_pp(pt(0, r), pt(0, s))


for _ in range(SAMPLES // 10):
    r = rand_rat()
    check(Rplus(r) == (v3(r) >= 0), "C: R+ is the valuation ring")
    check((trace(pt(r, 0)) != trace(XPT)) == Rplus(r), "C: (r,0)^1 != X^1 iff r in R+")
    check((trace(slope(r)) != trace(YINF)) == Rplus(r), "C: (r)^1 != Y^1 iff r in R+")
    a, b = rand_rat(), rand_rat()
    check((not on(XY1, trace(pt(a, b)))) == (Rplus(a) and Rplus(b)), "C: (a,b)^1 off X^1Y^1 iff a, b in R+")
    m, k = rand_rat(), rand_rat()
    check((not on(trace(line(m, k)), trace(YINF))) == (Rplus(m) and Rplus(k)),
          "C: [m,k]^1 not through Y^1 iff m, k in R+")
    r, s, a2, b2, m2, k2 = (rand_int3() for _ in range(6))
    a, b, m, k = (rand_int3() for _ in range(4))
    check(v_def(r, s) == v3(s - r), "C: v(r,s) = v3(s - r) on R+")
    check(u_pp(pt(r, 0), pt(s, 0)) == v_def(r, s), "C: 4.5.1(1)")
    check(u_pp(slope(r), slope(s)) == v_def(r, s), "C: 4.5.1(1)'")
    check(u_pp(pt(a, b), pt(a2, b2)) == min(v_def(a, a2), v_def(b, b2)), "C: 4.5.1(2)")
    check(u_ll(line(m, k), line(m2, k2)) == min(v_def(m, m2), v_def(k, k2)), "C: 4.5.1(2)'")
    check(u_pl(pt(a, b), line(m, k)) == v_def(k, m * a + b), "C: 4.5.1(3)")
    c = rand_int3()
    check(min(INF, v_def(0, a) + v_def(b, 0)) == v_def(c, a * b + c), "C: (*) v(0,a) + v(b,0) = v(c, ab + c) on R+")
    check(Rplus(m * a + b), "C: R+ closed under T")
    # the uniformizer step: pi of valuation 1, z of valuation >= 1, y with pi y = z, P = (y, 0) on [pi, z] and OX
    pi = Fr(3) * random.choice([1, 2, 4, 5, 7, -1, -2])
    z = rand_int3(1)
    y = z / pi
    P, Lz = pt(y, 0), line(pi, z)
    check(u_pl(P, Lz) >= INF and u_pl(P, OX) >= INF, "C: (y,0) lies on [pi, z] and on OX")
    lhs = u_pl(XPT, Lz)
    check(lhs == u_pp(P, XPT) + u_ll(OX, Lz), "C: Corollary 4.3.10 for X I OX I (y,0) I [pi,z]")
    check(lhs == u_pp(slope(pi), XPT) + u_ll(LINF, Lz), "C: Corollary 4.3.10 for X I XY I (pi) I [pi,z]")
    check((lhs, u_ll(OX, Lz), u_pp(P, XPT)) == (1, 1, 0) and Rplus(y), "C: the uniformizer step gives y in R+")

print(f"Part C: lattice model, {SAMPLES // 10} rounds")
print(f"\n{checks} checks, {sum(fails.values())} failures")
for lab, c in fails.items():
    print(f"  FAILED {c}: {lab}")
sys.exit(1 if sum(fails.values()) else 0)
