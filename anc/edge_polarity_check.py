"""edge_polarity_check.py -- exact checks for Propositions 5.4 and 5.5 and Lemma D.3 (an edge reversed by a polarity),
on the lattice model of Remark 5.3(b).

Model: the building of PGL_3(Q_3) and the form q = v1^2 + v2^2 + 3 v3^2 of
Example 4.4 of the companion paper (Remark 5.3(b)). Vertices are classes of Z_(3)-lattices, given by basis matrices; the
polarity tau maps a lattice to its dual for q. The plane at infinity is the plane of Q^3 (points <v>, lines ker phi).
Depth at a lattice L: u_L(<v>, ker phi) = v_3(phi.v) - v_L(v) - v_L*(phi), with v primitive in L and phi in L*.
  (A) L1 = tau(L0) is adjacent to L0 = Z^3, and tau(L1) = L0: tau flips the edge {L0, L1}.
  (B) The four chambers on that edge (common neighbours M_u, u in P^1(F_3)) are permuted by tau with no fixed one.
  (C) The residue condition (E): at L0 and L1, no point y has y^(1) on (y^perp)^(1); at the vertices off the edge
      that were tried it fails.
  (D) Pi_L(x, y) = c^u_L(x, y^perp), c = 1/9: Pi_L0 = Pi_{N_3}, Pi_L1 = Pi_{N_1/3}, Pi_L1(x, y) = Pi_L0(y, x),
      Pi_L0 Pi_L1 = Pi_{N_1}^2, and u_L0(x, y^perp) - u_L1(x, y^perp) = [x odd] - [y odd].
  (E) Odd points (q of odd valuation) are those whose panel from L0 passes through L1.
  (F) Lemma D.3: for even y the panel from L1 starts at the chamber vertex M_u with u the line y^(1) v P0 of
      R(L0); for odd y it starts at a vertex not adjacent to L0. The polar line (y^perp)^(1) at L0 is tau's image.
  (G) The table of D(x, y) = [u_L0(x, y^perp) >= 1]: symmetric on even pairs, always on (odd, even), never on odd pairs.
  (H) The law of the maximum (T2') for Pi_L0, Pi_L1 and Pi_1/2 = (Pi_L0 Pi_L1)^(1/2), and the inequality
      (Pi_L0(x,s') - Pi_L0(x,s)) (Pi_L1(x,s') - Pi_L1(x,s)) >= 0, at random x with an orthogonal pair s, s' on a line
      through x.
  (I) The bound of the edge family is attained: an odd x and even y with Pi_L0(y, x) = 1 and Pi_{N_1}(x, y) = 1/3.
  (J) A further property of the edge: for even y the vertex y^(2) on the panel from L1 is at distance sqrt 3 from L0, and
      its only common neighbours with L0 are y^(1) at L0 and the chamber vertex M_u.
  (K) A further identity: for odd x and even y, u_L0(x, y^perp) >= 2 exactly when D(y, x); without D(y, x) it is 1.
  (L) The symmetric part Pi_m = Pi_1/2: Pi_m = 1 on odd pairs; on even pairs Pi_m < 1 exactly when m_x = tau(m_y), and then an even
      z with Pi_m(x, z) = Pi_m(z, y) = 1 exists (the graph of full pairs is connected on each type).
  (M) Every orthogonal frame has exactly one odd point.
  (N) Control: for q' = v1^2 - v2^2 + 3 v3^2 the polarity flips the same edge but fixes two of its four chambers, and
      (E) at L0 fails exactly at the even points y whose line y^(1) v P0 is fixed.
  (K2) Van Maldeghem's Corollary 4.3.10, and the steps of the identity (K) from it: the corollary itself on random
      configurations at three vertices (with the depths of two points and of two lines computed from minors); then,
      for odd x and even y with y' the partner of y on x v y: y' is odd, u(x v y, y^perp) = 0, the shift
      u_v(y', x) = 1 + u_w(y', x), (D4') u_w(y', x) = u_v(y'^perp, x^perp), y^(1) on (y'^perp)^(1), and
      u_v(x, y^perp) = 1 + u_v(x^perp, y'^perp).
  (P) Lemma D.3(ii) through an apartment: for even y, odd A and B with residue off the line y^(1) v P0, both L0
      and L1 lie in the apartment of the triangle {y, A, B}.
  (O) Van Maldeghem's property (APP) as printed (three point-pennels meeting pairwise only at the vertex) is not
      enough: e1, e2, (1, 1, 3) have pairwise distinct but collinear residues at L0, and L0 is not in their apartment.

Usage: python3 -I -B edge_polarity_check.py [--mutate]
--mutate replaces the polar of q by that of v1^2 + v2^2 + 9 v3^2 in the depths (not in the form); checks must fail.
"""
import random
import sys
from collections import Counter
from fractions import Fraction as Fr

MUTATE = "--mutate" in sys.argv
random.seed(20261209)
checks, fails = 0, 0
fail_counts = Counter()
INF = 10 ** 9


def check(ok, label):
    global checks, fails
    checks += 1
    if not ok:
        fails += 1
        fail_counts[label] += 1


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


def mod3(x):
    x = Fr(x)
    return (x.numerator * pow(x.denominator % 3, -1, 3)) % 3


# ---------- linear algebra on 3x3 rational matrices (columns = basis vectors) ----------
def mat(rows): return [[Fr(a) for a in r] for r in rows]
def mt(A): return [[A[j][i] for j in range(3)] for i in range(3)]
def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
def mv(A, v): return [sum(A[i][k] * v[k] for k in range(3)) for i in range(3)]
def det(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
def inv(A):
    d = det(A)
    cof = [[(A[(i + 1) % 3][(j + 1) % 3] * A[(i + 2) % 3][(j + 2) % 3]
             - A[(i + 1) % 3][(j + 2) % 3] * A[(i + 2) % 3][(j + 1) % 3]) for j in range(3)] for i in range(3)]
    return [[cof[j][i] / d for j in range(3)] for i in range(3)]
def minors2(A):
    return [A[r1][c1] * A[r2][c2] - A[r1][c2] * A[r2][c1]
            for r1 in range(3) for r2 in range(r1 + 1, 3) for c1 in range(3) for c2 in range(c1 + 1, 3)]
def cross(u, w): return [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]


# ---------- the form (weights W) and its polarity ----------
W = (1, 1, 3)
def Gm(): return mat([[W[0], 0, 0], [0, W[1], 0], [0, 0, W[2]]])
def ip(u, w): return sum(Fr(k) * a * b for k, a, b in zip(W, u, w))
def polar(w):                                                       # coefficients of the line <w, .> = 0
    return [W[0] * w[0], W[1] * w[1], (9 if MUTATE else W[2]) * w[2]]
def odd(w): return v3(ip(w, w)) % 2 == 1
def pole(u, w): return [a / Fr(k) for a, k in zip(cross(u, w), W)]  # the point orthogonal to u and w


# ---------- lattices ----------
def dual(B): return inv(mm(mt(B), Gm()))                            # basis of {v : <v, L> in Z_(3)}


def elementary(B1, B2):
    T = mm(inv(B1), B2)
    e1 = min(v3(x) for r in T for x in r)
    m2 = min(v3(x) for x in minors2(T))
    return e1, m2 - e1, v3(det(T)) - m2


def same_class(B1, B2):
    a = elementary(B1, B2)
    return a[0] == a[1] == a[2]


def vdist(B1, B2):
    a = elementary(B1, B2)
    return a[1] - a[0], a[2] - a[1]


def adjacent(B1, B2): return vdist(B1, B2) in ((0, 1), (1, 0))


def vL(B, v): return min(v3(x) for x in mv(inv(B), v))
def vLs(B, phi): return min(v3(x) for x in mv(mt(B), phi))


def depth(B, v, phi):
    d = sum(a * b for a, b in zip(phi, v))
    return INF if d == 0 else v3(d) - vL(B, v) - vLs(B, phi)


def proj_norm(vec):
    """Projective normal form of a vector over F_3."""
    for x in vec:
        if x:
            inv_x = pow(x, -1, 3)
            return tuple((y * inv_x) % 3 for y in vec)
    raise ValueError


def res_point(B, v):
    a = mv(inv(B), v)
    k = min(v3(x) for x in a)
    return proj_norm([mod3(x / Fr(3) ** k) for x in a])


def res_line(B, phi):
    b = mv(mt(B), phi)
    k = min(v3(x) for x in b)
    return proj_norm([mod3(x / Fr(3) ** k) for x in b])


def incident(pt, ln): return sum(a * b for a, b in zip(pt, ln)) % 3 == 0


def point_neighbour(B, v):
    """The vertex after [L] on the sector panel from [L] toward the point <v>: L + 3^{-1} Z v~."""
    a = mv(inv(B), v)
    k = min(v3(x) for x in a)
    a = [x / Fr(3) ** k for x in a]
    i = next(j for j in range(3) if mod3(a[j]) != 0)
    cols = [[Fr(1) if r == j else Fr(0) for r in range(3)] for j in range(3) if j != i] + [[x / 3 for x in a]]
    return mm(B, mt(cols))


def Pi(B, v, w):
    if ip(w, v) == 0:
        return Fr(0)
    d = depth(B, v, polar(w))
    return Fr(0) if d >= INF else Fr(1, 9) ** d                     # infinite depth only under --mutate


def c(x): return Fr(0) if x == 0 else Fr(9) ** (-v3(x))
def N_t(t): return lambda u: max(c(u[0]), c(u[1]), Fr(t) / 3 * c(u[2]))
def proj(v, w):
    s = ip(w, v) / ip(w, w)
    return [s * x for x in w]
def PiN(N): return lambda v, w: N(proj(v, w)) / N(v)


Pi3, Pi13, Pi1 = PiN(N_t(3)), PiN(N_t(Fr(1, 3))), PiN(N_t(1))


def rvec():
    while True:
        v = [Fr(random.randint(-9, 9), random.choice([1, 1, 1, 3, 9, 2])) for _ in range(3)]
        if any(v):
            return v


def rodd():
    """A point of odd type: v1, v2 divisible by 3, v3 a unit."""
    return [Fr(3 * random.randint(-4, 4)), Fr(3 * random.randint(-4, 4)), Fr(random.choice([1, 2, 4, 5, 7, 8, -1, -2]))]


L0 = mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
L1 = dual(L0)
P0 = (0, 0, 1)
PTS = sorted({proj_norm([a, b, c_]) for a in range(3) for b in range(3) for c_ in range(3) if (a, b, c_) != (0, 0, 0)})


def line_neighbour(n):
    """L0 + 3^{-1}(the plane n.z = 0 mod 3): the line of R(L0) with normal n."""
    ker = [z for z in PTS if sum(a * b for a, b in zip(n, z)) % 3 == 0]
    b1, b2 = ker[0], ker[1]
    k = next(i for i in range(3) if n[i] % 3)
    ek = [1 if r == k else 0 for r in range(3)]
    return mt(mat([[Fr(x, 3) for x in b1], [Fr(x, 3) for x in b2], ek]))


NB_POINTS = {a: point_neighbour(L0, list(a)) for a in PTS}
NB_LINES = {n: line_neighbour(n) for n in PTS}

# (A)
check(same_class(L1, mat([[1, 0, 0], [0, 1, 0], [0, 0, Fr(1, 3)]])), "(A) tau(L0) = Z + Z + 3^-1 Z")
check(adjacent(L0, L1), "(A) L0 and L1 adjacent")
check(same_class(dual(L1), L0), "(A) tau(L1) = L0")
check(same_class(point_neighbour(L0, [0, 0, 1]), L1), "(A) L1 is the neighbour of L0 at the residue point P0 = e3")
check(len(NB_POINTS) == 13 and all(adjacent(B, L0) for B in list(NB_POINTS.values()) + list(NB_LINES.values())),
      "(A) the 26 neighbours of L0")

# (B) the chambers on the edge
U = [(1, 0), (0, 1), (1, 1), (1, 2)]
def M(u):
    u1, u2 = u
    ek = [0, 1, 0] if u == (1, 0) else [1, 0, 0]
    return mt(mat([[0, 0, Fr(1, 3)], [Fr(u1, 3), Fr(u2, 3), 0], ek]))
def tau_on_chambers():
    image = {}
    for u in U:
        hits = [u2 for u2 in U if same_class(dual(M(u)), M(u2))]
        check(len(hits) == 1, "(B) tau(M_u) is one of the M_u")
        image[u] = hits[0]
    return image
def m_of(y):
    """For even y: the line y^(1) v P0 of R(L0), as the parameter u of its chamber vertex M_u."""
    a = res_point(L0, y)
    return proj_norm([a[0], a[1]])
for u in U:
    check(adjacent(M(u), L0) and adjacent(M(u), L1), "(B) M_u is a common neighbour of L0 and L1")
image = tau_on_chambers()
check(all(image[u] != u for u in U), "(B) tau fixes no chamber on the edge")
check(all(image[image[u]] == u for u in U), "(B) tau is an involution on the chambers of the edge")
print(f"(A), (B) tau flips the edge L0 L1; its permutation of the four chambers: {image}")

# (C), (D), (E), (F), (G), (J) on random points
odd_seen = even_seen = 0
table = Counter()
for _ in range(400):
    x, y = rvec(), rvec()
    for L in (L0, L1):
        check(depth(L, y, polar(y)) == 0, "(C) the residue condition (E) at L0 and L1")
    ox, oy = odd(x), odd(y)
    check(ox == (res_point(L0, x) == P0), "(E) odd iff the panel from L0 passes through L1")
    if ip(x, y) != 0:
        check(Pi(L0, x, y) == Pi3(x, y), "(D) Pi_L0 = Pi_N3")
        check(Pi(L1, x, y) == Pi13(x, y), "(D) Pi_L1 = Pi_N1/3")
        check(Pi(L1, x, y) == Pi(L0, y, x), "(D) Pi_L1(x,y) = Pi_L0(y,x)")
        check(Pi(L0, x, y) * Pi(L1, x, y) == Pi1(x, y) ** 2, "(D) Pi_L0 Pi_L1 = Pi_N1^2")
        check(depth(L0, x, polar(y)) - depth(L1, x, polar(y)) == int(ox) - int(oy),
              "(D) u_L0 - u_L1 = [x odd] - [y odd]")
        Dxy = depth(L0, x, polar(y)) >= 1
        Dyx = depth(L0, y, polar(x)) >= 1
        if not ox and not oy:
            check(Dxy == Dyx, "(G) D symmetric on even pairs")
            check(Dxy == (m_of(x) == image[m_of(y)]), "(G) on even pairs D(x,y) iff m_x = tau(m_y)")
        if ox and not oy:
            check(Dxy, "(G) D(odd, even) always")
        if ox and oy:
            check(not Dxy, "(G) D(odd, odd) never")
        table[(ox, oy, Dxy)] += 1
    # (F) Lemma D.3 and the polar line at L0; (J) a further property of the edge
    n1 = point_neighbour(L1, y)
    if oy:
        odd_seen += 1
        check(same_class(point_neighbour(L0, y), L1), "(F) odd y: the panel from L0 starts at L1")
        check(not adjacent(n1, L0) and not same_class(n1, L0), "(F) odd y: the panel from L1 starts off L0")
        check(vdist(L0, n1) in ((2, 0), (0, 2)), "(F) odd y: y^(1) at L1 is y^(2) at L0, two steps straight")
        check(not incident(P0, res_line(L0, polar(y))), "(F) odd y: (y^perp)^(1) misses P0")
    else:
        even_seen += 1
        u = m_of(y)
        check(same_class(n1, M(u)), "(F) even y: the panel from L1 starts at the chamber vertex M_u, u = y^(1) v P0")
        u2 = image[u]
        line = proj_norm([u2[1], (-u2[0]) % 3, 0])                    # the line through P0 and (u2, 0)
        check(res_line(L0, polar(y)) == line, "(F) even y: (y^perp)^(1) at L0 is tau(M_u)")
        Y2 = point_neighbour(n1, y)
        check(vdist(L0, Y2) == (1, 1), "(J) even y: y^(2) from L1 at distance sqrt 3 from L0")
        cp = [a for a, B in NB_POINTS.items() if adjacent(B, Y2)]
        cl = [B for B in NB_LINES.values() if adjacent(B, Y2)]
        check(cp == [res_point(L0, y)] and len(cl) == 1 and same_class(cl[0], M(u)),
              "(J) even y: the common neighbours of L0 and y^(2) are y^(1) at L0 and M_u")
print(f"(C)-(G), (J) on 400 random pairs ({odd_seen} odd and {even_seen} even y); D table {dict(table)}")

# (K) a further identity, on constructed odd x and random even y
k_pairs = k_one = 0
for _ in range(300):
    x, y = rodd(), rvec()
    if odd(y) or ip(x, y) == 0:
        continue
    check(odd(x), "(K) the constructed point is odd")
    dxy, dyx = depth(L0, x, polar(y)), depth(L0, y, polar(x))
    check((dxy >= 2) == (dyx >= 1), "(K) x odd, y even: u_L0(x, y^perp) >= 2 iff D(y, x)")
    check(dxy - dyx == 1, "(K) x odd, y even: u_L0(x, y^perp) - u_L0(y, x^perp) = 1")
    if dyx == 0:
        check(dxy == 1, "(K) x odd, y even, no D(y, x): u_L0(x, y^perp) = 1")
        k_one += 1
    k_pairs += 1
print(f"(K) on {k_pairs} pairs (odd x, even y): depth 1 exactly on the {k_one} pairs without D(y, x)")


# (K2) the proof of k = 1 through Van Maldeghem's Corollary 4.3.10
def prim(vec):
    k = min(v3(x) for x in vec)
    return [x / Fr(3) ** k for x in vec]


def depth_pp(B, a, b):
    """Depth of two points at [B]: their panels agree as long as the 2x2 minors of the primitive coordinates vanish."""
    return min(v3(x) for x in cross(prim(mv(inv(B), a)), prim(mv(inv(B), b))))


def depth_ll(B, phi, psi):
    """Depth of two lines at [B], from their primitive coordinates in the dual lattice."""
    return min(v3(x) for x in cross(prim(mv(mt(B), phi)), prim(mv(mt(B), psi))))


d3_tested = 0
for B in (L0, L1, point_neighbour(L0, [1, 0, 0])):
    for _ in range(150):
        Q, P, R_ = rvec(), rvec(), rvec()
        Lf, Mf = cross(Q, P), cross(P, R_)                            # the line Q v P, and a line M through P
        if not any(Lf) or not any(Mf) or not any(cross(Lf, Mf)) or sum(a * b for a, b in zip(Mf, Q)) == 0:
            continue
        check(depth(B, Q, Mf) == depth_pp(B, P, Q) + depth_ll(B, Lf, Mf), "(K2) Corollary 4.3.10 in the model")
        d3_tested += 1
k2_pairs = 0
for _ in range(300):
    x, y = rodd(), rvec()
    if odd(y) or ip(x, y) == 0 or not any(cross(x, y)):
        continue
    lxy = cross(x, y)                                                 # the line x v y
    yp = [a - b for a, b in zip(x, proj(x, y))]                       # the partner y' of y on x v y
    check(odd(yp), "(K2) the partner of y on x v y is odd")
    check(depth(L0, x, polar(y)) == depth_pp(L0, yp, x) + depth_ll(L0, lxy, polar(y)),
          "(K2) Corollary 4.3.10 for x, x v y, y', y^perp")
    check(depth_ll(L0, lxy, polar(y)) == 0, "(K2) u_v(x v y, y^perp) = 0")
    check(depth_pp(L0, yp, x) == 1 + depth_pp(L1, yp, x), "(K2) the shift u_v(y', x) = 1 + u_w(y', x)")
    check(depth_pp(L1, yp, x) == depth_ll(L0, polar(yp), polar(x)), "(K2) (D4'): u_w(y', x) = u_v(y'^perp, x^perp)")
    check(incident(res_point(L0, y), res_line(L0, polar(yp))), "(K2) y^(1) lies on (y'^perp)^(1)")
    if res_line(L0, polar(x)) == res_line(L0, polar(yp)):
        check(depth(L0, y, polar(x)) >= 1, "(K2) equal residue lines of x^perp and y'^perp force D(y, x)")
    check(depth(L0, x, polar(y)) == 1 + depth_ll(L0, polar(x), polar(yp)),
          "(K2) u_v(x, y^perp) = 1 + u_v(x^perp, y'^perp)")
    k2_pairs += 1
print(f"(K2) Corollary 4.3.10 on {d3_tested} random configurations at three vertices; the steps of (K) on {k2_pairs} pairs")


# (P) Lemma D.3(ii) through an apartment, and (O) the printed form of (APP)
def in_apartment(B, pts):
    """Whether [B] lies in the apartment of the frame pts: their primitive coordinates form a basis of B."""
    return v3(det([prim(mv(inv(B), p)) for p in pts])) == 0


apt_tested = 0
for _ in range(200):
    y, A = rvec(), rodd()
    if odd(y):
        continue
    n = proj_norm([a % 3 for a in cross(list(P0), list(res_point(L0, y)))])   # the line y^(1) v P0 of R(L0)
    b = random.choice([z for z in PTS if sum(a * c_ for a, c_ in zip(n, z)) % 3])
    Bv = [Fr(b[i] + 3 * random.randint(-3, 3)) for i in range(3)]
    check(in_apartment(L0, [y, A, Bv]) and in_apartment(L1, [y, A, Bv]),
          "(P) L0 and L1 lie in the apartment of {y, A, B}")
    apt_tested += 1
print(f"(P) on {apt_tested} triangles: both ends of the edge lie in the apartment of {{y, A, B}}")
pts = [[1, 0, 0], [0, 1, 0], [1, 1, 3]]
res = [res_point(L0, p) for p in pts]
check(len(set(res)) == 3 and incident(res[2], proj_norm([a % 3 for a in cross(list(res[0]), list(res[1]))]))
      and not in_apartment(L0, pts), "(O) pairwise distinct, collinear residues; L0 outside the apartment")
print(f"(O) residues of e1, e2, (1, 1, 3) at L0: {res}; L0 in their apartment: {in_apartment(L0, pts)}")

# (L) the symmetric part and the connectivity of full pairs on each type
def Pm2(a, b): return Pi(L0, a, b) * Pi(L1, a, b)                 # Pi_m squared
conn = 0
for _ in range(200):
    x, y = rodd(), rodd()
    check(Pm2(x, y) == 1, "(L) Pi_m = 1 on odd pairs")
    x, y = rvec(), rvec()
    if odd(x) or odd(y):
        continue
    check((Pm2(x, y) < 1) == (m_of(x) == image[m_of(y)]), "(L) on even pairs Pi_m < 1 iff m_x = tau(m_y)")
    if Pm2(x, y) < 1:
        u3 = next(u for u in U if u not in (m_of(x), m_of(y)))
        z = [Fr(u3[0] + 3 * random.randint(-3, 3)), Fr(u3[1] + 3 * random.randint(-3, 3)), Fr(random.randint(-9, 9))]
        check(not odd(z) and m_of(z) == u3, "(L) the third point is even, on the third line")
        check(Pm2(x, z) == 1 and Pm2(z, y) == 1, "(L) x and y are joined by full pairs through z")
        conn += 1
print(f"(L) Pi_m = 1 on 200 odd pairs; {conn} even pairs with Pi_m < 1 joined through a third even point")

# (M) frames
frames = 0
for _ in range(200):
    u, w = rvec(), rvec()
    if not any(cross(u, w)):
        continue
    u2 = [a - b for a, b in zip(w, proj(w, u))]
    pl = pole(u, w)
    check(ip(u, u2) == 0 and ip(u, pl) == 0 and ip(u2, pl) == 0, "(M) the three points form a frame")
    check(sum(map(odd, (u, u2, pl))) == 1, "(M) every frame has exactly one odd point")
    frames += 1
print(f"(M) exactly one odd point in each of {frames} random frames")

# (H) the law of the maximum for Pi_L0, Pi_L1 and Pi_1/2
ss_tested = 0
for _ in range(300):
    x, r = rvec(), rvec()
    if not any(cross(x, r)):
        continue
    s = [Fr(random.randint(-4, 4)) * a + Fr(random.randint(-4, 4)) * b for a, b in zip(x, r)]
    if not any(s):
        continue
    base = x if any(cross(x, s)) else r
    s2 = [a - b for a, b in zip(base, proj(base, s))]                  # the partner of s on the line x + r
    if not any(s2):
        continue
    P = lambda a, b: Pi(L0, a, b)
    vals = [P(x, s), P(x, s2), P(s, x), P(s2, x)]
    check(max(vals[0], vals[1]) == 1, "(H) (T2') for Pi_L0 at x")
    check(max(vals[2], vals[3]) == 1, "(H) (T2') for Pi_L1 at x")
    check((vals[1] - vals[0]) * (vals[3] - vals[2]) >= 0, "(H) the product inequality at x")
    check(max(vals[0] * vals[2], vals[1] * vals[3]) == 1, "(H) (T2') for Pi_1/2 at x")
    ss_tested += 1
print(f"(H) on {ss_tested} points with an orthogonal pair on a line through each: (T2') for Pi_L0, Pi_L1, Pi_1/2; the product inequality")

# (C) the residue condition fails off the edge
off_edge = {"point neighbour of L0 at e1": point_neighbour(L0, [1, 0, 0]),
            "line neighbour of L0 missing P0": NB_LINES[(0, 0, 1)],
            "chamber vertex M_(1,0)": M((1, 0))}
for name, B in off_edge.items():
    bad = any(depth(B, y, polar(y)) >= 1 for y in (rvec() for _ in range(400)))
    check(bad, f"(C) the residue condition fails at the {name}")
    print(f"(C) the residue condition fails at the {name}: {bad}; distance type to its image {vdist(B, dual(B))}")

# (I) the edge family's bound is attained
attained = False
for _ in range(2000):
    x, y = rvec(), rvec()
    if odd(x) and not odd(y) and ip(x, y) != 0 and Pi(L0, y, x) == 1 and Pi1(x, y) == Fr(1, 3):
        attained = True
        break
check(attained, "(I) an odd x and even y with Pi_L0(y,x) = 1 and Pi_N1(x,y) = 1/3")
print(f"(I) an odd x and an even y with Pi_L0(y, x) = 1 and Pi_N1(x, y) = 1/3 exist: {attained}")

# (N) control: q' = v1^2 - v2^2 + 3 v3^2 flips the same edge and fixes two chambers on it
W = (1, -1, 3)
check(same_class(dual(L0), L1), "(N) for q' the dual of L0 is again L1")
image_c = tau_on_chambers()
fixed = sorted(u for u in U if image_c[u] == u)
check(fixed == [(1, 1), (1, 2)], "(N) for q' tau fixes the chambers M_(1,1) and M_(1,2)")
fails_where = Counter()
for _ in range(400):
    y = rvec()
    a = res_point(L0, y)
    predicted = a != P0 and m_of(y) in fixed
    found = depth(L0, y, polar(y)) >= 1
    check(found == predicted, "(N) for q' (E) at L0 fails exactly at even y with a fixed line y^(1) v P0")
    fails_where[(predicted, found)] += 1
print(f"(N) control q': tau on chambers {image_c}; (E) at L0 (predicted, found) {dict(fails_where)}")

print(f"{checks} checks, {fails} failures")
for k, n in sorted(fail_counts.items()):
    print(f"   failed: {k} ({n})")
print("all checks passed" if fails == 0 else "CHECKS FAILED")
sys.exit(1 if fails else 0)
