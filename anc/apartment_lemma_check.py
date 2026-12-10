"""apartment_lemma_check.py -- checks for Lemma D.6 (walls in the Coxeter complex of type A~2) and for the proof of
Van Maldeghem's Lemma 4.3.6 in Appendix D.

Standard library only.  Usage: python3 -I -B apartment_lemma_check.py [radius] [samples]

Part 1 (Lemma D.6, the Coxeter complex of type A~2).  Chambers are the triangles of the triangular lattice, in lattice
  coordinates (a, b) for a*u1 + b*u2 with u1 = (1, 0), u2 = (1/2, sqrt3/2): the up-triangle (a, b, +) has the vertices
  (a, b), (a+1, b), (a, b+1); the down-triangle (a, b, -) has (a+1, b), (a, b+1), (a+1, b+1).  The walls are the lines
  a = k, b = k, a + b = k.  The gallery distance is computed by a search in layers (BFS), and compared with the number of
  separating walls.  With x = (0, 0), d0 = (0, 0, +), the sector K = {a, b >= 0} at x containing d0, and the opposite
  chamber d0' = (-1, -1, -) and sector K' = -K: for all chambers e in K and e' in K' within the radius,
      dist(e, e') = dist(e, d0) + 3 + dist(d0', e').
  Control: when a sector at x adjacent to K', whose chamber at x is not opposite d0, replaces K', the gallery through
  the two chambers at x is not minimal for some pairs.
Part 2 (the lattice model: the building of PGL3 over Q with the 3-adic valuation, vertex Z^3).  For random primitive p
  and phi, P^n = Z p + 3^n Z^3 and L^n = {x : phi.x in 3^n Z} (Remark 5.3(a) of the paper).  With j = min(n, v3(phi.p)),
  the vector distance (elementary divisors) between P^n and L^n is {2(n - j), j}, so the squared distance is
  n^2 + 3(n - j)^2, as the proof of Lemma 4.3.6 computes in the apartment B'.  This is a check on a building where
  the answer is known.
"""
import itertools
import random
import sys
from collections import Counter, deque
from fractions import Fraction as Fr

R = int(sys.argv[1]) if len(sys.argv) > 1 else 7
SAMPLES = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
random.seed(91209)
checks, fails = 0, Counter()


def check(ok, label):
    global checks
    checks += 1
    if not ok:
        fails[label] += 1


# ---------------------------------------------------------------- Part 1
def verts(ch):
    a, b, o = ch
    return {(a, b), (a + 1, b), (a, b + 1)} if o == '+' else {(a + 1, b), (a, b + 1), (a + 1, b + 1)}


def strips(ch):                                       # (floor a, floor b, floor a+b) of the centroid
    a, b, o = ch
    return (a, b, a + b) if o == '+' else (a, b, a + b + 1)


def walls(c1, c2):
    return sum(abs(p - q) for p, q in zip(strips(c1), strips(c2)))


def neighbours(ch):
    a, b, o = ch
    if o == '+':
        return [(a, b, '-'), (a - 1, b, '-'), (a, b - 1, '-')]
    return [(a, b, '+'), (a + 1, b, '+'), (a, b + 1, '+')]


box = 3 * R + 6
region = {(a, b, o) for a in range(-box, box + 1) for b in range(-box, box + 1) for o in '+-'}


def bfs(src):
    dist = {src: 0}
    dq = deque([src])
    while dq:
        c = dq.popleft()
        for d in neighbours(c):
            if d in region and d not in dist:
                dist[d] = dist[c] + 1
                dq.append(d)
    return dist


def in_K(ch, sign):
    return all(sign * a >= 0 and sign * b >= 0 for a, b in verts(ch))


K = [c for c in region if in_K(c, 1) and max(max(abs(a), abs(b)) for a, b in verts(c)) <= R]
Kp = [c for c in region if in_K(c, -1) and max(max(abs(a), abs(b)) for a, b in verts(c)) <= R]
d0, d0p = (0, 0, '+'), (-1, -1, '-')
check(d0 in K and d0p in Kp and verts(d0p) == {(-1, 0), (0, -1), (0, 0)}, "1: d0 in K, d0' = -d0 in K'")
check(walls(d0, d0p) == 3, "1: opposite chambers at x are three walls apart")
dist_d0, dist_d0p = bfs(d0), bfs(d0p)
for c in K:
    check(dist_d0[c] == walls(c, d0), "1: BFS distance = number of separating walls")
for c in Kp:
    check(dist_d0p[c] == walls(c, d0p), "1: BFS distance = number of separating walls")
pairs = 0
for e in K:
    for ep in Kp:
        pairs += 1
        check(walls(e, ep) == walls(e, d0) + 3 + walls(d0p, ep), "1: Lemma D.6 additivity")
for _ in range(200):                                  # BFS spot checks of the additivity
    e, ep = random.choice(K), random.choice(Kp)
    check(bfs(e)[ep] == dist_d0[e] + 3 + dist_d0p[ep], "1: Lemma D.6 additivity (BFS)")
print(f"Part 1: |K| = {len(K)}, |K'| = {len(Kp)}, {pairs} pairs checked")

# control: a sector at x adjacent to K' (a + b <= 0, b >= 0), with its chamber at x in place of d0'
def in_sector(ch, ineqs):
    return all(all(f(a, b) >= 0 for f in ineqs) for a, b in verts(ch))


Kadj = [c for c in region if in_sector(c, [lambda a, b: -a - b, lambda a, b: b])
        and max(max(abs(a), abs(b)) for a, b in verts(c)) <= R]   # the sector at x between u2 - u1 ... and -u1
dadj = next(c for c in Kadj if (0, 0) in verts(c))
bad = sum(1 for e in K for ep in Kadj if walls(e, ep) != walls(e, d0) + walls(d0, dadj) + walls(dadj, ep))
check(bad > 0, "1 control: a non-opposite sector breaks the identity")
check(walls(d0, dadj) < 3, "1 control: the chamber of the adjacent sector at x is not opposite d0")
print(f"Part 1 control: sector adjacent to K': {bad} of {len(K) * len(Kadj)} pairs violate the identity")


# ---------------------------------------------------------------- Part 2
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


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def inv3(m):
    d = det3(m)
    cof = [[(m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3]
             - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3]) for i in range(3)] for j in range(3)]
    return [[Fr(cof[i][j]) / d for j in range(3)] for i in range(3)]


def mul(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def cols(vs):                                          # matrix with the given column vectors
    return [[Fr(vs[j][i]) for j in range(3)] for i in range(3)]


def prim_vec():
    while True:
        v = [random.randint(-30, 30) for _ in range(3)]
        if any(x % 3 for x in v):
            return v


def basis_point(p, n):
    k = next(i for i in range(3) if p[i] % 3)
    vs = [p] + [[3 ** n if t == i else 0 for t in range(3)] for i in range(3) if i != k]
    return cols(vs)


def basis_line(phi, n):
    k = next(i for i in range(3) if phi[i] % 3)
    vs = []
    for i in range(3):
        if i != k:
            v = [Fr(0)] * 3
            v[i] = Fr(1)
            v[k] = -Fr(phi[i], phi[k])
            vs.append(v)
    v = [Fr(0)] * 3
    v[k] = Fr(3 ** n, phi[k])
    vs.append(v)
    return cols(vs)


def vector_distance(b1, b2):
    m = mul(inv3(b1), b2)
    e1 = min(v3(x) for row in m for x in row)
    minors = [m[i][k] * m[j][l] - m[i][l] * m[j][k] for i, j in itertools.combinations(range(3), 2)
              for k, l in itertools.combinations(range(3), 2)]
    e12 = min(v3(x) for x in minors)
    e123 = v3(det3(m))
    e2, e3 = e12 - e1, e123 - e12
    return sorted((e2 - e1, e3 - e2))


cnt = Counter()
for _ in range(SAMPLES):
    p, phi = prim_vec(), prim_vec()
    if random.random() < 0.3:                          # make the depth larger on purpose
        k = random.randint(1, 4)
        t = next(i for i in range(3) if phi[i] % 3)
        s = sum(phi[i] * p[i] for i in range(3) if i != t)
        # choose p[t] so that phi.p is divisible by 3^k
        inv = pow(phi[t], -1, 3 ** k)
        p[t] = (-s * inv) % (3 ** k) + 3 ** k * random.randint(-2, 2)
        if not any(x % 3 for x in p):
            continue
    n = random.randint(1, 5)
    j = min(n, v3(sum(a * b for a, b in zip(phi, p))))
    vd = vector_distance(basis_point(p, n), basis_line(phi, n))
    check(vd == sorted((2 * (n - j), j)), "2: vector distance {2(n-j), j}")
    m1, m2 = vd
    check(m1 * m1 + m1 * m2 + m2 * m2 == n * n + 3 * (n - j) ** 2, "2: squared distance n^2 + 3(n-j)^2")
    cnt[(n, j)] += 1
print(f"Part 2: {sum(cnt.values())} random (p, phi, n); depth j < n in {sum(c for (n, j), c in cnt.items() if j < n)} "
      f"cases, j = n in {sum(c for (n, j), c in cnt.items() if j == n)}")
print(f"\n{checks} checks, {sum(fails.values())} failures")
for lab, c in fails.items():
    print(f"  FAILED {c}: {lab}")
sys.exit(1 if sum(fails.values()) else 0)
