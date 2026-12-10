"""exotic_building_check.py -- the example of Proposition 5.6 (Appendix D): an exotic triangle building of order 3, a
polarity that reverses an edge without fixing a chamber, and Pappus hexagons of V_2(1) that do not close.

Standard library only.  Usage: python3 -I -B exotic_building_check.py [samples]
Writes the certificate to exotic_building_certificate.txt (next to this script).

Data as in Appendix D.  Points of PG(2, 3) are numbered 0..12 as the vectors
(0,0,1), (0,1,0), (0,1,1), (0,1,2), (1,0,0), (1,0,1), (1,0,2), (1,1,0), (1,1,1), (1,1,2), (1,2,0), (1,2,1), (1,2,2);
line number i is the line with coordinates vector i.  sigma is an involution of the points, lambda(x) is line
number sigma(x), and T is a set of triples (x, y, z) closed under cyclic rotation.  Gamma_T = < a_x | a_x a_y a_z = 1
for (x, y, z) in T >.  In the link of the vertex 1, a_x is the point x and a_y^-1 the line lambda(y).

Checks:
 1. T is a triangle presentation for lambda: (A) and (C), one third point exactly for each y on lambda(x); (B) cyclic
    closure; the link of 1 is the incidence graph of PG(2, 3).
 2. sigma is an involution fixing p = 0, and (x, y, z) in T implies (sigma z, sigma y, sigma x) in T; so phi(a_x) =
    a_{sigma x}^-1 is a type-reversing automorphism fixing 1.  It induces on R(1) the polarity x -> line number x.
 3. tau = (left multiplication by a_p) o phi is an involution exchanging 1 and a_p; on the four chambers
    {1, a_p, a_y^-1} (p on lambda(y)) it maps y to T(p, sigma y), and it fixes none of them.
 4. V_2 at the vertex 1: points a_x a_x' (x' off lambda(x)), lines a_y^-1 a_y'^-1 (y off lambda(y')), incident exactly
    when they have a common neighbour; with z = T(y, x), lambda(w) = z v x' and t = T(w, z) the common neighbour is
    a_x a_w^-1 = a_y^-1 a_t, and incidence holds exactly when x is on lambda(y) and t on lambda(y').  Checked: 117
    points and lines, 12 on each; for every pair of points (lines) with distinct images in PG(2, 3) exactly one
    joining line (common point); the capped addition of depths u(Q, M) = min(2, u(P, Q) + u(L, M)) on every chain
    Q I L I P I M.
 5. The certificate: for each of the 52 flags (y, l) of R(1), a Pappus hexagon of V_2 adapted to the flag (its nine
    points have images off l, its nine lines images not through y) in which no line of V_2 contains C1, C2 and C3.
    Each recorded hexagon is verified again from the incidence relation alone.
 6. Controls: the Hjelmslev planes over Z/9 and over F3[t]/(t^2), built from the rings; the same search over the
    same number of hexagons finds no failing hexagon for any flag.
"""
import itertools
import os
import random
import sys
from collections import Counter

random.seed(91209)
SAMPLES = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
checks, fails = 0, Counter()


def check(ok, label):
    global checks
    checks += 1
    if not ok:
        fails[label] += 1


P0 = 0
SIGMA = (0, 1, 2, 5, 7, 3, 8, 4, 6, 9, 12, 11, 10)
T_CLASSES = [(0, 1, 4), (0, 4, 12), (0, 7, 1), (0, 10, 7), (1, 5, 8), (1, 6, 3), (2, 3, 9), (2, 4, 11), (2, 9, 5),
             (2, 11, 7), (3, 6, 10), (3, 12, 7), (4, 10, 5), (5, 12, 8), (6, 6, 6), (6, 8, 11), (8, 8, 8), (9, 9, 9),
             (9, 10, 12), (11, 11, 11)]


def norm3(v):
    v = tuple(a % 3 for a in v)
    for a in v:
        if a:
            inv = 1 if a == 1 else 2
            return tuple((inv * b) % 3 for b in v)
    raise ValueError


PTS = sorted({norm3(v) for v in itertools.product(range(3), repeat=3) if any(v)})
IDX = {q: i for i, q in enumerate(PTS)}
n = len(PTS)


def on(l, p):
    return sum(a * b for a, b in zip(PTS[l], PTS[p])) % 3 == 0


def cross_idx(i, j):
    u, w = PTS[i], PTS[j]
    return IDX[norm3((u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]))]


lam = list(SIGMA)
TM = {}
for (x, y, z) in T_CLASSES:
    for (a, b, c) in ((x, y, z), (y, z, x), (z, x, y)):
        check(TM.get((a, b), c) == c, "T: a single third point")
        TM[(a, b)] = c

# 1
arcs = {(x, y) for x in range(n) for y in range(n) if on(lam[x], y)}
check(sorted(lam) == list(range(n)), "1: lambda is a bijection onto the lines")
check(set(TM) == arcs and len(arcs) == 52, "1: (A), (C): exactly one third point for each arc")
check(all(TM[(y, z)] == x for (x, y), z in TM.items()), "1: (B) cyclic closure")
# 2
check(all(SIGMA[SIGMA[i]] == i for i in range(n)) and SIGMA[P0] == P0, "2: sigma an involution fixing p")
check(all(TM[(SIGMA[z], SIGMA[y])] == SIGMA[x] for (x, y), z in TM.items()), "2: T invariant under the reversal")
check(all(lam[SIGMA[x]] == x for x in range(n)), "2: phi induces x -> line number x on R(1)")
# 3: chambers on the edge {1, a_p} are {1, a_p, a_y^-1} with p on lambda(y); tau(a_y^-1) = a_p a_{sigma y} = a_y'^-1
ys = [y for y in range(n) if on(lam[y], P0)]
tau_hat = {y: TM[(P0, SIGMA[y])] for y in ys}
check(len(ys) == 4 and sorted(tau_hat.values()) == ys and all(tau_hat[tau_hat[y]] == y for y in ys),
      "3: tau permutes the four chambers by an involution")
check(all(tau_hat[y] != y for y in ys), "3: tau fixes no chamber on the edge {1, a_p}")


class Plane:
    def __init__(self, pts, lns, inc, ppt, pln, label):
        self.pts, self.lns, self.inc, self.ppt, self.pln, self.label = pts, lns, inc, ppt, pln, label
        self.lines_of = {a: set() for a in pts}
        self.pts_of = {b: set() for b in lns}
        for a, b in inc:
            self.lines_of[a].add(b)
            self.pts_of[b].add(a)
        self.lifts = {}
        for b in lns:
            for a in self.pts_of[b]:
                self.lifts.setdefault((b, ppt[a]), []).append(a)

    def u_pp(self, a, b):
        return 2 if a == b else (1 if self.ppt[a] == self.ppt[b] else 0)

    def u_ll(self, a, b):
        return 2 if a == b else (1 if self.pln[a] == self.pln[b] else 0)

    def u_pl(self, a, b):
        return 2 if b in self.lines_of[a] else (1 if on(self.pln[b], self.ppt[a]) else 0)

    def structure(self):
        lab = self.label
        check(len(self.pts) == 117 and len(self.lns) == 117, f"4 {lab}: 117 points, 117 lines")
        check({len(s) for s in self.lines_of.values()} == {12} and {len(s) for s in self.pts_of.values()} == {12},
              f"4 {lab}: 12 on each")
        for a, b in itertools.combinations(self.pts, 2):
            if self.ppt[a] != self.ppt[b]:
                check(len(self.lines_of[a] & self.lines_of[b]) == 1, f"4 {lab}: one join of non-neighbours")
        for a, b in itertools.combinations(self.lns, 2):
            if self.pln[a] != self.pln[b]:
                check(len(self.pts_of[a] & self.pts_of[b]) == 1, f"4 {lab}: one meet of non-neighbours")
        for Q in self.pts:
            for L in self.lines_of[Q]:
                for P in self.pts_of[L]:
                    for M in self.lines_of[P]:
                        check(self.u_pl(Q, M) == min(2, self.u_pp(P, Q) + self.u_ll(L, M)),
                              f"4 {lab}: capped addition of depths")

    def join(self, a, b):
        (l,) = self.lines_of[a] & self.lines_of[b]
        return l

    def meet(self, L, M):
        (a,) = self.pts_of[L] & self.pts_of[M]
        return a

    def random_hexagon(self):
        while True:
            a2, b2 = random.sample(self.lns, 2)
            if self.pln[a2] != self.pln[b2]:
                break
        a, b = self.pln[a2], self.pln[b2]
        O = cross_idx(a, b)
        Ares = [k for k in range(n) if on(a, k) and k != O]
        Bres = [k for k in range(n) if on(b, k) and k != O]
        random.shuffle(Ares)
        random.shuffle(Bres)
        A = [random.choice(self.lifts[(a2, k)]) for k in Ares]
        B = [random.choice(self.lifts[(b2, k)]) for k in Bres]
        return a2, b2, A, B

    def evaluate(self, a2, b2, A, B):
        Ls = {(i, j): self.join(A[i], B[j]) for i in range(3) for j in range(3) if i != j}
        C = [self.meet(Ls[(1, 2)], Ls[(2, 1)]), self.meet(Ls[(0, 2)], Ls[(2, 0)]), self.meet(Ls[(0, 1)], Ls[(1, 0)])]
        line = self.join(C[0], C[1])
        closes = C[2] in self.pts_of[line]
        tp = [self.ppt[x] for x in A + B + C]
        tl = [self.pln[l] for l in [a2, b2, line] + list(Ls.values())]
        (ell,) = [l for l in range(n) if not any(on(l, x) for x in tp)]
        (y,) = [q for q in range(n) if on(ell, q) and not any(on(l, q) for l in tl)]
        return closes, (y, ell), (Ls, C, line)


def verify(P, flag, a2, b2, A, B, Ls, C, line):
    """Recheck a recorded failing hexagon from the incidence relation alone."""
    inc = P.inc
    y, ell = flag
    lab = f"5 {P.label}"
    check(all((x, a2) in inc for x in A) and all((x, b2) in inc for x in B), f"{lab}: Ai on a, Bj on b")
    ta, tb = P.pln[a2], P.pln[b2]
    O = cross_idx(ta, tb)
    check(ta != tb and sorted(P.ppt[x] for x in A) == sorted(k for k in range(n) if on(ta, k) and k != O)
          and sorted(P.ppt[x] for x in B) == sorted(k for k in range(n) if on(tb, k) and k != O),
          f"{lab}: the images of the Ai (Bj) are the three points of a (b) other than a^b")
    for (i, j), L in Ls.items():
        through = [M for M in P.lns if (A[i], M) in inc and (B[j], M) in inc]
        check(through == [L], f"{lab}: exactly one line through Ai and Bj")
    for k, (u, w) in enumerate((((1, 2), (2, 1)), ((0, 2), (2, 0)), ((0, 1), (1, 0)))):
        common = [x for x in P.pts if (x, Ls[u]) in inc and (x, Ls[w]) in inc]
        check(common == [C[k]], f"{lab}: exactly one common point C{k + 1}")
    lines12 = [M for M in P.lns if (C[0], M) in inc and (C[1], M) in inc]
    check(lines12 == [line], f"{lab}: exactly one line through C1 and C2")
    check(not [M for M in lines12 if (C[2], M) in inc], f"{lab}: no line through C1, C2 and C3")
    tp = [P.ppt[x] for x in A + B + C]
    tl = [P.pln[l] for l in [a2, b2, line] + list(Ls.values())]
    check(on(ell, y) and len(set(tp)) == 9 and not any(on(ell, x) for x in tp), f"{lab}: points adapted to the flag")
    check(len(set(tl)) == 9 and not any(on(l, y) for l in tl), f"{lab}: lines adapted to the flag")


def certificate(P, samples):
    tried, failed, found = Counter(), Counter(), {}
    for _ in range(samples):
        a2, b2, A, B = P.random_hexagon()
        closes, flag, data = P.evaluate(a2, b2, A, B)
        tried[flag] += 1
        if not closes:
            failed[flag] += 1
            found.setdefault(flag, (a2, b2, A, B) + data)
    return tried, failed, found


def ring_plane(elems, add, mul, unit, red, label):
    def canon(v):
        for c in v:
            if unit(c):
                inv = next(u for u in elems if mul(u, c) == elems[1])
                return tuple(mul(inv, d) for d in v)
        return None
    vecs = sorted({canon(v) for v in itertools.product(elems, repeat=3)} - {None})
    inc = set()
    for a in vecs:
        for b in vecs:
            s = elems[0]
            for x, y in zip(a, b):
                s = add(s, mul(x, y))
            if s == elems[0]:
                inc.add((a, b))
    proj = {v: IDX[norm3(tuple(red(c) for c in v))] for v in vecs}
    return Plane(vecs, vecs, inc, proj, proj, label)


def main():
    # 4: V_2 at the vertex 1
    pts2 = [(x, xp) for x in range(n) for xp in range(n) if not on(lam[x], xp)]
    lns2 = [(y, yp) for y in range(n) for yp in range(n) if not on(lam[yp], y)]
    lset = set(lns2)
    inc = set()
    for (x, xp) in pts2:
        for y in range(n):
            if on(lam[y], x):
                z = TM[(y, x)]
                w = lam.index(cross_idx(z, xp))          # lambda(w) = z v x'
                t = TM[(w, z)]
                for yp in range(n):
                    if (y, yp) in lset and on(lam[yp], t):
                        inc.add(((x, xp), (y, yp)))
    V = Plane(pts2, lns2, inc, {a: a[0] for a in pts2}, {b: lam[b[0]] for b in lns2}, "V_2")
    controls = [ring_plane(list(range(9)), lambda a, b: (a + b) % 9, lambda a, b: (a * b) % 9,
                           lambda a: a % 3 != 0, lambda a: a % 3, "H(Z/9)"),
                ring_plane([(0, 0), (1, 0)] + [(a, b) for a in range(3) for b in range(3)
                                               if (a, b) not in ((0, 0), (1, 0))],
                           lambda u, v: ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3),
                           lambda u, v: ((u[0] * v[0]) % 3, (u[0] * v[1] + u[1] * v[0]) % 3),
                           lambda u: u[0] != 0, lambda u: u[0], "H(F3[t]/t^2)")]
    flags = [(y, l) for l in range(n) for y in range(n) if on(l, y)]
    check(len(flags) == 52, "5: R(1) has 52 flags")
    out = []
    for P in [V] + controls:
        P.structure()
        tried, failed, found = certificate(P, SAMPLES)
        print(f"{P.label}: {SAMPLES} random Pappus hexagons; flags reached {len(tried)}; "
              f"hexagons per flag {min(tried.values())}..{max(tried.values())}; "
              f"failing hexagons {sum(failed.values())}; flags with a failing hexagon {len(found)}")
        if P is V:
            check(set(found) == set(flags), "5: a failing hexagon adapted to every flag")
            for flag in flags:
                if flag in found:
                    a2, b2, A, B, Ls, C, line = found[flag]
                    verify(V, flag, a2, b2, A, B, Ls, C, line)
                    out.append((flag, a2, b2, A, B, C, line))
            print(f"   failing per flag: {min(failed.values())}..{max(failed.values())} of "
                  f"{min(tried.values())}..{max(tried.values())}")
        else:
            check(not failed, f"6: no failing hexagon in {P.label}")
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "exotic_building_certificate.txt")
    with open(path, "w") as f:
        f.write("# exotic_building_certificate.txt -- written by exotic_building_check.py; one failing Pappus hexagon of V_2 at the\n"
                "# vertex 1 for each flag (y, l) of R(1).  Points of V_2 are pairs (x, x') for a_x a_x'; lines are pairs\n"
                "# (y, y') for a_y^-1 a_y'^-1.  a, b: the two lines; A, B: the points A1..A3 on a and B1..B3 on b; C: the\n"
                "# points C1 = A2B3^A3B2, C2 = A1B3^A3B1, C3 = A1B2^A2B1; C1C2: the line through C1 and C2, which misses C3.\n"
                "# y and l are given by their coordinate vectors in PG(2, 3).\n")
        for (flag, a2, b2, A, B, C, line) in out:
            y, ell = flag
            f.write(f"y={PTS[y]} l={PTS[ell]}\ta={a2} b={b2}\tA={A}\tB={B}\tC={C}\tC1C2={line}\n")
    print(f"certificate: {len(out)} hexagons written to exotic_building_certificate.txt")
    print(f"\n{checks} checks, {sum(fails.values())} failures")
    for lab, c in fails.items():
        print(f"  FAILED {c}: {lab}")
    sys.exit(1 if sum(fails.values()) else 0)


main()
