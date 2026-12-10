"""Checks for Section 5 and Appendix D of "Transition probabilities on orthocomplemented projective planes".

A  The block construction of Lemma D.1, run step by step on PG(2, p) with the polarity of x^2 + y^2 + z^2.
   A finite plane has absolute points (Baer); the countable planes of Lemma D.1 have none. So every choice
   is made among non-absolute points and non-tangent lines, and the checks test the steps of the proof:
   after every step the script verifies
     U1  a flag lies in at most one block,
     U2  a block has at most one flag at each point and at most one on each line, and all its pairs are flags,
     U3  two blocks share at most one point and at most one line,
     R   the blocks are closed under tau(x, L) = (L^perp, x^perp), and no block is its own image
         (the map tau of Appendix D is the function rho in the code),
   and that the requirement handled by the step (a flag, a pair of points, a pair of blocks) is met.
B  The depth function at the standard lattice of PG(2, Q((t))) for the form x^2 + y^2 + z^2, whose
   reduction is anisotropic over Q, computed exactly with polynomials in t (Remark 5.3(a)):
     B1  (D3), Van Maldeghem's Corollary 4.3.10: Q I L I P I M gives u(Q, M) = u(P, Q) + u(L, M);
     B2  (K1): a point p on z^perp has u(p, z) = 0;
     B3  (T2'): min(u(x, y^perp), u(x, y)) = 0;
     B4  (T3): u(x, q^perp) = u(x, L^perp) + u(x_L, q^perp) for q on L and x not perpendicular to L;
     B5  |q(w)| = N(w)^2 for the max norm N (the reduction is anisotropic), so Pi(x, P) = c^u(x, P^perp)
         at the fixed vertex is the companion paper's possibility of the gauge N, the cosine
         |<v,w>|/(N(v) N(w)).

Run:  python3 -I -B possibility_building_check.py            (all checks must pass)
      python3 -I -B possibility_building_check.py --mutate   (every altered claim must be detected)
Standard library only.
"""
import sys
import random

MUTATE = '--mutate' in sys.argv
results, mutations = [], []


def check(name, cond):
    results.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def mcheck(name, detected):
    mutations.append((name, bool(detected)))
    print(('detected ' if detected else 'MISSED   ') + name)


# =====================================================================================  A: blocks
P = 101                       # PG(2, 101): 10303 points


def norm(v):
    v = [a % P for a in v]
    for a in v:
        if a:
            inv = pow(a, P - 2, P)
            return tuple((b * inv) % P for b in v)
    raise ValueError('zero vector')


def dot(u, v):
    return (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) % P


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


ALL = sorted({norm((a, b, c)) for a in range(P) for b in range(P) for c in range(P) if (a, b, c) != (0, 0, 0)})
GOOD = [v for v in ALL if dot(v, v)]          # non-absolute points; as triples, also the non-tangent lines
GOODSET = set(GOOD)


def on_line(l):
    """The points of the line with coordinates l (or the lines through the point l), non-absolute only."""
    cands = [norm(c) for c in (cross(l, (1, 0, 0)), cross(l, (0, 1, 0)), cross(l, (0, 0, 1)))
             if any(x % P for x in c)]
    a = cands[0]
    b = next(c for c in cands[1:] if c != a)          # two distinct points span the line
    pts = [a] + [norm(tuple((s * x + y) % P for x, y in zip(a, b))) for s in range(P)]
    return [x for x in pts if x in GOODSET]


def rho(f):                    # the polarity of x^2 + y^2 + z^2: point v <-> line v
    return (f[1], f[0])


class Blocks:
    def __init__(self, rng, mirror=True):
        self.rng, self.mirror = rng, mirror
        self.flags = []          # list of lists of flags (point, line)
        self.mate = []
        self.owner = {}          # flag -> block (most recent writer; U1 is checked from the lists)
        self.pb, self.lb = {}, {}  # point -> blocks, line -> blocks

    def _reg(self, b, f):
        self.flags[b].append(f)
        self.owner[f] = b
        self.pb.setdefault(f[0], set()).add(b)
        self.lb.setdefault(f[1], set()).add(b)

    def new_pair(self, fl):
        b = len(self.flags)
        self.flags += [[], []]
        self.mate += [b + 1, b]
        for f in fl:
            self._reg(b, f)
            self._reg(b + 1, rho(f))
        return b

    def extend(self, b, f):
        self._reg(b, f)
        if self.mirror:
            self._reg(self.mate[b], rho(f))

    def used_pt(self, x):
        return bool(self.pb.get(x))

    def used_ln(self, l):
        return bool(self.lb.get(l))

    def fresh_point(self, avoid):
        while True:
            x = self.rng.choice(GOOD)
            if x not in avoid and not self.used_pt(x) and not self.used_ln(x):
                return x

    def fresh_line_through(self, x, avoid):
        cands = [l for l in on_line(x) if l not in avoid and not self.used_ln(l) and not self.used_pt(l)]
        return self.rng.choice(cands)

    def pts(self, b):
        return {f[0] for f in self.flags[b]}

    def lns(self, b):
        return {f[1] for f in self.flags[b]}

    # ---- the three kinds of step in the proof of Lemma D.1
    def step_flag(self, f):
        x, L = f
        avoid = {x, L}
        x2 = self.fresh_point(avoid); avoid.add(x2)
        L2 = self.fresh_line_through(x2, avoid); avoid.add(L2)
        x3 = self.fresh_point(avoid); avoid.add(x3)
        L3 = self.fresh_line_through(x3, avoid)
        return self.new_pair([(x, L), (x2, L2), (x3, L3)])

    def step_points(self, x, y, same_line=False):
        if same_line:                                   # mutation: both flags on the line x v y
            l = norm(cross(x, y)); lam = mu = l
        else:
            lams = [l for l in on_line(x) if (x, l) not in self.owner and l != y]
            self.rng.shuffle(lams)
            lam = mu = None
            for lam in lams:
                mus = [m for m in on_line(y) if (y, m) not in self.owner and m != x and m != lam
                       and not (self.lb.get(lam, set()) & self.lb.get(m, set()))]
                if mus:
                    mu = self.rng.choice(mus)
                    break
            if mu is None:
                raise RuntimeError('no admissible pair of lines')
        avoid = {x, y, lam, mu}
        r = self.fresh_point(avoid); avoid.add(r)
        nu = self.fresh_line_through(r, avoid)
        return self.new_pair([(x, lam), (y, mu), (r, nu)])

    def step_blocks(self, b, c, reuse=False):
        others = [d for d in range(len(self.flags)) if d not in (b, c) and len(self.pts(d) & self.pts(b)) == 1
                  and self.pts(d) - self.pts(b) - self.pts(c)] if reuse else []
        if others:                                      # mutation: a point of a block that meets b
            d = self.rng.choice(others)
            x = self.rng.choice(sorted(self.pts(d) - self.pts(b) - self.pts(c)))
            lams = [l for l in on_line(x) if not self.used_ln(l) and not self.used_pt(l) and l != x]
            lam, lam2 = self.rng.sample(lams, 2)
        else:
            x = self.fresh_point(set())
            lam = self.fresh_line_through(x, {x})
            lam2 = self.fresh_line_through(x, {x, lam})
        self.extend(b, (x, lam))
        self.extend(c, (x, lam2))

    # ---- invariants
    def violations(self):
        bad = []
        seen = {}
        for b, fl in enumerate(self.flags):
            ps = [f[0] for f in fl]; ls = [f[1] for f in fl]
            if len(set(ps)) != len(ps) or len(set(ls)) != len(ls):
                bad.append('U2 block %d' % b)
            if any(dot(f[0], f[1]) for f in fl):
                bad.append('U2 non-flag in block %d' % b)
            for f in fl:
                if f in seen and seen[f] != b:
                    bad.append('U1 flag in blocks %d, %d' % (seen[f], b))
                seen[f] = b
        for attr in ('pb', 'lb'):
            cnt = {}
            for e, bs in getattr(self, attr).items():
                bs = sorted(bs)
                for i in range(len(bs)):
                    for j in range(i + 1, len(bs)):
                        k = (bs[i], bs[j]); cnt[k] = cnt.get(k, 0) + 1
            bad += ['U3 %s blocks %s share %d' % (attr, k, n) for k, n in cnt.items() if n > 1]
        for b, fl in enumerate(self.flags):
            m = self.mate[b]
            if m == b or self.mate[m] != b or {rho(f) for f in fl} != set(self.flags[m]):
                bad.append('R block %d' % b)
        return bad


def run_A(steps, seed, mutation=None):
    rng = random.Random(seed)
    B = Blocks(rng, mirror=(mutation != 'nomirror'))
    ok_inv, ok_req, done = True, True, {'flag': 0, 'points': 0, 'blocks': 0, 'mates': 0}
    for s in range(steps):
        kind = rng.random()
        if kind < 0.3 or len(B.flags) < 4:
            while True:
                x = rng.choice(GOOD); L = rng.choice(on_line(x))
                if (x, L) not in B.owner:
                    break
            B.step_flag((x, L)); done['flag'] += 1
            ok_req &= (x, L) in B.owner
        elif kind < 0.6:
            used = sorted(B.pb)
            while True:
                x, y = rng.sample(used, 2)
                if not (B.pb[x] & B.pb[y]):
                    break
            B.step_points(x, y, same_line=(mutation == 'sameline')); done['points'] += 1
            ok_req &= bool(B.pb[x] & B.pb[y])
        else:
            n = len(B.flags)
            for _ in range(200):
                b = rng.randrange(n)
                c = B.mate[b] if rng.random() < 0.3 else rng.randrange(n)
                if c != b and (not (B.pts(b) & B.pts(c)) or mutation == 'meeting'):
                    break
            else:
                continue
            if mutation == 'meeting' and not (B.pts(b) & B.pts(c)):
                continue
            B.step_blocks(b, c, reuse=(mutation == 'reuse')); done['blocks'] += 1
            done['mates'] += (c == B.mate[b])
            ok_req &= len(B.pts(b) & B.pts(c)) >= 1
            if c == B.mate[b]:
                ok_req &= len(B.lns(b) & B.lns(c)) >= 1       # a mate pair meets in a point and a line
        v = B.violations()
        if v:
            ok_inv = False
            if mutation:
                return False, ok_req, done, v[:3]
    return ok_inv, ok_req, done, []


print('--- A: the block construction of Lemma D.1 on PG(2, %d), non-absolute part' % P)
okA, reqA, doneA, _ = run_A(600, 20261206)
check('A1 U1, U2, U3 and closure under tau hold after each of 600 steps (%s)' % doneA, okA)
check('A2 each step meets its requirement (a mate pair then shares a point and a line)', reqA)
okA2, reqA2, doneA2, _ = run_A(600, 7)
check('A3 the same with another seed (%s)' % doneA2, okA2 and reqA2)

# =====================================================================================  B: depths
INF = 10**9


def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pneg(a):
    return [-x for x in a]


def pmul(a, b):
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def ordp(a):
    for i, x in enumerate(a):
        if x:
            return i
    return INF


def vdot(u, v, g=(1, 1, 1)):
    s = [0]
    for i in range(3):
        s = padd(s, pmul([g[i]], pmul(u[i], v[i])))
    return s


def vcross(u, v):
    return [padd(pmul(u[1], v[2]), pneg(pmul(u[2], v[1]))),
            padd(pmul(u[2], v[0]), pneg(pmul(u[0], v[2]))),
            padd(pmul(u[0], v[1]), pneg(pmul(u[1], v[0])))]


def prim(v):
    k = min(ordp(c) for c in v)
    if k >= INF:
        raise ValueError
    return [c[k:] if len(c) > k else [0] for c in v]


def vord(v):
    return min(ordp(c) for c in v)


def u_pp(x, y):                # points or lines: depth of agreement of primitive vectors
    return vord(vcross(x, y))


def u_pl(x, l, g=(1, 1, 1)):  # point x, line with coordinates l: depth of incidence
    return ordp(vdot(x, l, g))


rB = random.Random(42)


def rpoly(deg=3):
    return [rB.randint(-3, 3) for _ in range(deg + 1)]


def rvec(depth_near=None):
    while True:
        v = [rpoly() for _ in range(3)]
        if depth_near is not None:
            k = rB.randint(1, 4)
            v = [padd(depth_near[i], [0] * k + v[i]) for i in range(3)]
        try:
            return prim(v)
        except ValueError:
            continue


def scal(a, v):
    return [pmul(a, c) for c in v]


print('--- B: depths at the standard lattice of PG(2, Q((t))), form x^2 + y^2 + z^2')
okB1 = okB2 = okB3 = okB4 = okB5 = True
nB1 = nB4 = 0
deep = posB3 = 0


def near(v, k, w):
    """v + t^k w, made primitive."""
    return prim([padd(v[i], [0] * k + w[i]) for i in range(3)])


for _ in range(400):
    Pt = rvec()
    r1 = rvec()
    l = prim(vcross(Pt, r1))
    m = prim(vcross(Pt, near(r1, rB.randint(1, 3), rvec()) if rB.random() < 0.6 else rvec()))
    D = prim(vcross(l, rvec()))                      # a point of L
    Q = near(Pt, rB.randint(1, 3), D) if rB.random() < 0.6 else D
    uQM, uPQ, uLM = u_pl(Q, m), u_pp(Pt, Q), u_pp(l, m)
    if uPQ < INF and uLM < INF:
        okB1 &= (uQM == uPQ + uLM); nB1 += 1
        deep += (uPQ > 0 and uLM > 0)
    z = rvec(); p_on = prim(vcross(z, rvec()))
    okB2 &= (u_pp(p_on, z) == 0)
    x = rvec(); y = rvec(depth_near=x) if rB.random() < 0.6 else rvec()
    okB3 &= (min(u_pl(x, y), u_pp(x, y)) == 0)
    posB3 += (0 < u_pp(x, y) < INF)
    # (T3): L with pole z, q on L, x not equal to z
    zz = rvec(); L = zz
    q = prim(vcross(L, rvec()))
    xx = rvec(depth_near=zz) if rB.random() < 0.5 else rvec()
    if u_pp(xx, zz) < INF:
        xL = prim([padd(a, pneg(b)) for a, b in zip(scal(vdot(L, L), xx), scal(vdot(xx, L), L))])
        lhs = u_pl(xx, q); rhs = u_pp(xx, zz) + u_pl(xL, q)
        okB4 &= (lhs == rhs); nB4 += 1
    # B5: the max norm N at the fixed vertex has |q(w)| = N(w)^2 (Springer: the reduction is anisotropic),
    # so the companion paper's Pi_N(x, y) = N(w)|<w,v>|/(|q(w)| N(v)) is |<v,w>|/(N(v)N(w)) = c^u(x, y^perp)
    w = [[0] * rB.randint(0, 3) + rpoly() for _ in range(3)]
    if vord(w) < INF:
        okB5 &= (ordp(vdot(w, w)) == 2 * vord(w))
check('B1 Corollary 4.3.10 of Van Maldeghem 1988 on %d configurations Q I L I P I M (%d with both depths > 0)'
      % (nB1, deep), okB1 and deep > 20)
check('B2 (K1): p on z^perp has u(p, z) = 0', okB2)
check('B3 (T2\'): min(u(x, y^perp), u(x, y)) = 0 on 400 pairs, %d of them at positive depth' % posB3,
      okB3 and posB3 > 100)
check('B4 (T3): u(x, q^perp) = u(x, L^perp) + u(x_L, q^perp) on %d configurations' % nB4, okB4)
check('B5 |q(w)| = N(w)^2 for the max norm N, so the possibility of the gauge N is c^u(x, y^perp)', okB5)

if MUTATE:
    print('--- mutations')
    for mut, label in (('nomirror', 'A-mut1: extending a block without its mirror breaks closure under tau'),
                       ('sameline', 'A-mut2: both flags of a new block on the line x v y break U2'),
                       ('reuse', 'A-mut3: a used point for a pair of blocks breaks U3'),
                       ('meeting', 'A-mut4: joining two blocks that already meet breaks U3')):
        ok, req, done, v = run_A(400, 11, mutation=mut)
        mcheck(label + (' %s' % v[:1]), not ok)
    # B: a form whose reduction has a zero, x^2 + y^2 - 2 z^2 (zero (1, 1, 1)): (T2') fails near it
    g = (1, 1, -2)
    bad = False
    for _ in range(300):
        x = rvec(depth_near=[[1], [1], [1]]); y = rvec(depth_near=[[1], [1], [1]])
        if min(u_pl(x, y, g), u_pp(x, y)) > 0:
            bad = True; break
    mcheck('B-mut1: with x^2 + y^2 - 2z^2 (reduction isotropic) (T2\') fails near (1, 1, 1)', bad)
    badB = False
    for _ in range(200):
        Pt = rvec(); r1 = rvec(); l = prim(vcross(Pt, r1))
        m = prim(vcross(Pt, near(r1, 1, rvec()))); Q = prim(vcross(l, rvec()))
        if u_pp(Pt, Q) < INF and 0 < u_pp(l, m) < INF and u_pl(Q, m) != u_pp(Pt, Q):
            badB = True; break
    mcheck('B-mut2: dropping u(L, M) from Corollary 4.3.10 is detected', badB)

nf = sum(1 for _, ok in results if not ok)
print('%d checks, %d failed' % (len(results), nf))
if MUTATE:
    nm = sum(1 for _, d in mutations if not d)
    print('%d mutated checks, %d missed' % (len(mutations), nm))
    sys.exit(1 if (nf or nm) else 0)
sys.exit(1 if nf else 0)
