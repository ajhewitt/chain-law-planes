"""Checks for Remark 5.3(b) of "Transition probabilities on orthocomplemented projective planes".

On Q^3 with q(v) = v1^2 + v2^2 + 3 v3^2, the gauges N_t, 1/3 <= t <= 3, of Example 4.4 of the companion
paper ("Transition probabilities with the chain law fix the scalars of a Hermitian space") have scale
|.|_3^2. The script works with their square roots, the norms of Remark 5.3(b), which have scale |.|_3;
it writes them N_s, with t = 3^(2s) and -1/2 <= s <= 1/2:
    N_s(v) = |q(v)|_3^(1/2)          if nu_3(q(v)) is even,
    N_s(v) = 3^s |q(v)|_3^(1/2)      if nu_3(q(v)) is odd.
In this normalisation the norm max(|v1|, |v2|, (t/3)^(1/2) |v3|) of the remark is D_s below, and the
identity N_t(w) N_{1/t}(w) = |q(w)|_3^2 of the remark's normalisation is E6.
The script checks, on random rational vectors:
  E1  nu_3(q(v)) = min(2 min(nu(v1), nu(v2)), 1 + 2 nu(v3))  (x^2 + y^2 has no nonzero zero mod 3)
  E2  N_s is the diagonal norm D_s(v) = max(|v1|, |v2|, 3^(s - 1/2) |v3|) for -1/2 <= s <= 1/2
  E3  D_s satisfies (N2), D(u + w) = max(D(u), D(w)) for q-orthogonal u, w, for -1/2 <= s <= 1/2,
      and fails it for s = -3/4 and s = 3/4 (that is t = 3^(-3/2) and t = 3^(3/2))
  E4  the polarity of q sends D_s to its dual D_s^sigma(v) = sup_w |<v,w>| / D_s(w), which is D_{-s};
      the bound is never exceeded by sampled w and is attained at a basis vector; only s = 0 is fixed
  E5  the unit balls of D_{1/2} and D_{-1/2} are the lattices Z_3^3 and Z_3 + Z_3 + 3^(-1) Z_3, which
      differ by index 3 (adjacent vertices); so the gauges form the closed edge between two adjacent
      vertices, the polarity exchanges its ends and fixes its midpoint.
  E6  N_s(w) N_{-s}(w) = |q(w)|_3 for every w when -1/2 <= s <= 1/2 (the gauge times its image under the
      polarity is |q|), so Pi_{N_s}(x, y) = N_s(w) |<w,v>| / (|q(w)| N_s(v)) = |<v,w>| / (N_s(v) N_{-s}(w)):
      x is measured by N_s and y by its image N_{-s}; the identity fails for s = 3/4.
Every norm here is a power of 3, so the script compares exponents exactly (Fractions).

Run:  python3 -I -B gauge_edge_check.py            (all checks must pass)
      python3 -I -B gauge_edge_check.py --mutate   (every altered claim must be detected)
Standard library only.
"""
import sys
import random
from fractions import Fraction as F

MUTATE = '--mutate' in sys.argv
results, mutations = [], []
BIG = 10**9          # stands for nu(0) = infinity


def check(name, cond):
    results.append((name, bool(cond)))
    print(('PASS ' if cond else 'FAIL ') + name)


def mcheck(name, detected):
    mutations.append((name, bool(detected)))
    print(('detected ' if detected else 'MISSED   ') + name)


def nu3(x):
    """3-adic valuation of a rational number; BIG for 0."""
    x = F(x)
    if x == 0:
        return BIG
    k, n, d = 0, abs(x.numerator), x.denominator
    while n % 3 == 0:
        n //= 3
        k += 1
    while d % 3 == 0:
        d //= 3
        k -= 1
    return k


Q = (1, 1, 3)
def q(v): return sum(Q[i]*v[i]**2 for i in range(3))
def ip(v, w): return sum(Q[i]*v[i]*w[i] for i in range(3))
def add(v, w): return [v[i] + w[i] for i in range(3)]
def cross(a, b): return [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]]


def labs(x):
    """log_3 |x|_3, or None for x = 0."""
    n = nu3(x)
    return None if n == BIG else -n


def mx(*xs):
    xs = [x for x in xs if x is not None]
    return max(xs) if xs else None


def logN(v, s):
    """log_3 of the norm N_s at v (the square root of the gauge N_t, t = 3^(2s))."""
    e = nu3(q(v))
    return F(-e, 2) + (s if e % 2 else 0)


def logD(v, s):
    """log_3 of the diagonal norm D_s at v: weights 1, 1, 3^(s - 1/2)."""
    c = labs(v[2])
    return mx(labs(v[0]), labs(v[1]), None if c is None else c + s - F(1, 2))


def logdual_closed(v, s):
    """log_3 of sup_w |<v,w>| / D_s(w) for the diagonal norm: max_i |Q_i v_i| / weight_i."""
    c = labs(Q[2]*v[2])
    return mx(labs(v[0]), labs(v[1]), None if c is None else c - (s - F(1, 2)))


rng = random.Random(20261206)


def rvec():
    while True:
        v = [F(rng.randint(-40, 40)) * F(3)**rng.randint(-3, 3) for _ in range(3)]
        if any(v):
            return v


def rorth(u):
    """a random nonzero w with <u, w> = 0: w is Euclidean-orthogonal to G u, G = diag(1, 1, 3)."""
    Gu = [Q[i]*u[i] for i in range(3)]
    while True:
        w = cross(rvec(), Gu)
        if any(w):
            return w


S_IN = [F(-1, 2), F(-1, 4), F(0), F(1, 4), F(1, 2)]
S_OUT = [F(-3, 4), F(3, 4)]
vs = [rvec() for _ in range(3000)]

print('--- E1, E2: the gauges are diagonal norms')
ok1 = all(nu3(q(v)) == min(2*min(nu3(v[0]), nu3(v[1])), 1 + 2*nu3(v[2])) for v in vs)
check('E1 nu_3(q(v)) = min(2 min(nu(v1), nu(v2)), 1 + 2 nu(v3)) on 3000 vectors', ok1)
ok2 = all(logN(v, s) == logD(v, s) for v in vs for s in S_IN)
check('E2 N_s = D_s for s = -1/2, -1/4, 0, 1/4, 1/2 on 3000 vectors', ok2)

print('--- E3: (N2) on orthogonal pairs')
pairs = []
for _ in range(3000):
    u = rvec()
    pairs.append((u, rorth(u)))
pairs.append(([F(1), F(0), F(1)], [F(-1), F(0), F(1, 3)]))      # a pair that separates s < -1/2
pairs.append(([F(1), F(0), F(1)], [F(3), F(0), F(-1)]))         # a pair that separates s > 1/2
assert all(ip(u, w) == 0 for u, w in pairs)


def n2_violations(s):
    bad = 0
    for u, w in pairs:
        z = add(u, w)
        if any(z) and logD(z, s) != mx(logD(u, s), logD(w, s)):
            bad += 1
    return bad


viol_in = {s: n2_violations(s) for s in S_IN}
viol_out = {s: n2_violations(s) for s in S_OUT}
check('E3a D_s satisfies (N2) on 3002 orthogonal pairs for s = -1/2, ..., 1/2', all(b == 0 for b in viol_in.values()))
check('E3b D_s violates (N2) for s = -3/4 and for s = 3/4 (counts %s)' % [viol_out[s] for s in S_OUT],
      all(b > 0 for b in viol_out.values()))

print('--- E4: the polarity sends D_s to D_{-s}')
ok4a = all(logdual_closed(v, s) == logD(v, -s) for v in vs for s in S_IN + S_OUT)
check('E4a the dual norm of D_s, transported by q, is D_{-s} (closed form)', ok4a)
ok4b = True
basis = [[F(1), F(0), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(1)]]
for v in vs[:300]:
    for s in S_IN:
        bound = logdual_closed(v, s)
        for _ in range(20):
            w = rvec()
            val = labs(ip(v, w))
            if val is not None and val - logD(w, s) > bound:
                ok4b = False
        att = mx(*[None if labs(ip(v, e)) is None else labs(ip(v, e)) - logD(e, s) for e in basis])
        ok4b = ok4b and att == bound
check('E4b sampled w never exceed the closed form, and a basis vector attains it', ok4b)
fixed = [s for s in S_IN if all(logD(v, s) == logD(v, -s) for v in vs)]
check('E4c among s = -1/2, ..., 1/2 only s = 0 gives a norm fixed by the polarity', fixed == [F(0)])

print('--- E5: the ends of the edge are adjacent vertices')
ok5 = all((logD(v, F(1, 2)) <= 0) == all(nu3(x) >= 0 for x in v) for v in vs)
ok5 = ok5 and all((logD(v, F(-1, 2)) <= 0) == (nu3(v[0]) >= 0 and nu3(v[1]) >= 0 and nu3(v[2]) >= -1) for v in vs)
check('E5 unit balls: D_{1/2} -> Z_3^3, D_{-1/2} -> Z_3 + Z_3 + 3^(-1) Z_3 (index 3)', ok5)

print('--- E6: the gauge times its image is |q|')
ok6 = all(logN(w, s) + logN(w, -s) == labs(q(w)) for w in vs for s in S_IN)
ok6 = ok6 and all(logD(w, s) + logD(w, -s) == labs(q(w)) for w in vs for s in S_IN)
check('E6 N_s(w) N_{-s}(w) = |q(w)|_3 on 3000 vectors for s = -1/2, ..., 1/2', ok6)
ok6b = True
for v, w in zip(vs[:1500], vs[1500:]):
    if ip(v, w) == 0:
        continue
    for s in S_IN:
        proj = labs(ip(v, w)) - labs(q(w)) + logN(w, s) - logN(v, s)      # log Pi_N(x, y) = log N(v_y)/N(v)
        pair = labs(ip(v, w)) - logN(v, s) - logN(w, -s)
        ok6b = ok6b and proj == pair and proj <= 0
check('E6b Pi_{N_s}(x, y) = |<v,w>| / (N_s(v) N_{-s}(w)) <= 1 on 1500 pairs', ok6b)

if MUTATE:
    print('--- mutations')
    mcheck('M1: "the polarity fixes D_{1/4}" is false',
           any(logD(v, F(1, 4)) != logD(v, F(-1, 4)) for v in vs))
    mcheck('M2: "(N2) holds for s = 3/4" is false', n2_violations(F(3, 4)) > 0)
    mcheck('M3: "N_s = D_s for s = 3/4" is false', any(logN(v, F(3, 4)) != logD(v, F(3, 4)) for v in vs))
    mcheck('M4: "the dual of D_s is D_s" is false for s = 1/2',
           any(logdual_closed(v, F(1, 2)) != logD(v, F(1, 2)) for v in vs))
    mcheck('M5: "D_s(w) D_{-s}(w) = |q(w)|" is false for s = 3/4',
           any(logD(w, F(3, 4)) + logD(w, F(-3, 4)) != labs(q(w)) for w in vs))

nf = sum(1 for _, ok in results if not ok)
print('%d checks, %d failed' % (len(results), nf))
if MUTATE:
    nm = sum(1 for _, d in mutations if not d)
    print('%d mutated checks, %d missed' % (len(mutations), nm))
    sys.exit(1 if (nf or nm) else 0)
sys.exit(1 if nf else 0)
