"""pappus_identity_check.py -- the affine Pappus identity in the closing step of the proof of Lemma D.5.

In the affine geometry AG(A) over a ring A (points (x, y), lines [m, k] = {(x, y) : k = m x + y}), take
A_i = (a_i, k1 - mu a_i) on [mu, k1] and B_j = (b_j, k2 - nu b_j) on [nu, k2] (i, j = 1, 2, 3), and compute with the
formulas
    join of P, Q:  m = (y_Q - y_P)(x_P - x_Q)^-1,  k = m x_P + y_P;
    meet of [m, k], [m', k']:  x = (m - m')^-1 (k - k'),  y = k - m x;
C3 = A1B2 ^ A2B1, C2 = A1B3 ^ A3B1, C1 = A2B3 ^ A3B2, and the defect k - (m x + y) of C3 against the line C1 C2.

Part 1 (sympy, commuting variables): the defect is the zero rational function. So over every commutative ring A in
which the five kinds of denominators met above are units, the formulas compute the joins and meets and C3 lies on
C1 C2: evaluating the identity is a ring homomorphism from the localized polynomial ring to A.
Part 2 (control): over the rational quaternions the same formulas give a nonzero defect, so the identity uses
commutativity.

Usage: python3 -I -B pappus_identity_check.py
"""
import random
from fractions import Fraction as Fr

import sympy as sp

a1, a2, a3, b1, b2, b3, mu, nu, k1, k2 = sp.symbols("a1 a2 a3 b1 b2 b3 mu nu k1 k2")


def join(P, Q):
    m = (Q[1] - P[1]) / (P[0] - Q[0])
    return (m, m * P[0] + P[1])


def meet(L, M):
    x = (L[1] - M[1]) / (L[0] - M[0])
    return (x, L[1] - L[0] * x)


A = [(a, k1 - mu * a) for a in (a1, a2, a3)]
B = [(b, k2 - nu * b) for b in (b1, b2, b3)]
C3 = meet(join(A[0], B[1]), join(A[1], B[0]))
C2 = meet(join(A[0], B[2]), join(A[2], B[0]))
C1 = meet(join(A[1], B[2]), join(A[2], B[1]))
Lc = join(C1, C2)
defect = sp.cancel(sp.together(Lc[1] - (Lc[0] * C3[0] + C3[1])))
print("Part 1: defect over commuting variables =", defect)
assert defect == 0


class Q:
    """Rational quaternions."""

    def __init__(self, a, b=0, c=0, d=0):
        self.v = (Fr(a), Fr(b), Fr(c), Fr(d))

    def __add__(s, o): return Q(*(x + y for x, y in zip(s.v, o.v)))
    def __sub__(s, o): return Q(*(x - y for x, y in zip(s.v, o.v)))

    def __mul__(s, o):
        a, b, c, d = s.v
        e, f, g, h = o.v
        return Q(a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
                 a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)

    def inv(s):
        a, b, c, d = s.v
        n = a * a + b * b + c * c + d * d
        return Q(a / n, -b / n, -c / n, -d / n)

    def iszero(s): return not any(s.v)


def qjoin(P, R):
    m = (R[1] - P[1]) * (P[0] - R[0]).inv()
    return (m, m * P[0] + P[1])


def qmeet(L, M):
    x = (L[0] - M[0]).inv() * (L[1] - M[1])
    return (x, L[1] - L[0] * x)


random.seed(3)
rq = lambda: Q(*(random.randint(-5, 5) for _ in range(4)))
nonzero = 0
for _ in range(20):
    m1, m2, kk1, kk2 = rq(), rq(), rq(), rq()
    Aq = [(x, kk1 - m1 * x) for x in (rq(), rq(), rq())]
    Bq = [(x, kk2 - m2 * x) for x in (rq(), rq(), rq())]
    D3 = qmeet(qjoin(Aq[0], Bq[1]), qjoin(Aq[1], Bq[0]))
    D2 = qmeet(qjoin(Aq[0], Bq[2]), qjoin(Aq[2], Bq[0]))
    D1 = qmeet(qjoin(Aq[1], Bq[2]), qjoin(Aq[2], Bq[1]))
    L = qjoin(D1, D2)
    nonzero += not (L[1] - (L[0] * D3[0] + D3[1])).iszero()
print(f"Part 2: over the rational quaternions the defect is nonzero in {nonzero} of 20 random configurations")
assert nonzero > 0
print("identity verified")
