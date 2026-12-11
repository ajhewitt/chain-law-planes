"""Exact checks of identities used in Appendix C of the paper "Transition probabilities on
orthocomplemented projective planes" (chain_law_projective_planes.tex), on the plane of
H_3(A, diag(1, 2, 3)), A the rational complex numbers, quaternions or octonions, with
the model of moufang_polarity_check.py (imported, not modified) and the chart functions of
planes_charts_check.py (imported): Lemma C.2(b); Proposition C.9(a) and (c); Lemma C.8(c); the
identity of Lemma C.3 with h in place of g, read in the charts; steps (B1), (B2) and (B5) of the
proof of Theorem 6.
The identities must hold on these planes; the script does not test the proofs.
Run:  python3 -I -B planes_translations_check.py SEED TRIALS SUB
planes_translations_check_run.txt records seeds 5 and 77, 5 trials each, for C, H and O.
"""
import contextlib, importlib.util, io, os, pathlib, sys
from fractions import Fraction as Fr

HERE = pathlib.Path(os.path.abspath(__file__)).parent
seed = sys.argv[1] if len(sys.argv) > 1 else '5'
trials = int(sys.argv[2]) if len(sys.argv) > 2 else 3
sub = sys.argv[3] if len(sys.argv) > 3 else 'O'
# reuse the helpers of planes_charts_check.py without running its trials (TRIALS = 0)
spec = importlib.util.spec_from_file_location("ce", HERE / "planes_charts_check.py")
argv_saved = sys.argv
sys.argv = ['planes_charts_check.py', seed, '0', sub]
with contextlib.redirect_stdout(io.StringIO()):
    ce = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ce)
sys.argv = argv_saved

p, join, meet, comp, pt, foot, chart, ip, add, sub_, scal, meq, is_zero = (
    ce.p, ce.join, ce.meet, ce.comp, ce.pt, ce.foot, ce.chart, ce.ip, ce.add, ce.sub, ce.scal,
    ce.meq, ce.is_zero)
FAILS, COUNT = [], [0]


def check(cond, msg):
    COUNT[0] += 1
    if not cond:
        FAILS.append(msg)
        print("FAIL:", msg)


def partner(x, l):
    return meet(l, comp(x))


for trial in range(trials):
    c = pt()
    g, h = join(c, pt()), join(c, pt())
    a, b = partner(c, g), partner(c, h)
    K = p(a, b)
    phi = lambda x: foot(x, h)
    psi = lambda u: foot(u, g)
    x = foot(pt(), g)
    xs = partner(x, g)
    u = phi(x)
    us = partner(u, h)
    check(meq(us, meet(comp(x), h)), "Lemma C.2(b): partner of phi(x) on h is x^perp ^ h")
    check(meq(psi(us), xs), "Lemma C.2(b): psi((phi x)^h) = x^g")
    z, zu = chart(x, g, c), chart(u, h, c)
    check(ip(zu, zu) == K * ip(z, z), "Prop C.9(a)")
    check(meq(chart(us, h, c), scal(-1 / ip(zu, zu), zu)), "Lemma C.8(c) on h")
    check(meq(chart(xs, g, c), scal(-1 / ip(z, z), z)), "Lemma C.8(c) on g")
    u1, w1 = foot(pt(), h), foot(pt(), h)
    e = chart(psi(w1), g, c)
    zw = chart(phi(psi(w1)), h, c)
    check(ip(chart(psi(u1), g, c), e) == ip(chart(u1, h, c), zw), "Lemma C.3 with h for g, in charts")
    check(ip(chart(xs, g, c), e) == ip(chart(us, h, c), zw), "Lemma C.3 with h for g, in charts, at u = y^h")
    check(ip(chart(psi(u), g, c), e) == ip(zu, zw), "Lemma C.3 with h for g, in charts, at u = y")
    check(meq(chart(psi(u), g, c), scal(K, z)), "Prop C.9(c)")

    l = join(pt(), pt())
    y = pt()
    pxl, pyl = 1 - p(x, comp(l)), 1 - p(y, comp(l))
    check(pxl * p(foot(x, l), y) == pyl * p(foot(y, l), x), "(B1): Pi_l self-adjoint")
    m = join(comp(l), pt())
    f = meet(l, m)
    xm = foot(x, m)
    check((1 - p(x, comp(m))) * (1 - p(xm, comp(l))) * p(foot(xm, l), y) == p(x, f) * p(f, y),
          "(B2): Pi_l Pi_m = Pi_f")
    v = pt()
    P = join(v, pt())
    aP = partner(v, P)
    x1, x2 = foot(pt(), P), foot(pt(), P)
    xi = (p(x1, x2) - p(x1, v) * p(x2, v) - p(x1, aP) * p(x2, aP)) / (2 * p(x1, v) * p(x2, v))
    check(xi == ip(chart(x1, P, v), chart(x2, P, v)), "(B5): Xi and the chart")
    print(f"trial {trial}: done", flush=True)

print(f"subalgebra {sub}: {COUNT[0]} checks")
print("all checks passed" if not FAILS else f"{len(FAILS)} checks FAILED")
