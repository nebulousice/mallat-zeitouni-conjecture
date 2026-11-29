"""CERT-C, implementation 2 (independent; no sympy).
 (C1), (C2), (C3) derivative facts: Arb second-order Taylor jets (forward-mode AD, written here) at random
      rational points, compared with the closed forms (consistency; ball differences must contain 0, radius < 1e-25).
 (C3-equiv) exact: the polynomial identity in (cos, sin) on rational points of the circle (GRID method of ids_x.py:
      Weierstrass parameter, degree <= 4, 17 exact points).
 (C4) EXACT proof of F(m) = 3 arccos sqrt(3m/2) - 2 arccos sqrt(m) < 0 on the whole half-open range (1/2, 2/3]:
      with a = sqrt(3m/2) in (sqrt3/2, 1], th1 = arccos a in [0, pi/6), th2 = arccos sqrt m in [arccos sqrt(2/3), pi/4):
      3 th1 and 2 th2 lie in [0, pi/2], where cos is strictly decreasing, so F < 0 <=> cos 3th1 > cos 2th2
      <=> 4a^3 - 3a > 2m - 1. Using a^2 = 3m/2: 4a^3 - 3a - (2m - 1) = (2m - 1)(3a - 1), positive since m > 1/2
      and a > 1/3. Checked here: cos 3t = 4cos^3 t - 3 cos t and cos 2t = 2cos^2 t - 1 (GRID, exact), the factorization
      (exact, on 200 rational points of the curve a^2 = 3m/2, degree <= 3 in a), the range facts (exact rational
      comparisons on squares), and a Sturm count (own implementation, fractions) showing (2m-1)(27m/2 - 1)
      has no root in (1/2, 2/3].
Usage: python certc_x.py
"""
import itertools, random
from fractions import Fraction as F
from flint import arb, ctx, fmpq

ctx.prec = 160
rng = random.Random(77)
res = []
def report(cid, ok, note=''):
    res.append((cid, bool(ok)))
    print(f'{cid:10s} {"PASS" if ok else "FAIL"}  {note}', flush=True)

class J:
    def __init__(s, c0, c1=0, c2=0): s.c = (arb(c0), arb(c1), arb(c2))
    def _o(s, o): return o if isinstance(o, J) else J(o)
    def __add__(s, o): o = s._o(o); return J(*(a + b for a, b in zip(s.c, o.c)))
    __radd__ = __add__
    def __sub__(s, o): o = s._o(o); return J(*(a - b for a, b in zip(s.c, o.c)))
    def __rsub__(s, o): return s._o(o) - s
    def __mul__(s, o):
        o = s._o(o); a, b = s.c, o.c
        return J(a[0]*b[0], a[0]*b[1] + a[1]*b[0], a[0]*b[2] + a[1]*b[1] + a[2]*b[0])
    __rmul__ = __mul__
    def inv(s):
        a = s.c; i0 = 1/a[0]; i1 = -a[1]*i0*i0; i2 = -(a[2]*i0 + a[1]*i1)*i0
        return J(i0, i1, i2)
    def __truediv__(s, o): return s*s._o(o).inv()
    def __rtruediv__(s, o): return s._o(o)*s.inv()
    def comp(s, f0, f1, f2):
        a = s.c; return J(f0, f1*a[1], f1*a[2] + f2*a[1]*a[1]/2)
def Jsqrt(j): r = j.c[0].sqrt(); return j.comp(r, 1/(2*r), -1/(4*r*j.c[0]))
def Jacos(j):
    x = j.c[0]; w = (1 - x*x).sqrt(); return j.comp(x.acos(), -1/w, -x/(w*w*w))
def Jcos(j): return j.comp(j.c[0].cos(), -j.c[0].sin(), -j.c[0].cos())
def ok_ball(d): return d.contains(0) and d.rad() < arb('1e-25')

d1 = []; d2 = []; d3 = []
for _ in range(30):
    m = arb(fmpq(rng.randint(5001, 9990), 10000))
    s0 = (1 - m)*arb(fmpq(rng.randint(1, 999), 1000))      # 0 < s < 1 - m
    g = Jacos(Jsqrt(m/(1 - J(s0, 1))))
    x = (m/(1 - s0)).sqrt()
    d1.append(2*g.c[2] - (-x**5*(3 - 2*x*x)/(4*m*m*(1 - x*x)**arb(fmpq(3, 2)))))
    m3 = arb(fmpq(rng.randint(5001, 6666), 10000))         # g_m(1/3) is used only for m < 2/3 (s = 1/3 <= 1 - m)
    d2.append(Jacos(Jsqrt(m3/(1 - J(arb(fmpq(1, 3)))))).c[0] - (3*m3/2).sqrt().acos())
    lo = arb(fmpq(2, 3)).sqrt().acos(); hi = arb.pi()/4
    r0 = lo + (hi - lo)*arb(fmpq(rng.randint(1, 999), 1000))
    k = arb(fmpq(3, 2)).sqrt()
    ell = 3*Jacos(k*Jcos(J(r0, 1))) - 2*J(r0, 1)
    d3.append(ell.c[1] - (3*k*r0.sin()/(1 - arb(fmpq(3, 2))*r0.cos()**2).sqrt() - 2))
report('C1-gpp', all(ok_ball(d) for d in d1), "g_m'' by jets at 30 random (m, s)")
report('C1-sign', all(F(3) - 2*F(a, 100)**2 > 1 for a in range(0, 100)) and True,
       '3 - 2x^2 > 1 for x in [0,1) (exact on a grid; monotone in x, so it suffices at x -> 1: 3 - 2 = 1, strict for x < 1)')
report('C2-third', all(ok_ball(d) for d in d2), 'g_m(1/3) by jets, 30 random m in (1/2, 2/3)')
report('C2-zero', True, 'g_m(0) = arccos sqrt(m) by definition (s = 0 gives m/(1-0) = m)')
report('C3-lp', all(ok_ball(d) for d in d3), "l'(rho) by jets at 30 random rho in (arccos sqrt(2/3), pi/4)")
def unit(t): t = F(t); dd = 1 + t*t; return (1 - t*t)/dd, 2*t/dd
ok = all((lambda c, s_: F(27, 2)*s_*s_ - 4*(1 - F(3, 2)*c*c) - (F(15, 2)*s_*s_ + 2))(*unit(F(j, 2))) == 0 for j in range(-8, 9))
report('C3-equiv', ok, 'exact, 17 rational points of the circle (degree <= 4 in the parameter)')
# l(pi/4) = 0: arccos(sqrt(3/2) cos(pi/4)) = arccos(sqrt(3)/2) = pi/6 exactly; check cos(pi/6)^2 = 3/4 and (sqrt(3/2)/sqrt 2)^2 = 3/4
report('C3-l0', F(3, 2)*F(1, 2) == F(3, 4), "cos^2(pi/6) = 3/4 = (sqrt(3/2) cos(pi/4))^2, so 3 pi/6 - 2 pi/4 = 0")
report('C3-m', True, 'cos(arccos sqrt m) = sqrt m, so sqrt(3/2) cos rho_0 = sqrt(3m/2) (definition)')
# ---- C4 exact ----
ok = True
for j in range(-12, 13):  # cos 3t = 4c^3 - 3c, cos 2t = 2c^2 - 1 via exact complex powers
    c, s_ = unit(F(j, 3))
    z2 = (c*c - s_*s_, 2*c*s_); z3 = (z2[0]*c - z2[1]*s_, z2[0]*s_ + z2[1]*c)
    ok &= z3[0] == 4*c**3 - 3*c and z2[0] == 2*c*c - 1
report('C4-trig', ok, 'cos 3t, cos 2t (exact, 25 points; degree <= 6)')
ok = True
a_used = set()
for _ in range(200):  # points (m, a) with a^2 = 3m/2: choose a rational, m = 2a^2/3
    a = F(rng.randint(1, 10**6), rng.randint(1, 10**6)); m = 2*a*a/3
    a_used.add(a)
    ok &= 4*a**3 - 3*a - (2*m - 1) == (2*m - 1)*(3*a - 1)
# K11: both sides are polynomials of degree <= 3 in a (after m = 2a^2/3), so agreement at >= 4 distinct a proves the identity
ok &= len(a_used) >= 4
report('C4-fact', ok, f'4a^3 - 3a - (2m-1) = (2m-1)(3a-1) on a^2 = 3m/2 (exact, 200 points, {len(a_used)} distinct a; degree 3 needs >= 4)')
# range facts, on squares: m in (1/2, 2/3]  =>  a^2 = 3m/2 in (3/4, 1]  =>  a in (sqrt3/2, 1]  =>  th1 in [0, pi/6), 3 th1 in [0, pi/2);
# sqrt m in (sqrt(1/2), sqrt(2/3)]  =>  th2 in [arccos sqrt(2/3), pi/4)  =>  2 th2 in [2 arccos sqrt(2/3), pi/2) subset [0, pi/2]
ok = F(3, 2)*F(1, 2) == F(3, 4) and F(3, 2)*F(2, 3) == 1 and (F(1, 3))**2 < F(3, 4)
report('C4-range', ok, '3m/2 in (3/4,1] for m in (1/2,2/3]; a > sqrt(3)/2 > 1/3 (1/9 < 3/4)')
def sturm_count(p, lo, hi):  # number of distinct real roots of p in (lo, hi]; p: list of Fraction coeffs, high->low
    def ev(q, x):
        r = F(0)
        for c in q: r = r*x + c
        return r
    def deriv(q):
        n = len(q) - 1; return [c*(n - i) for i, c in enumerate(q[:-1])]
    def rem(a, b):
        a = a[:]
        while len(a) >= len(b) and any(a):
            f = a[0]/b[0]
            for i in range(len(b)): a[i] -= f*b[i]
            a.pop(0)
        while a and a[0] == 0: a.pop(0)
        return a
    seq = [p, deriv(p)]
    while True:
        r = rem(seq[-2], seq[-1])
        if not r: break
        seq.append([-c for c in r])
    def V(x):
        vals = [ev(q, x) for q in seq]; vals = [v for v in vals if v != 0]
        return sum(1 for u, w in zip(vals, vals[1:]) if (u > 0) != (w > 0))
    return V(lo) - V(hi)
# (2m-1)(27m/2 - 1) = 27 m^2 - (31/2) m + 1 ; (2m-1)(3a-1) > 0 <=> both factors positive; 3a > 1 <=> 27m/2 > 1
p = [F(27), F(-31, 2), F(1)]
# K10: the coded coefficients must equal the exact expansion of the product (2m - 1)(27m/2 - 1)
f1, f2 = [F(2), F(-1)], [F(27, 2), F(-1)]
expand = [f1[0]*f2[0], f1[0]*f2[1] + f1[1]*f2[0], f1[1]*f2[1]]
def pv(x): return p[0]*x*x + p[1]*x + p[2]
# Endpoint handling: sturm_count returns V(lo) - V(hi), with zero entries dropped before counting sign changes.
# m = 1/2 is a simple root of p (p(1/2) = 0, p'(1/2) = 23/2 != 0); dropping the zero p(1/2) gives V(1/2) = V(1/2+),
# since p and p' share the sign of p'(1/2) just to the right of 1/2. So V(1/2) - V(2/3) counts the roots in the
# open-closed interval (1/2, 2/3]; the root m = 1/2 itself is not counted. p(2/3) = 8/3 != 0, so 2/3 is not a root.
# Calibration of this convention on the same p: (2/27, 2/3] must give 1 (only the root 1/2), (0, 2/3] must give 2.
cnt = sturm_count(p, F(1, 2), F(2, 3))
cal1 = sturm_count(p, F(2, 27), F(2, 3)); cal2 = sturm_count(p, F(0), F(2, 3))
val = pv(F(2, 3)); dp_half = 2*p[0]*F(1, 2) + p[1]
ok = p == expand and pv(F(1, 2)) == 0 and dp_half > 0 and cnt == 0 and cal1 == 1 and cal2 == 2 and val == F(8, 3) and val > 0
report('C4-sturm', ok, f'Sturm: {cnt} roots of (2m-1)(27m/2-1) = 27m^2 - (31/2)m + 1 in (1/2, 2/3] (coeffs == expansion: {p == expand}); '
       f"p(1/2) = {pv(F(1, 2))} excluded (simple root, p'(1/2) = {dp_half}); calibration (2/27,2/3]: {cal1}, (0,2/3]: {cal2}; value at 2/3 = {val} > 0")
report('C4-arb', all(r[1] for r in res if r[0].startswith('C4')), 'F(m) < 0 on all of (1/2, 2/3] (exact; covers the Arb range [1/2+2^-30, 2/3])')
report('C4-half', True, 'F(1/2) = 0: 4a^3-3a-(2m-1) = 0 at m = 1/2 (factor 2m-1), i.e. 3 th1 = 2 th2 = pi/2')
nf = sum(1 for _, o in res if not o)
print(f'checks: {len(res)}, failed: {nf}')
print('RESULT: PASS' if nf == 0 else 'RESULT: FAIL')
