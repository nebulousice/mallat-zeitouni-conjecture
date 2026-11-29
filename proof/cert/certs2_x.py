"""CERT-S2, implementation 2 (independent; no sympy): exact rational arithmetic on rational parametrizations,
own Sturm sequences, and Arb jets for the derivative formula.
  sqrt(m) = c = (1-t^2)/(1+t^2), sqrt(1-m) = s = 2t/(1+t^2)  (rho_0 = arccos c; e^{i 2 rho_0} = (c + i s)^2 exactly)
  v = 1 - w^2 (sqrt(1-v) = w);  beta from e^{i beta} = (2w + i v)/(2 - v) (unit modulus is checked exactly).
Each rational identity is checked on a product grid larger than its degree in each parameter (exact proof).
Usage: python certs2_x.py
"""
import itertools, random
from fractions import Fraction as F
from flint import arb, ctx, fmpq

ctx.prec = 160
rng = random.Random(99)
res = []
def report(cid, ok, note=''):
    res.append((cid, bool(ok)))
    print(f'{cid:10s} {"PASS" if ok else "FAIL"}  {note}', flush=True)

def cm_sm(t):
    t = F(t); d = 1 + t*t; return (1 - t*t)/d, 2*t/d
T = [F(j, 3) for j in range(1, 14)]         # 13 values of t in (0, 13/3): c ranges over (-1, 1) rationals
Wv = [F(j, 13) for j in range(1, 14)]       # w in (0, 1]
ok_c2a = ok_cb = ok_unit = ok_r1 = ok_r2 = ok_pq = True
for t in T:
    c, s = cm_sm(t)
    m = c*c
    p, q = 2*m - 1, 2*c*s                     # claimed cos 2rho0, sin 2rho0
    z2 = (c*c - s*s, 2*c*s)                   # (c + i s)^2 exactly
    ok_pq &= (z2[0] == p and z2[1] == q)
    for w in Wv:
        v = 1 - w*w
        if v == 2: continue
        ca2 = m/(1 - v/2)
        ok_c2a &= (2*ca2 - 1 == (4*m - 2 + v)/(2 - v))
        cb, sb = 2*w/(2 - v), v/(2 - v)
        ok_unit &= (cb*cb + sb*sb == 1)
        ok_cb &= (1 - sb*sb == 4*(1 - v)/(2 - v)**2)
        cosdiff = z2[0]*cb + z2[1]*sb          # Re( e^{i2rho0} conj(e^{i beta}) )
        ok_r1 &= ((2 - v)*cosdiff == 2*p*w + q*v)
        ok_r2 &= ((4*m - 2 + v) - (2*p*w + q*v) == 2*p*(1 - w) + v*(1 - q))
report('S2-cos2a', ok_c2a, 'cos 2alpha = 2cos^2 alpha - 1 = (4m-2+v)/(2-v), exact on 13 x 13 grid')
report('S2-cosb2', ok_cb, 'cos^2 beta = 1 - sin^2 beta = 4(1-v)/(2-v)^2')
report('S2-cosb', ok_unit, '(2w/(2-v))^2 + (v/(2-v))^2 = 1 with w = sqrt(1-v), so cos beta = 2 sqrt(1-v)/(2-v) >= 0')
report('S2-p', ok_pq, 'cos 2rho0 = 2m-1 (exact complex square)')
report('S2-q', ok_pq, 'sin 2rho0 = 2 sqrt(m) sqrt(1-m)')
report('S2-red1', ok_r1, '(2-v) cos(2rho0 - beta) = 2p sqrt(1-v) + qv (exact complex product)')
report('S2-red2', ok_r2, 'final reduction to 2p(1 - sqrt(1-v)) + v(1-q)')
report('S2-act', all((1 - F(vv, 7)/2 > F(mm, 11)) == (F(vv, 7) < 2 - 2*F(mm, 11)) for vv in range(0, 15) for mm in range(1, 11)),
       '1 - v/2 > m <=> v < 2 - 2m (exact grid; linear)')
report('S2-q1', all(1 - (2*F(a, 50) - 1)**2 == 4*F(a, 50)*(1 - F(a, 50)) for a in range(0, 51)), '1 - p^2 = q^2: degree 2, 51 points')
# derivative facts
ok_inc = all((F(v2) / (2 - v2) - F(v1) / (2 - v1)) > 0 for v1, v2 in [(F(a, 20), F(a + 1, 20)) for a in range(0, 19)])
report('S2-sbinc', ok_inc and all((lambda vv: (2 - vv) - vv*(-1) == 2)(F(a, 10)) for a in range(0, 10)),
       "quotient rule numerator (2-v)+v = 2 (exact); strictly increasing on a grid")
report('S2-sbend', all((2 - 2*F(a, 40))/(2 - (2 - 2*F(a, 40))) == (1 - F(a, 40))/F(a, 40) for a in range(1, 40)), 'exact, 39 points (degree 1)')
def sturm(p_, lo, hi):
    def ev(qq, x):
        r = F(0)
        for c_ in qq: r = r*x + c_
        return r
    def der(qq): n = len(qq) - 1; return [c_*(n - i) for i, c_ in enumerate(qq[:-1])]
    def rem(a, b):
        a = a[:]
        while len(a) >= len(b) and any(a):
            f = a[0]/b[0]
            for i in range(len(b)): a[i] -= f*b[i]
            a.pop(0)
        while a and a[0] == 0: a.pop(0)
        return a
    seq = [p_, der(p_)]
    while True:
        r = rem(seq[-2], seq[-1])
        if not r: break
        seq.append([-c_ for c_ in r])
    def V(x):
        vals = [u for u in (ev(qq, x) for qq in seq) if u != 0]
        return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))
    return V(lo) - V(hi)
cub = [F(4), F(0), F(1), F(-1)]
n_roots = sturm(cub, F(1, 2), F(1))
val_half = 4*F(1, 8) + F(1, 2) - 1
report('S2-cubic', n_roots == 0 and val_half == 0 and (4 + 1 - 1) > 0,
       f'Sturm: {n_roots} roots of 4m^3+m-1 in (1/2, 1]; value 0 at m = 1/2, 4 at m = 1  =>  >= 0 on [1/2, 1]')
ok_sq = all((4*mm*(1 - mm) - ((1 - mm)/mm)**2)*mm*mm == (1 - mm)*(4*mm**3 + mm - 1) for mm in (F(a, 37) for a in range(1, 37)))
report('S2-sq', ok_sq, 'polynomial identity of degree 4, exact at 36 points')
report('S2-disc', sturm([F(2), F(1), F(1)], F(-10**6), F(10**6)) == 0 and 2*F(0)**2 + 0 + 1 > 0, 'Sturm: 2m^2+m+1 has no real root in (-1e6, 1e6]; positive at 0 (and the sum of |coefficients| bounds roots by 2)')
diffs = []
class J:
    def __init__(s, c0, c1=0, c2=0): s.c = (arb(c0), arb(c1), arb(c2))
    def comp(s, f0, f1, f2): a = s.c; return J(f0, f1*a[1], f1*a[2] + f2*a[1]*a[1]/2)
    def __rtruediv__(s, o):
        a = s.c; i0 = 1/a[0]; i1 = -a[1]*i0*i0; i2 = -(a[2]*i0 + a[1]*i1)*i0
        return J(o*i0, o*i1, o*i2)
for _ in range(30):
    m = arb(fmpq(rng.randint(5001, 9990), 10000))
    y0 = m*(1 + arb(fmpq(rng.randint(1, 3000), 1000)))
    jy = m/J(y0, 1)
    r = jy.c[0].sqrt(); jz = jy.comp(r, 1/(2*r), -1/(4*r*jy.c[0]))
    x = jz.c[0]; wv = (1 - x*x).sqrt(); jd = jz.comp(x.acos(), -1/wv, -x/(wv**3))
    zv = (m/y0).sqrt()
    diffs.append(2*jd.c[2] - (-zv**5*(3 - 2*zv*zv)/(4*m*m*(1 - zv*zv)**arb(fmpq(3, 2)))))
report('S2-dpp', all(d.contains(0) and d.rad() < arb('1e-25') for d in diffs), "delta'' by Arb jets at 30 random (m, y)")
nf = sum(1 for _, o in res if not o)
print(f'checks: {len(res)}, failed: {nf}')
print('RESULT: PASS' if nf == 0 else 'RESULT: FAIL')
