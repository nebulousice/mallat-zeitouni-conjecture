"""CERT-S2, implementation 1 (primary, sympy): Proposition E of PROOF.md Section 8.4, steps (1)-(4) of the proof
of (S2) (PROOF.md Section 10, item 3), plus the auxiliary facts the proof uses.
Parametrization making every radical unambiguous: m = 1/(1+e^2)... is not needed; we use
  sqrt(m) = cm with cm in (0,1),  rho_0 = arccos cm,  v = 1 - w^2 with w in (0,1] (so sqrt(1-v) = w).
Usage: python certs2.py
"""
import sympy as sp

res = []
def check(cid, expr_zero, note=''):
    ok = sp.simplify(expr_zero) == 0
    res.append((cid, ok))
    print(f'{cid:10s} {"PASS" if ok else "FAIL"}  {note}', flush=True)

m, v, w, cm, z, y = sp.symbols('m v w c_m z y', positive=True)
# (1) delta(y) = arccos sqrt(m/y): delta'' = -z^5(3-2z^2)/(4m^2(1-z^2)^{3/2}), z = sqrt(m/y) in (0,1); y = m(1+e) with e > 0
e = sp.symbols('e', positive=True)
dl = sp.acos(sp.sqrt(m/y))
d2 = sp.diff(dl, y, 2).subs(y, m*(1 + e))
zz = 1/sp.sqrt(1 + e)
check('S2-dpp', sp.simplify(d2 - (-zz**5*(3 - 2*zz**2)/(4*m**2*(1 - zz**2)**sp.Rational(3, 2)))), "delta'' formula (concavity in step (1))")
check('S2-act', sp.simplify((1 - v/2 > m) - (v < 2 - 2*m)) if False else (1 - v/2 - m) - (2 - 2*m - v)/2, '1 - v/2 > m  <=>  v < 2 - 2m')
# (4) cos 2alpha with cos^2 alpha = m/(1 - v/2)
ca2 = m/(1 - v/2)
check('S2-cos2a', 2*ca2 - 1 - (4*m - 2 + v)/(2 - v), 'cos 2alpha = (4m-2+v)/(2-v)')
# sin beta = v/(2-v); cos beta = 2 sqrt(1-v)/(2-v): with v = 1 - w^2
sb = v/(2 - v)
check('S2-cosb2', 1 - sb**2 - 4*(1 - v)/(2 - v)**2, 'cos^2 beta = 4(1-v)/(2-v)^2  (beta in [0, pi/2], so cos beta = 2 sqrt(1-v)/(2-v))')
cb = (2*w/(2 - v)).subs(v, 1 - w**2)
check('S2-cosb', cb - (2*sp.sqrt(1 - v)/(2 - v)).subs(v, 1 - w**2), 'with v = 1 - w^2, w > 0')
# p = cos 2rho0 = 2m - 1, q = sin 2rho0 = 2 sqrt(m(1-m)), rho0 = arccos sqrt m (0 < cm < 1)
r0 = sp.acos(cm)
check('S2-p', sp.expand_trig(sp.cos(2*r0)) - (2*cm**2 - 1), 'p = cos 2rho_0 = 2m - 1')
check('S2-q', sp.expand_trig(sp.sin(2*r0)) - 2*cm*sp.sqrt(1 - cm**2), 'q = sin 2rho_0 = 2 sqrt(m(1-m))')
# (2-v) cos(2rho0 - beta) = 2 p sqrt(1-v) + q v
p = 2*m - 1; q = 2*sp.sqrt(m*(1 - m))
cosdiff = p*(2*sp.sqrt(1 - v)/(2 - v)) + q*sb       # cos(A - B) = cos A cos B + sin A sin B
check('S2-red1', sp.expand((2 - v)*cosdiff) - (2*p*sp.sqrt(1 - v) + q*v), '(2-v) cos(2rho_0 - beta) = 2p sqrt(1-v) + qv')
check('S2-red2', (4*m - 2 + v) - (2*p*sp.sqrt(1 - v) + q*v) - (2*p*(1 - sp.sqrt(1 - v)) + v*(1 - q)),
      '(4m-2+v) - [2p sqrt(1-v) + qv] = 2p(1 - sqrt(1-v)) + v(1-q)')
check('S2-q1', 1 - (2*m - 1)**2 - 4*m*(1 - m), '1 - q^2 = (2m-1)^2 >= 0, so q <= 1')
# (3): v/(2-v) increasing, equals (1-m)/m at v = 2-2m; (1-m)/m <= 2 sqrt(m(1-m)) <=> 1 - m <= 4m^3 <=> (2m-1)(2m^2+m+1) >= 0
check('S2-sbinc', sp.diff(v/(2 - v), v) - 2/(2 - v)**2, 'd/dv [v/(2-v)] = 2/(2-v)^2 > 0')
check('S2-sbend', (v/(2 - v)).subs(v, 2 - 2*m) - (1 - m)/m, 'sin beta at v = 2-2m equals (1-m)/m')
check('S2-cubic', sp.expand(4*m**3 + m - 1 - (2*m - 1)*(2*m**2 + m + 1)), '4m^3 + m - 1 = (2m-1)(2m^2+m+1)')
check('S2-sq', sp.expand((4*m*(1 - m) - ((1 - m)/m)**2)*m**2 - (1 - m)*(4*m**3 - (1 - m))), '[4m(1-m) - ((1-m)/m)^2] m^2 = (1-m)(4m^3+m-1)')
disc = sp.discriminant(2*m**2 + m + 1, m)
check('S2-disc', disc + 7, 'discriminant of 2m^2+m+1 is -7 < 0 (leading coefficient 2 > 0), so 2m^2+m+1 > 0')
nf = sum(1 for _, o in res if not o)
print(f'checks: {len(res)}, failed: {nf}')
print('RESULT: PASS' if nf == 0 else 'RESULT: FAIL')
