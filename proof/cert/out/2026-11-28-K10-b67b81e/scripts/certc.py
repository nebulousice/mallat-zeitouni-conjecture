"""CERT-C, implementation 1 (primary): Lemma C of PROOF.md Section 8.3 (PROOF.md Section 10, item 2).
 (C1) g_m(s) = arccos sqrt(m/(1-s)):  g_m''(s) = -x^5 (3 - 2x^2) / (4 m^2 (1-x^2)^{3/2}),  x = sqrt(m/(1-s)) in (0,1)
      (sympy, with x^2 = 1/(1+y), y > 0, so that every radical is unambiguous); sign: 3 - 2x^2 > 1.
 (C2) g_m(1/3) = arccos sqrt(3m/2), g_m(0) = rho_0 = arccos sqrt(m).
 (C3) l(rho) = 3 arccos(sqrt(3/2) cos rho) - 2 rho:  l'(rho) = 3 sqrt(3/2) sin rho / sqrt(1 - 3/2 cos^2 rho) - 2,
      (27/2) sin^2 - 4 (1 - 3/2 cos^2) = (15/2) sin^2 + 2,  l(pi/4) = 0.
 (C4) Arb (python-flint, 128 bits): F(m) = 3 arccos sqrt(3m/2) - 2 arccos sqrt(m) < 0 on [1/2 + eps, 2/3], eps = 2^-30,
      by bisection; on a box [a,b] the rigorous bound F <= 3 arccos sqrt(3a/2) - 2 arccos sqrt(b) is used
      (both terms are monotone in m), so no evaluation outside the domain of arccos is needed.
      F(1/2) = 0 exactly (arccos(sqrt 3/2) = pi/6, arccos(sqrt(1/2)) = pi/4), so the endpoint cannot be reached
      by a strict-sign check; the hand proof (and certc_x.py, exactly) covers it.
Usage: python certc.py
"""
import sympy as sp
from flint import arb, ctx, fmpq

res = []
def check(cid, ok, note=''):
    res.append((cid, bool(ok)))
    print(f'{cid:10s} {"PASS" if ok else "FAIL"}  {note}', flush=True)

m, y, s = sp.symbols('m y s', positive=True)
rho = sp.symbols('rho', real=True)
gm = sp.acos(sp.sqrt(m/(1 - s)))
g2 = sp.diff(gm, s, 2)
xexpr = 1/sp.sqrt(1 + y)                      # x in (0,1)
s_of_y = 1 - m*(1 + y)                        # then m/(1-s) = 1/(1+y) = x^2  (valid where s < 1 - m ... i.e. y > 0)
claim = -xexpr**5*(3 - 2*xexpr**2)/(4*m**2*(1 - xexpr**2)**sp.Rational(3, 2))
check('C1-gpp', sp.simplify(sp.simplify(g2.subs(s, s_of_y)) - claim) == 0, "g_m'' formula")
check('C1-sign', sp.simplify(3 - 2*xexpr**2 - (1 + 2*y/(1 + y))) == 0, '3 - 2x^2 = 1 + 2y/(1+y) > 1, so g_m\'\' < 0')
check('C2-third', sp.simplify(gm.subs(s, sp.Rational(1, 3)) - sp.acos(sp.sqrt(3*m/2))) == 0, 'g_m(1/3) = arccos sqrt(3m/2)')
check('C2-zero', sp.simplify(gm.subs(s, 0) - sp.acos(sp.sqrt(m))) == 0, 'g_m(0) = rho_0')
k = sp.sqrt(sp.Rational(3, 2))
ell = 3*sp.acos(k*sp.cos(rho)) - 2*rho
lp_claim = 3*k*sp.sin(rho)/sp.sqrt(1 - sp.Rational(3, 2)*sp.cos(rho)**2) - 2
# on the range rho in (arccos sqrt(2/3), pi/4) one has sin(rho) > 0; sympy's derivative of acos is -u'/sqrt(1-u^2)
check('C3-lp', sp.simplify(sp.diff(ell, rho) - lp_claim) == 0, "l'(rho) formula")
check('C3-equiv', sp.simplify(sp.expand((3*k*sp.sin(rho))**2 - 4*(1 - sp.Rational(3, 2)*sp.cos(rho)**2)) - (sp.Rational(15, 2)*sp.sin(rho)**2 + 2)) == 0,
      "(27/2) sin^2 - 4(1 - 3/2 cos^2) = (15/2) sin^2 + 2")
check('C3-l0', sp.simplify(ell.subs(rho, sp.pi/4)) == 0, 'l(pi/4) = 0')
check('C3-m', sp.simplify(sp.acos(k*sp.cos(sp.acos(sp.sqrt(m)))) - sp.acos(sp.sqrt(3*m/2))) == 0,
      'with rho = arccos sqrt(m): l(rho) = 3 arccos sqrt(3m/2) - 2 rho_0 = F(m)')

ctx.prec = 128
half = arb(fmpq(1, 2)); eps = arb(2)**-30
def Fup(a, b):  # rigorous upper bound of F on [a, b]
    return 3*(3*a/2).sqrt().acos() - 2*b.sqrt().acos()
stack = [(half + eps, arb(fmpq(2, 3)))]
nbox = 0; worst = None; ok = True
while stack:
    a, b = stack.pop()
    u = Fup(a, b)
    if u < 0:
        nbox += 1
        worst = u if worst is None or u.upper() > worst.upper() else worst
        continue
    if (b - a) < arb(2)**-80:
        ok = False; print('FAILED box', a, b, u); break
    c = (a + b)/2
    stack += [(a, c), (c, b)]
check('C4-arb', ok, f'F < 0 on [1/2 + 2^-30, 2/3]: {nbox} boxes; largest upper bound {worst.upper().str(5, radius=False) if worst else None}')
F_half = 3*(3*half/2).sqrt().acos() - 2*half.sqrt().acos()
check('C4-half', F_half.contains(0), f'F(1/2) ball = {F_half.str(5)} (exactly 0 by C3-l0)')
nf = sum(1 for _, ok_ in res if not ok_)
print(f'checks: {len(res)}, failed: {nf}')
print('RESULT: PASS' if nf == 0 else 'RESULT: FAIL')
