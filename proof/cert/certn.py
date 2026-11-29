"""mallat-zeitouni: certificate rows N2-N5 (requested in reviews/R1-response.md, "For the certifier").
Primary implementation: sympy (exact symbolic zero) for N2 and N4, python-flint Arb for N3, brute-force
enumeration with exact integers for N5. The cross-check is certn_x.py (no sympy, no flint).
Usage: python certn.py
"""
import itertools, random
from fractions import Fraction
import sympy as sp
from flint import arb, ctx

results = []
def report(cid, ok, note):
    results.append(ok)
    print(f'{cid:<12} {"PASS" if ok else "FAIL"}  {note}')

def is_zero(e):
    return sp.simplify(e) == 0

# ---------------------------------------------------------------------------------------------
# N2. LC-arc, formula (8.2): for real a, b, t with v = a^2 + b^2 > 0 and phi given by
# cos phi = a/sqrt v, sin phi = b/sqrt v:  a cos t + b sin t = sqrt v cos(t - phi);
# and (t1)_i^2 + (t2)_i^2 = 1 - n_i^2 for an orthonormal pair (t1, t2), n = t1 x t2.
# ---------------------------------------------------------------------------------------------
a, b, t, phi = sp.symbols('a b t phi', real=True)
v = sp.symbols('v', positive=True)
# (i) phi exists: (a/sqrt v)^2 + (b/sqrt v)^2 = 1 when v = a^2 + b^2
report('N2-phi', is_zero((a / sp.sqrt(a**2 + b**2))**2 + (b / sp.sqrt(a**2 + b**2))**2 - 1),
       '(a/sqrt v)^2 + (b/sqrt v)^2 = 1 for v = a^2 + b^2 > 0, so phi exists')
# (ii) the formula itself, with cos(t - phi) present and expanded by sympy
lhs = sp.sqrt(v) * sp.cos(phi) * sp.cos(t) + sp.sqrt(v) * sp.sin(phi) * sp.sin(t)   # a cos t + b sin t
rhs = sp.sqrt(v) * sp.cos(t - phi)
e_arc = sp.expand_trig(rhs) - lhs
assert rhs.has(sp.cos(t - phi))
report('N2-arc', sp.expand(e_arc) == 0 and is_zero(e_arc),
       'expand_trig(sqrt(v) cos(t - phi)) - (a cos t + b sin t) = 0 with a = sqrt(v) cos phi, b = sqrt(v) sin phi')
# (iii) frame identity, for every rotation (quaternion parametrization; S^3 -> SO(3) is onto, and every
# orthonormal pair is the first two columns of the rotation [t1, t2, t1 x t2])
q0, q1, q2, q3 = sp.symbols('q0 q1 q2 q3', real=True)
s = q0**2 + q1**2 + q2**2 + q3**2
R = sp.Matrix([
    [q0**2 + q1**2 - q2**2 - q3**2, 2*(q1*q2 - q0*q3), 2*(q1*q3 + q0*q2)],
    [2*(q1*q2 + q0*q3), q0**2 - q1**2 + q2**2 - q3**2, 2*(q2*q3 - q0*q1)],
    [2*(q1*q3 - q0*q2), 2*(q2*q3 + q0*q1), q0**2 - q1**2 - q2**2 + q3**2]]) / s
t1, t2 = R[:, 0], R[:, 1]
ok_on = all(is_zero(x) for x in [t1.dot(t1) - 1, t2.dot(t2) - 1, t1.dot(t2)])
n = t1.cross(t2)
ok_fr = all(is_zero(t1[i]**2 + t2[i]**2 - (1 - n[i]**2)) for i in range(3))
report('N2-frame', ok_on and ok_fr,
       '(t1)_i^2 + (t2)_i^2 = 1 - n_i^2, i = 1,2,3, n = t1 x t2, for the columns of the quaternion rotation (t1, t2 orthonormal checked)')
# (iv) the specialization used in Lemma 7 / Lemma 8: u_tau(t)_i = sqrt(v_i) cos(t - phi_i), v_i = 1 - n_i^2
ok_sp = True
for i in range(3):
    vi = 1 - n[i]**2
    # with a = (t1)_i, b = (t2)_i: a^2 + b^2 = v_i (N2-frame) and then N2-arc applies; check a^2 + b^2 - v_i = 0
    ok_sp &= is_zero(t1[i]**2 + t2[i]**2 - vi)
report('N2-spec', ok_sp, 'a = (t1)_i, b = (t2)_i gives v = a^2 + b^2 = v_i = 1 - n_i^2 in (8.2)')

# ---------------------------------------------------------------------------------------------
# N3. F(m) = 3 arccos sqrt(3m/2) - 2 arccos sqrt m;  F'(m) < 0 on [1/2, 1/2 + 2^-30]; F(1/2) = 0.
# ---------------------------------------------------------------------------------------------
m = sp.symbols('m', positive=True)
F = 3*sp.acos(sp.sqrt(sp.Rational(3, 2)*m)) - 2*sp.acos(sp.sqrt(m))
T1 = -3*sp.sqrt(sp.Rational(3, 2)) / (2*sp.sqrt(m)*sp.sqrt(1 - sp.Rational(3, 2)*m))   # stated first term of F'
T2 = 1/(sp.sqrt(m)*sp.sqrt(1 - m))                                                       # stated second term of F'
Fp_stated = T1 + T2
d1 = sp.diff(3*sp.acos(sp.sqrt(sp.Rational(3, 2)*m)), m)
d2 = sp.diff(-2*sp.acos(sp.sqrt(m)), m)
x = sp.symbols('x', positive=True)
# exact symbolic comparison on 0 < m < 2/3 (m = x^2 avoids branch questions); each term and the sum
ok_d = (sp.simplify((sp.diff(F, m) - Fp_stated).subs(m, x**2)) == 0
        and sp.simplify(d1/T1) == 1 and sp.simplify(d2/T2) == 1)
report('N3-deriv', ok_d, "sympy diff(F, m) equals the stated F'(m) on 0 < m < 2/3")
report('N3-F0', sp.simplify(F.subs(m, sp.Rational(1, 2))) == 0, 'F(1/2) = 3 pi/6 - 2 pi/4 = 0 (sympy exact)')
ctx.prec = 128
lo = arb(1) / 2
hi = lo + arb(2)**(-30)
mm_ = lo.union(hi)                       # a ball containing [1/2, 1/2 + 2^-30]
ok_cont = (mm_.lower() <= lo) and (mm_.upper() >= hi)
Fp_ball = -3*(arb(3)/2).sqrt() / (2*mm_.sqrt()*(1 - 3*mm_/2).sqrt()) + 1/(mm_.sqrt()*(1 - mm_).sqrt())
ok_neg = bool(Fp_ball < 0)
def Fp_arb(mb):
    return -3*(arb(3)/2).sqrt() / (2*mb.sqrt()*(1 - 3*mb/2).sqrt()) + 1/(mb.sqrt()*(1 - mb).sqrt())
ok_tie = True
for pt in [sp.Rational(1, 2), sp.Rational(3, 5)]:
    exact = sp.nsimplify(sp.simplify(Fp_stated.subs(m, pt)))
    val = sp.N(exact, 60)
    ok_tie &= bool(Fp_arb(arb(pt.p)/pt.q).contains(arb(str(val))) or abs(Fp_arb(arb(pt.p)/pt.q) - arb(str(val))) < arb(10)**-50)
ok_neg &= ok_tie
report('N3-arb', ok_cont and ok_neg and bool(1 - 3*mm_/2 > 0),
       f"Arb (128 bits): F'([1/2, 1/2 + 2^-30]) in {Fp_ball.str(12, radius=True)}, upper bound {float(Fp_ball.upper()):.6f} < 0")
# conclusion: F continuous on [1/2, 1/2+2^-30], differentiable inside with F' < 0, F(1/2) = 0 => F < 0 on (1/2, 1/2+2^-30]
report('N3-concl', ok_d and ok_neg, 'mean value theorem: F(m) = F(1/2) + F\'(xi)(m - 1/2) < 0 for m in (1/2, 1/2 + 2^-30]')

# ---------------------------------------------------------------------------------------------
# N4. Lemma 8(i) double-angle step: arccos(2y^2 - 1) = 2 arccos y for y in [0, 1];
# with y = sqrt(m/v): arccos(2m/v - 1) = 2 arccos sqrt(m/v), and h = 2 arccos sqrt(m/v) in (0, H] for m < v <= 1.
# ---------------------------------------------------------------------------------------------
y = sp.symbols('y', real=True)
report('N4-cos', sp.simplify(sp.expand_trig(sp.cos(2*sp.acos(y))) - (2*y**2 - 1)) == 0,
       'cos(2 arccos y) = 2 y^2 - 1 (sympy expand_trig)')
# range: arccos is continuous and strictly decreasing on [-1, 1] (derivative -1/sqrt(1-y^2) < 0), arccos 0 = pi/2,
# arccos 1 = 0, so 2 arccos y in [0, pi] for y in [0, 1]; cos is injective on [0, pi] with inverse arccos.
ok_r = (sp.acos(0) == sp.pi/2 and sp.acos(1) == 0 and sp.simplify(sp.diff(sp.acos(y), y) + 1/sp.sqrt(1 - y**2)) == 0)
ok_r &= sp.Interval(0, 1).is_subset(sp.Interval(-1, 1))
# 2y^2 - 1 in [-1, 1] for y in [0, 1]: 2y^2 - 1 + 1 = 2y^2 >= 0, 1 - (2y^2 - 1) = 2(1 - y^2) >= 0
ok_r &= sp.expand(2*y**2 - 1 + 1) == 2*y**2 and sp.expand(1 - (2*y**2 - 1)) == sp.expand(2*(1 - y**2))
report('N4-range', ok_r, 'arccos decreasing, arccos 0 = pi/2, arccos 1 = 0 => 2 arccos y in [0, pi]; 2y^2 - 1 in [-1, 1]')
report('N4-dbl', ok_r and results[-2], 'hence arccos(2y^2 - 1) = arccos(cos(2 arccos y)) = 2 arccos y for y in [0, 1]')
mv, vv = sp.symbols('m v', positive=True)
yy = sp.sqrt(mv/vv)
report('N4-lem8', sp.simplify(2*yy**2 - 1 - (2*mv/vv - 1)) == 0 and results[-1],
       'with y = sqrt(m/v) in [0, 1) (0 < m < v): 2y^2 - 1 = 2m/v - 1, so arccos(2m/v - 1) = 2 arccos sqrt(m/v) = h_l')
# h in (0, H]: for 1/2 < m < v <= 1, sqrt m <= sqrt(m/v) < 1 and arccos is decreasing, so 0 < h <= 2 arccos sqrt m = H.
ok_h = sp.simplify(mv/vv - mv - mv*(1 - vv)/vv) == 0      # m/v - m = m(1 - v)/v >= 0
report('N4-hH', ok_h and ok_r, 'm/v - m = m(1-v)/v >= 0 and m/v < 1, so 0 < h_l <= H = 2 arccos sqrt m')
c = sp.symbols('c', real=True)
report('N4-half', sp.simplify(sp.expand_trig(sp.cos(2*c)) - (2*sp.cos(c)**2 - 1)) == 0,
       'cos^2 x = (1 + cos 2x)/2, so cos^2(t - phi) >= m/v iff cos(2t - 2phi) >= 2m/v - 1')

# ---------------------------------------------------------------------------------------------
# N5. Prop. 1.1(i): chain minimum. Brute force over all chains (i_1..i_L), i_j != i_{j+1}.
# ---------------------------------------------------------------------------------------------
rng = random.Random(20261128)
def vectors(N):
    vs = []
    for _ in range(6):
        vs.append([Fraction(rng.randint(-1000, 1000), rng.randint(1, 100)) for _ in range(N)])
    vs.append([Fraction(0)] * N)                                           # all zero
    vs.append([Fraction(3, 2)] * N)                                        # all tied
    vs.append([Fraction(0)] + [Fraction(rng.randint(1, 50), 7) for _ in range(N - 1)])   # one zero
    vs.append([Fraction(0), Fraction(0)] + [Fraction(-5, 3)] * (N - 2))   # two zeros, rest tied
    vs.append([Fraction(2, 5), Fraction(-2, 5)] + [Fraction(rng.randint(1, 9), 3) for _ in range(N - 2)])  # tie of smallest by sign
    vs.append([Fraction(k - N // 2, 4) for k in range(N)])                 # symmetric, ties up to sign
    return vs

def chain_min_brute(sq, L):
    N = len(sq); best = None
    def rec(prev, depth, acc):
        nonlocal best
        if best is not None and acc >= best:
            return  # prune: all terms >= 0
        if depth == L:
            best = acc; return
        for i in range(N):
            if i != prev:
                rec(i, depth + 1, acc + sq[i])
    rec(-1, 0, 0)
    return best

def psi(sq, M):   # R1-subset functional: min over N-M pairwise distinct indices
    N = len(sq)
    return min(sum(sq[i] for i in S) for S in itertools.combinations(range(N), N - M))

ncase = 0; ok5a = ok5b = True
for N in range(2, 7):
    for xv in vectors(N):
        den = 1
        for q in xv: den = den * q.denominator // __import__('math').gcd(den, q.denominator)
        sq = [int(q * den)**2 for q in xv]            # exact integer squares, common positive scale den^2
        srt = sorted(sq)
        for L in range(1, 9):
            fb = chain_min_brute(sq, L)
            f_ceil = -(-L // 2) * srt[0] + (L // 2) * srt[1]
            f_psi = (L % 2) * psi(sq, N - 1) + (L // 2) * psi(sq, N - 2)
            ok5a &= fb == f_ceil; ok5b &= fb == f_psi; ncase += 1
report('N5-ceil', ok5a, f'chain min = ceil(L/2) x_(1)^2 + floor(L/2) x_(2)^2: {ncase} cases, N = 2..6, L = 1..8 (random rationals, ties, zeros)')
report('N5-psi', ok5b, f'chain min = (L mod 2) psi_(N-1) + floor(L/2) psi_(N-2), psi by subset enumeration: {ncase} cases')

print(f'checks: {len(results)}, failed: {results.count(False)}')
print('RESULT: PASS' if all(results) else 'RESULT: FAIL')
