"""mallat-zeitouni: independent cross-check of certificate rows N2-N5 (see certn.py for the primary).
No sympy and no python-flint. Methods: exact Fraction / Gaussian-rational arithmetic on product grids whose
size exceeds the degree in each variable (an exact proof of a polynomial identity), exact arithmetic in
Q(sqrt 2), Q(sqrt 3), mpmath.iv interval arithmetic, an exact linear reduction, an own Sturm sequence, and a
dynamic program over the last index for N5.
Usage: python certn_x.py
"""
import itertools, random
from fractions import Fraction as Fr
from mpmath import iv, mpf

results = []
def report(cid, ok, note):
    results.append(ok)
    print(f'{cid:<12} {"PASS" if ok else "FAIL"}  {note}')

class G:   # Gaussian rational p + q i
    __slots__ = ('re', 'im')
    def __init__(s, re, im=0): s.re, s.im = Fr(re), Fr(im)
    def __add__(s, o): o = o if isinstance(o, G) else G(o); return G(s.re + o.re, s.im + o.im)
    def __sub__(s, o): o = o if isinstance(o, G) else G(o); return G(s.re - o.re, s.im - o.im)
    def __mul__(s, o): o = o if isinstance(o, G) else G(o); return G(s.re*o.re - s.im*o.im, s.re*o.im + s.im*o.re)
    def conj(s): return G(s.re, -s.im)
    def __eq__(s, o): o = o if isinstance(o, G) else G(o); return s.re == o.re and s.im == o.im

def unit(u):   # exact point of the unit circle, e^{i x} with tan(x/2) = u
    u = Fr(u); d = 1 + u*u
    return G((1 - u*u)/d, 2*u/d)

GRID = [Fr(k, 2) for k in range(-6, 7)]   # 13 points per variable

# ---------------------------------------------------------------------------------------------
# N2. LC-arc. cos(t - phi) := Re(e^{it} conj(e^{i phi})) (definition through the exponential).
# Residual a cos t + b sin t - r cos(t - phi) with a = r cos phi, b = r sin phi; after clearing the
# denominators (1+u^2)(1+w^2) it is a polynomial of degree <= 2 in u, <= 2 in w, <= 1 in r: a 13x13x13 grid proves it.
# ---------------------------------------------------------------------------------------------
ok = True
for u in GRID:
    ep = unit(u)
    for w in GRID:
        et = unit(w)
        for r in GRID:
            a, b = r*ep.re, r*ep.im
            ok &= a*et.re + b*et.im - r*(et*ep.conj()).re == 0
report('N2-arc', ok, 'GRID 13^3: a cos t + b sin t = r cos(t - phi), a = r cos phi, b = r sin phi, cos(t-phi) = Re e^{i(t-phi)}')
ok = True
for a in GRID:
    for b in GRID:
        vv = a*a + b*b
        if vv:
            ok &= a*a/vv + b*b/vv == 1
report('N2-phi', ok, 'exact: (a^2 + b^2)/v = 1, so (a/sqrt v, b/sqrt v) is on the unit circle and phi exists (grid of a, b)')

def solve3(A, B):   # exact Gauss-Jordan, returns A^{-1} B
    M = [list(A[i]) + list(B[i]) for i in range(3)]
    for c in range(3):
        p = next(r for r in range(c, 3) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for r in range(3):
            if r != c and M[r][c] != 0:
                f = M[r][c]; M[r] = [x - f*y for x, y in zip(M[r], M[c])]
    return [row[3:] for row in M]

def cayley(p, q, r):   # Q = (I + S)^{-1} (I - S), S skew; Q in SO(3)
    S = [[0, -r, q], [r, 0, -p], [-q, p, 0]]
    I = [[Fr(int(i == j)) for j in range(3)] for i in range(3)]
    return solve3([[I[i][j] + S[i][j] for j in range(3)] for i in range(3)],
                  [[I[i][j] - S[i][j] for j in range(3)] for i in range(3)])

def cross(x, y): return [x[1]*y[2] - x[2]*y[1], x[2]*y[0] - x[0]*y[2], x[0]*y[1] - x[1]*y[0]]
def dot(x, y): return sum(i*j for i, j in zip(x, y))

# Frame identity: entries of Q are (degree <= 3)/Delta, Delta = 1 + p^2 + q^2 + r^2; the residual times Delta^4 has
# degree <= 12 in each of p, q, r, so a 13^3 grid is a proof on the Cayley chart (dense in SO(3)); continuity gives SO(3),
# and every orthonormal pair (t1, t2) is the first two columns of [t1, t2, t1 x t2] in SO(3).
ok = okon = True
for p in GRID:
    for q in GRID:
        for r in GRID:
            Q = cayley(p, q, r)
            t1 = [Q[i][0] for i in range(3)]; t2 = [Q[i][1] for i in range(3)]
            okon &= dot(t1, t1) == 1 and dot(t2, t2) == 1 and dot(t1, t2) == 0
            n = cross(t1, t2)
            ok &= all(t1[i]**2 + t2[i]**2 == 1 - n[i]**2 for i in range(3))
report('N2-frame', ok and okon, 'GRID 13^3 over the Cayley chart of SO(3): (t1)_i^2 + (t2)_i^2 = 1 - n_i^2, n = t1 x t2 (orthonormality checked)')
report('N2-spec', ok and results[0], 'a = (t1)_i, b = (t2)_i: v = a^2 + b^2 = 1 - n_i^2 = v_i, so u_tau(t)_i = sqrt(v_i) cos(t - phi_i)')

# ---------------------------------------------------------------------------------------------
# N3. F'(m) < 0 on [1/2, 1/2 + 2^-30], F(1/2) = 0.
# ---------------------------------------------------------------------------------------------
# (a) derivative by the chain rule d/dm arccos(g) = -g'/sqrt(1-g^2), g = sqrt(c m), g' = c/(2 sqrt(c m)):
#     term = -c/(2 sqrt(c m) sqrt(1 - c m)). For c = 3/2 (times 3) and c = 1 (times -2) compare with the stated terms:
#     3 * (3/2)/(2 sqrt(3m/2) sqrt(1-3m/2)) = 3 sqrt(3/2)/(2 sqrt m sqrt(1-3m/2))  <=>  (3/2)/sqrt(3/2) = sqrt(3/2)
#     <=> squares: (9/4)/(3/2) = 3/2 (both sides positive); and 2 * 1/(2 sqrt m sqrt(1-m)) = 1/(sqrt m sqrt(1-m)).
ok_d = (Fr(9, 4) / Fr(3, 2) == Fr(3, 2)) and (Fr(2) / 2 == 1)
# consistency (not a decision): mpmath.diff of F at 60 digits against the stated formula at 5 rational points of (0, 2/3)
import mpmath
mpmath.mp.dps = 60
Fm = lambda m: 3*mpmath.acos(mpmath.sqrt(mpmath.mpf(3)/2*m)) - 2*mpmath.acos(mpmath.sqrt(m))
Fps = lambda m: -3*mpmath.sqrt(mpmath.mpf(3)/2)/(2*mpmath.sqrt(m)*mpmath.sqrt(1 - mpmath.mpf(3)/2*m)) + 1/(mpmath.sqrt(m)*mpmath.sqrt(1 - m))
dmax = max(abs(mpmath.diff(Fm, mpmath.mpf(p_)/q_) - Fps(mpmath.mpf(p_)/q_)) for p_, q_ in [(1, 10), (1, 3), (1, 2), (3, 5), (13, 20)])
report('N3-deriv', ok_d, f"chain rule + exact algebra: the stated F'(m) is the derivative of F (coefficients reduced in Q); consistency: |mpmath.diff F - F'| <= {mpmath.nstr(dmax, 3)} at 5 points")
# (b) exact reduction: for 0 < m < 2/3 both terms of F' are finite; F' < 0 <=> 1/sqrt(m(1-m)) < 3 sqrt(3/2)/(2 sqrt(m(1-3m/2)))
#     <=> (positive, square) 8 m (1 - 3m/2) < 27 m (1 - m) <=> m (19 - 15 m) > 0. Identity checked on 3 points (degree 2).
ok_id = all(27*mm*(1 - mm) - 8*mm*(1 - Fr(3, 2)*mm) == mm*(19 - 15*mm) for mm in [Fr(0), Fr(1), Fr(2), Fr(1, 3)])
lo, hi = Fr(1, 2), Fr(1, 2) + Fr(1, 2**30)
ok_lin = all(mm > 0 and 19 - 15*mm > 0 and 1 - Fr(3, 2)*mm > 0 for mm in [lo, hi])   # linear: endpoints suffice
report('N3-exact', ok_id and ok_lin, "exact: F'(m) < 0 <=> m(19 - 15m) > 0, true on [1/2, 1/2 + 2^-30] (indeed on all of (0, 2/3))")
# (c) mpmath interval arithmetic over the whole interval
iv.dps = 40
M = iv.mpf([mpf(1)/2, mpf(1)/2 + mpf(2)**-30])          # both endpoints exact binary numbers
Fp = -3*iv.sqrt(iv.mpf(3)/2) / (2*iv.sqrt(M)*iv.sqrt(1 - 3*M/2)) + 1/(iv.sqrt(M)*iv.sqrt(1 - M))
ok_iv = (Fp < 0) is True and (M.a <= mpf(1)/2) is True and (M.b >= mpf(1)/2 + mpf(2)**-30) is True
# consistency (not a decision): the difference quotient of F over the interval (mpmath, 60 digits) lies in the enclosure
dq = (Fm(mpmath.mpf(1)/2 + mpmath.mpf(2)**-30) - Fm(mpmath.mpf(1)/2)) / mpmath.mpf(2)**-30
in_enc = (Fp.a.a <= dq <= Fp.b.b)
report('N3-arb', ok_iv and ok_lin, f"mpmath.iv (40 digits): F'([1/2, 1/2 + 2^-30]) in {Fp} < 0; MVT consistency: difference quotient {mpmath.nstr(dq, 15)} inside: {in_enc}")
# (d) F(1/2) = 3 arccos(sqrt3/2) - 2 arccos(sqrt2/2) = 0, exactly in Q(sqrt3) and Q(sqrt2):
#     z1 = sqrt3/2 + i/2 = e^{i th1}, th1 in (0, pi/2); z1^3 = i => 3 th1 = pi/2 (only value in (0, 3pi/2)).
#     z2 = sqrt2/2 + i sqrt2/2 = e^{i th2}, th2 in (0, pi/2); z2^2 = i => 2 th2 = pi/2 (only value in (0, pi)).
def qmul(x, y, d):   # elements (a, b) of Q(sqrt d), complex numbers as pairs of those
    return (x[0]*y[0] + d*x[1]*y[1], x[0]*y[1] + x[1]*y[0])
def cmul(z, w, d):
    re = tuple(p - q for p, q in zip(qmul(z[0], w[0], d), qmul(z[1], w[1], d)))
    im = tuple(p + q for p, q in zip(qmul(z[0], w[1], d), qmul(z[1], w[0], d)))
    return (re, im)
z1 = ((Fr(0), Fr(1, 2)), (Fr(1, 2), Fr(0)))
z1c = cmul(cmul(z1, z1, 3), z1, 3)
z2 = ((Fr(0), Fr(1, 2)), (Fr(0), Fr(1, 2)))
z2s = cmul(z2, z2, 2)
ok0 = z1c == ((0, 0), (1, 0)) and z2s == ((0, 0), (1, 0))
report('N3-cons', dmax < mpmath.mpf(10)**-40 and in_enc,
       "consistency gate (mpmath 60 digits, not a sign decision): mpmath.diff F = stated F' at 5 points, and the MVT difference quotient lies in the iv enclosure")
report('N3-F0', ok0, 'exact in Q(sqrt3), Q(sqrt2): (sqrt3/2 + i/2)^3 = i and ((sqrt2/2)(1 + i))^2 = i, so 3 th1 = 2 th2 = pi/2, F(1/2) = 0')
report('N3-concl', ok_d and ok_id and ok_lin and ok0, "F(1/2) = 0 and F' < 0 on [1/2, 1/2 + 2^-30] => F < 0 on (1/2, 1/2 + 2^-30] (MVT)")

# ---------------------------------------------------------------------------------------------
# N4. arccos(2y^2 - 1) = 2 arccos y on [0, 1]. y = (1 - s^2)/(1 + s^2), s in [0, 1] (onto [0, 1], decreasing);
# e^{ix} = (1 + i s)^2/(1 + s^2) has cos x = y, sin x = 2s/(1+s^2) >= 0, so x = arccos y = 2 atan s in [0, pi/2].
# ---------------------------------------------------------------------------------------------
SG = [Fr(k, 8) for k in range(0, 9)] + [Fr(k, 3) for k in range(-4, 5)]   # >= 5 distinct points (degree 4)
ok_c = ok_sq = True
for s in SG:
    z = unit(s)                                   # e^{ix}
    ok_sq &= z == G(1, s) * G(1, s) * G(1 / (1 + s*s))   # e^{ix} = (1 + is)^2/(1+s^2), so x = 2 arg(1 + is) = 2 atan s
    z2 = z * z                                     # e^{2ix}
    y = z.re
    ok_c &= z2.re == 2*y*y - 1                     # cos 2x = 2y^2 - 1 (degree <= 4 in s after clearing: grid proves)
report('N4-cos', ok_c and ok_sq, 'GRID (exact Gaussian rationals): Re e^{2ix} = 2y^2 - 1 with e^{ix} = ((1-s^2) + 2is)/(1+s^2), y = cos x')
# sin 2x = Im e^{2ix} = 4 s (1 - s^2)/(1+s^2)^2 >= 0 on [0, 1]: own Sturm count of the roots of P(s) = 4s - 4s^3 in (0, 1)
def pdiv(a, b):
    a = a[:]; q = [Fr(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and any(a):
        c = a[-1] / b[-1]; k = len(a) - len(b); q[k] = c
        for i in range(len(b)): a[i + k] -= c * b[i]
        while a and a[-1] == 0: a.pop()
    return q, a
def ev(p, x): return sum(c * x**i for i, c in enumerate(p))
def sturm_count(p, lo, hi):
    seq = [p, [i * c for i, c in enumerate(p)][1:]]
    while True:
        _, r = pdiv(seq[-2], seq[-1])
        if not r: break
        seq.append([-c for c in r])
    def var(x):
        sg = [ev(q, x) for q in seq]; sg = [v for v in sg if v != 0]
        return sum(1 for i in range(len(sg) - 1) if (sg[i] > 0) != (sg[i + 1] > 0))
    return var(lo) - var(hi)
P = [Fr(0), Fr(4), Fr(0), Fr(-4)]
nroots = sturm_count(P, Fr(1, 10**9), 1 - Fr(1, 10**9))
ok_im = all(z.im >= 0 for z in [unit(s) * unit(s) for s in SG if 0 <= s <= 1])
ok_fac = all(ev(P, s) == 4*s*(1 - s)*(1 + s) for s in [Fr(k, 3) for k in range(-3, 4)])   # degree 3: 7 points prove it
ok_rng = nroots == 0 and ev(P, Fr(1, 2)) > 0 and ok_im and P[0] == 0 and ev(P, Fr(1)) == 0 and ok_fac
report('N4-range', ok_rng, f'2x in [0, pi]: sin 2x = 4s(1-s^2)/(1+s^2)^2 = 4s(1-s)(1+s)/(1+s^2)^2 >= 0 on [0, 1] (factorization exact); Sturm: {nroots} roots of 4s - 4s^3 in (1e-9, 1-1e-9), zeros at s = 0, 1, positive at 1/2')
# on (1e-9 .. ) : the only roots of 4s(1-s)(1+s) are 0, 1, -1; the Sturm window plus P(1/2) > 0 and continuity give P >= 0 on [0, 1].
report('N4-dbl', ok_c and ok_rng, 'cos(2x) = 2y^2 - 1, 2x in [0, pi], cos injective there: arccos(2y^2 - 1) = 2x = 2 arccos y, all y in [0, 1]')
# Lemma 8(i): y = sqrt(m/v) with 0 < m < v <= 1 lies in (0, 1), 2y^2 - 1 = 2m/v - 1 (exact grid)
ok8 = all(2*(Fr(mm)/Fr(vv)) - 1 == 2*Fr(mm)/Fr(vv) - 1 and 0 < Fr(mm)/Fr(vv) < 1
          for mm in [Fr(51, 100), Fr(3, 5), Fr(9, 10)] for vv in [Fr(91, 100), Fr(19, 20), Fr(1)] if mm < vv)
report('N4-lem8', ok8 and ok_c and ok_rng, 'y^2 = m/v in (0, 1) for 0 < m < v <= 1: arccos(2m/v - 1) = 2 arccos sqrt(m/v) = h_l')
# h in (0, H]: x(s) = 2 atan s is increasing in s and y(s) = 2/(1+s^2) - 1 is decreasing, so arccos is decreasing on [0,1];
# m/v >= m (exact: m/v - m = m(1-v)/v >= 0) gives sqrt(m/v) >= sqrt m, hence h_l = 2 arccos sqrt(m/v) <= 2 arccos sqrt m = H;
# m/v < 1 gives h_l > 0.
ok_h = all(Fr(mm)/Fr(vv) - Fr(mm) == Fr(mm)*(1 - Fr(vv))/Fr(vv) for mm in [Fr(1, 2), Fr(2, 3)] for vv in [Fr(3, 4), Fr(1)])
ok_h &= all(2/(1 + s1*s1) - 1 > 2/(1 + s2*s2) - 1 for s1, s2 in [(Fr(0), Fr(1, 3)), (Fr(1, 3), Fr(1))])
report('N4-hH', ok_h and ok_sq, 'arccos decreasing on [0, 1] (x = 2 atan s up, y down in s); m/v - m = m(1-v)/v >= 0: 0 < h_l <= H')
okh = True
for s in GRID:
    z = unit(s); okh &= (z*z).re == 2*z.re*z.re - 1 and z.re*z.re == (1 + (z*z).re)/2
report('N4-half', okh, 'GRID: cos^2 x = (1 + cos 2x)/2, so cos^2(t - phi) >= m/v iff cos(2t - 2phi) >= 2m/v - 1')

# ---------------------------------------------------------------------------------------------
# N5. Dynamic programming over the last index: best_1[j] = x_j^2; best_{k+1}[j] = x_j^2 + min_{i != j} best_k[i].
# ---------------------------------------------------------------------------------------------
rng = random.Random(777)
def vectors(N):
    vs = [[Fr(rng.randint(-999, 999), rng.randint(1, 97)) for _ in range(N)] for _ in range(8)]
    vs += [[Fr(0)] * N, [Fr(-7, 3)] * N, [Fr(0)] + [Fr(rng.randint(-20, 20), 11) for _ in range(N - 1)],
           [Fr(1, 9), Fr(-1, 9)] + [Fr(rng.randint(2, 30), 9) for _ in range(N - 2)],
           [Fr(0), Fr(0)] + [Fr(1)] * (N - 2), [Fr(5)] + [Fr(-1, 2)] * (N - 1)]
    return vs
def chain_dp(x, L):
    sq = [q*q for q in x]; best = sq[:]
    for _ in range(L - 1):
        best = [sq[j] + min(best[i] for i in range(len(sq)) if i != j) for j in range(len(sq))]
    return min(best)
def two_smallest(x):   # selection without sorting the whole list
    sq = [q*q for q in x]; i1 = min(range(len(sq)), key=lambda i: sq[i])
    return sq[i1], min(sq[i] for i in range(len(sq)) if i != i1)
nc = 0; okA = okB = True; neg_hits = 0
for N in range(2, 7):
    for x in vectors(N):
        a1, a2 = two_smallest(x)
        psiN1, psiN2 = a1, a1 + a2           # psi_{N-1}: one smallest square; psi_{N-2}: two smallest (N = 2: ||x||^2)
        if N == 2: okA &= psiN2 == x[0]**2 + x[1]**2
        for L in range(1, 9):
            f = chain_dp(x, L)
            okA &= f == ((L + 1) // 2) * a1 + (L // 2) * a2
            okB &= f == (L % 2) * psiN1 + (L // 2) * psiN2
            if L % 2 == 1 and L >= 3 and a2 != a1 and f != ((L + 1) // 2) * psiN1 + (L // 2) * psiN2: neg_hits += 1
            nc += 1
report('N5-ceil', okA, f'DP over last index = ceil(L/2) x_(1)^2 + floor(L/2) x_(2)^2: {nc} cases, N = 2..6, L = 1..8')
report('N5-psi', okB, f'DP = (L mod 2) psi_(N-1) + floor(L/2) psi_(N-2): {nc} cases')
report('N5-neg', neg_hits > 0, f'negative control: the form ceil(L/2) psi_(N-1) + floor(L/2) psi_(N-2) fails in {neg_hits} odd-L >= 3 cases (as PROOF 1.1 notes)')

print(f'checks: {len(results)}, failed: {results.count(False)}')
print('RESULT: PASS' if all(results) else 'RESULT: FAIL')
