"""IDS, implementation 2 (independent cross-check of ids.py). No sympy. Same check ids.
Methods (each check states which one it uses):
  GRID  exact proof by evaluation: angles enter through exact unit Gaussian rationals
        z = ((1-t^2) + 2t i)/(1+t^2) (so cos, sin are rational; angle sums are products, pi = -1,
        pi/2 = i). After clearing the nonvanishing denominators prod (1+t_v^2)^n_v, the residual is a
        polynomial of degree <= 2 n_v in each t_v; it is evaluated EXACTLY (fractions) on a product grid
        with 4 n_v + 1 > 2 n_v points per variable, so vanishing there proves it vanishes identically.
        Non-angle variables (rational) are grid variables of stated degree. exp(w) for a rational
        argument w is an uninterpreted positive rational ex(w) with ex(-w) = 1/ex(w) (hash of |w|),
        cosh = (ex + 1/ex)/2, sinh = (ex - 1/ex)/2: identities that hold for these hold for exp.
  RAND  exact rational arithmetic at random points (Schwartz-Zippel, >= 40 points; linear identities
        in which pi is an independent variable).
  EXH   exhaustive finite check.
  JET   python-flint Arb ball arithmetic with hand-written second-order Taylor jets (forward-mode
        differentiation), pointwise at random rational points; passes if every difference ball
        contains 0 and has radius < 1e-25 (consistency check of a derivative identity, not a proof).
  INT   python-flint Arb rigorous integration (acb.integral) of both sides at random parameters;
        passes if the enclosures intersect and have radius < 1e-25 (consistency check).
Usage: python ids_x.py
"""
import hashlib, random, itertools
from fractions import Fraction as F
from flint import arb, acb, ctx, fmpq

ctx.prec = 160
rng = random.Random(4242)
results = []

def report(cid, method, ok, note=''):
    results.append((cid, ok))
    print(f'{cid:10s} {"PASS" if ok else "FAIL"}  ({method}) {note}', flush=True)

# ---------------- exact Gaussian rationals ----------------
class G:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0):
        s.a = F(a); s.b = F(b)
    def __add__(s, o):
        o = o if isinstance(o, G) else G(o); return G(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o):
        o = o if isinstance(o, G) else G(o); return G(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return G(o) - s
    def __neg__(s): return G(-s.a, -s.b)
    def __mul__(s, o):
        o = o if isinstance(o, G) else G(o); return G(s.a*o.a - s.b*o.b, s.a*o.b + s.b*o.a)
    __rmul__ = __mul__
    def conj(s): return G(s.a, -s.b)
    def __truediv__(s, o):
        o = o if isinstance(o, G) else G(o); n = o.a*o.a + o.b*o.b
        return s*o.conj()*G(1/n)
    def __pow__(s, n):
        r = G(1); base = s if n >= 0 else G(1)/s
        for _ in range(abs(n)): r = r*base
        return r
    def __eq__(s, o):
        o = o if isinstance(o, G) else G(o); return s.a == o.a and s.b == o.b
I_ = G(0, 1); PI = G(-1)
def unit(t):
    t = F(t); d = 1 + t*t; return G((1 - t*t)/d, 2*t/d)
cs = lambda z: z.a
sn = lambda z: z.b

def ex(w):
    w = F(w)
    if w == 0: return F(1)
    h = int(hashlib.sha256(str(abs(w)).encode()).hexdigest(), 16)
    val = F(2 + h % 997, 1 + (h // 997) % 991)
    return val if w > 0 else 1/val
ch = lambda w: (ex(w) + 1/ex(w))/2
sh = lambda w: (ex(w) - 1/ex(w))/2

def grid(nmax_list):
    axes = [[F(j, 2) for j in range(-2*n, 2*n + 1)] for n in nmax_list]
    return itertools.product(*axes)

def grid_check(cid, nmax_list, fn, note=''):
    ok = True; cnt = 0
    for pt in grid(nmax_list):
        cnt += 1
        if fn(*pt) != 0:
            ok = False; break
    report(cid, 'GRID', ok, f'{note} [{cnt} exact points, degree bounds {nmax_list}]')

def rand_check(cid, nvars, fn, trials=60, note=''):
    ok = True
    for _ in range(trials):
        pt = [F(rng.randint(-10**6, 10**6), rng.randint(1, 10**4)) for _ in range(nvars)]
        if fn(*pt) != 0:
            ok = False; break
    report(cid, 'RAND', ok, note)

# ---- run 2, Lemma M / Theorem C ----
grid_check('LM-I1', [2, 2], lambda tc, th: (lambda zc, zh: cs(zc*zh) - cs(zc*zh.conj()) + 2*sn(zc)*sn(zh))(unit(tc), unit(th)))
grid_check('LM-I2', [2, 2], lambda td, th: (lambda zd, zh: cs(zd*zh*zh) - cs(zd) + 2*sn(zd*zh)*sn(zh))(unit(td), unit(th)))
grid_check('LM-I3', [2, 2], lambda tH, tx: (lambda zH, zx: cs(zH*zx.conj())**2 - cs(zH*zx)**2 - sn(zH*zH)*sn(zx*zx))(unit(tH), unit(tx)))
# LM-I4, I5, M3s4, F0: Arb integrals
pi = arb.pi()
def aint(f, a, b):
    return acb.integral(lambda s, _: f(s), a, b, rel_tol=arb(2)**-120, abs_tol=arb(2)**-140).real
def close(x, y):  # enclosures intersect, and are tight relative to the size of the values
    dlt = x - y
    return dlt.contains(0) and dlt.rad() < arb('1e-25')*(1 + abs(x) + abs(y))
def rpar(lo, hi):
    return arb(fmpq(rng.randint(int(lo*1000), int(hi*1000)), 1000))
ok4 = ok5 = ok6 = ok7 = True
for _ in range(6):
    Hh = rpar(0.05, 1.5); kk = rpar(0, 30)
    x1 = Hh*rpar(0, 0.5); x2 = Hh*rpar(0.5, 1)
    ch_ = lambda z: (kk*z.cos()).cosh()
    Psi = lambda xx: aint(lambda s: 2*ch_(s), Hh - xx, pi - Hh - xx)
    dPsi_int = aint(lambda xx: 2*(kk*(Hh - xx).cos()).cosh() - 2*(kk*(Hh + xx).cos()).cosh(), x1, x2)
    ok4 &= close(Psi(x2) - Psi(x1), dPsi_int)
    g0 = pi - 2*Hh
    Phi = lambda dd: aint(lambda s: (kk*s.cos()).exp(), dd, dd + g0)
    ok5 &= close(Phi(Hh - x1) + Phi(Hh + x1), Psi(x1))
    ok6 &= close(Psi(arb(0)), 2*Phi(Hh))
    UI = aint(lambda s: (kk*s.cos()).exp(), Hh, pi - Hh) + aint(lambda s: (kk*s.cos()).exp(), pi + Hh, 2*pi - Hh)
    ok7 &= close(UI, 2*Phi(Hh))
report('LM-I4', 'INT', ok4, 'Psi(x2)-Psi(x1) = int_{x1}^{x2} [2cosh(k cos(H-x)) - 2cosh(k cos(H+x))] dx, 6 random (H,k,x1,x2)')
for cid in ('LM-I5a', 'LM-I5b', 'LM-I5c', 'LM-I5d', 'LM-I5e'):
    pass
rand_check('LM-I5a', 3, lambda P, H, x: ((P - (H + x)) + (P - (P - H + x))) - ((H - x) + (P - H - x)), note='s -> pi - s maps endpoint sum (pi a free variable)')
rand_check('LM-I5b', 3, lambda P, H, x: (P - (H + x) - (P - H - x))**2 + (P - (H + x + (P - 2*H)) - (H - x))**2, note='endpoints H+x -> pi-H-x, pi-H+x -> H-x')
grid_check('LM-I5c', [1, 2], lambda k, tu: ex(k*cs(PI*unit(tu).conj())) - 1/ex(k*cs(unit(tu))), note='exp(k cos(pi-u)) = exp(-k cos u)')
grid_check('LM-I5d', [1, 2], lambda k, ts: ex(k*cs(unit(ts))) + ex(-k*cs(unit(ts))) - 2*ch(k*cs(unit(ts))))
rand_check('LM-I5e', 3, lambda P, H, x: (H - x + (P - 2*H)) - (P - H - x))
report('LM-I5', 'INT', ok5, 'full identity Phi(H-x)+Phi(H+x) = Psi(x) by rigorous integration, 6 random (H,k,x)')
grid_check('LM-M3s4', [1, 2], lambda k, ts: sh(k*cs(PI*unit(ts).conj())) + sh(k*cs(unit(ts))))
rand_check('LM-M3s4b', 2, lambda P, H: (H + (P - H))/2 - P/2)
report('LM-M3s4i', 'INT', ok6, 'Psi(0) = 2 Phi(H) by rigorous integration')
grid_check('LM-F0', [2], lambda ts: cs(unit(ts).conj()) - cs(unit(ts)), note='cos(2pi - s) = cos s (2pi = identity rotation)')
report('LM-F0i', 'INT', ok7, 'U_I = int over (H,pi-H) u (pi+H,2pi-H) of D = 2 Phi(H), rigorous integration')
rand_check('LM-M2', 2, lambda P, H: (2*H + (P - 2*H)/2) - (P/2 + H))
def tcn2a(P, H, h1, h2, G1):
    G2 = 2*P - 2*h1 - 2*h2 - G1
    return (h1 + G1 + h2 - P) - (G1 - G2)/2
rand_check('TC-n2a', 5, tcn2a)
rand_check('TC-n2b', 5, lambda P, H, h1, h2, G1: (G1 + (2*P - 2*h1 - 2*h2 - G1) - 2*(P - 2*H)) - (4*H - 2*h1 - 2*h2))
def tcn3a(P, a, b, hr, hl, h3, G2):
    dr, dl = b + 2*hr, a + 2*hl
    G3 = (2*P - dl) - dr - G2 - 2*h3
    return (dr + dl) - (2*P - G2 - G3 - 2*h3)
rand_check('TC-n3a', 7, tcn3a)
rand_check('TC-n3b', 2, lambda P, H: 2*P - 2*(P - 2*H) - 4*H)
rand_check('TC-n3c', 2, lambda th, h: (th + h) + (h - th) - 2*h)
grid_check('EO', [1, 2], lambda k, ts: ex(k*cs(unit(ts))) + ex(k*cs(unit(ts)*PI)) - 2*ch(k*cs(unit(ts))))

# ---- Prop E ----
for (x1_, x2_) in [(0, 0), (1, 0), (0, 1), (1, 1)]:
    grid_check(f'FOLD-{x1_}{x2_}', [1, 2], lambda k, ts, x1_=x1_, x2_=x2_:
               ex(k*cs(unit(ts)))*x1_ + ex(k*cs(unit(ts)*PI))*x2_ - (ch(k*cs(unit(ts)))*(x1_ + x2_) + sh(k*cs(unit(ts)))*(x1_ - x2_)))
grid_check('FOLD-CO', [1, 2], lambda k, ts: ch(k*cs(unit(ts)))**2 - sh(k*cs(unit(ts)))**2 - 1)
def e82(a1, a2, a3, b1, b2, b3):
    lhs = sum(((G(p) + G(0, q))**2 for p, q in ((a1, b1), (a2, b2), (a3, b3))), G(0))
    return lhs - G(a1*a1 + a2*a2 + a3*a3 - b1*b1 - b2*b2 - b3*b3, 2*(a1*b1 + a2*b2 + a3*b3))
ok = all(e82(*pt) == 0 for pt in itertools.product([F(-1), F(0), F(1), F(2)], repeat=6))
report('E-82', 'GRID', ok, '4^6 exact points, degree <= 2 per variable')
def etri(vi, vj, tA, tB):
    zA, zB = unit(tA), unit(tB); w = vi*zA + vj*zB
    return (w*w.conj()).a - (vi*vi + vj*vj + 2*vi*vj*cs(zA*zB.conj()))
grid_check('E-tri', [1, 1, 2, 2], etri)
def esin1(vi, vj, v):
    if vi == 0 or vj == 0: return 0
    cg = (vi*vi + vj*vj - v*v)/(2*vi*vj)
    return (1 - cg)/2 - (v*v - (vi - vj)**2)/(4*vi*vj)
grid_check('E-sin1', [2, 2, 2], esin1, note='(skipping v_i v_j = 0)')
def esin2(v, x):
    vi, vj = 1 - v/2 + x, 1 - v/2 - x
    if vi*vj == 0: return 0
    return (v*v - (vi - vj)**2)/(4*vi*vj) - (v*v - 4*x*x)/(4*((1 - v/2)**2 - x*x))
grid_check('E-sin2', [3, 3], esin2)
class Du:  # exact dual numbers over Q: f(y0 + eps)
    def __init__(s, a, b=0): s.a = F(a); s.b = F(b)
    def __add__(s, o): o = o if isinstance(o, Du) else Du(o); return Du(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Du) else Du(o); return Du(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return Du(o) - s
    def __mul__(s, o): o = o if isinstance(o, Du) else Du(o); return Du(s.a*o.a, s.a*o.b + s.b*o.a)
    __rmul__ = __mul__
    def __truediv__(s, o): o = o if isinstance(o, Du) else Du(o); return Du(s.a/o.a, (s.b*o.a - s.a*o.b)/(o.a*o.a))
def esin3(v, y):
    A2 = (1 - v/2)**2
    if A2 - y == 0: return 0
    f = (v*v - 4*Du(y, 1))/(4*(A2 - Du(y, 1)))
    return f.b + (1 - v)/(A2 - y)**2
grid_check('E-sin3', [3, 3], esin3, note='exact dual-number derivative')

# ---- Lemma 1a / 1b / S / C / Prop P ----
Kx = lambda kap, z: 2*ch(kap*cs(z)) + 2*ch(kap*sn(z))
grid_check('K-sum', [1, 2], lambda kap, tp: sum((ex(kap*cs(unit(tp)*I_**j)) for j in range(4)), F(0)) - Kx(kap, unit(tp)))
grid_check('K-per', [1, 2], lambda kap, tp: Kx(kap, unit(tp)*I_) - Kx(kap, unit(tp)))
grid_check('K-even', [1, 2], lambda kap, tp: Kx(kap, unit(tp).conj()) - Kx(kap, unit(tp)))
grid_check('K-ref', [1, 2], lambda kap, tp: Kx(kap, I_*unit(tp).conj()) - Kx(kap, unit(tp)), note='as K(pi/2 - p) = K(p), p = pi/4 + x')
def kab(kap, tp, Sa, Sb):
    z = unit(tp); a, b = kap*sn(z), kap*cs(z)
    if a == 0 or b == 0: return 0
    return 2*kap*(cs(z)*Sa - sn(z)*Sb) - 2*a*b*(Sa/a - Sb/b)
grid_check('K-ab', [1, 2, 1, 1], kab, note='sinh values as free variables')
Kd = lambda kap, z: 2*kap*(cs(z)*sh(kap*sn(z)) - sn(z)*sh(kap*cs(z)))
grid_check('K3-ref', [1, 2], lambda kap, tp: Kd(kap, I_*unit(tp).conj()) + Kd(kap, unit(tp)), note="as K'(pi/2 - p) = -K'(p)")
grid_check('L1b-sq', [1, 2], lambda r, tp: ((r*cs(unit(tp)))**2 - r*r/2*(1 + cs(unit(tp)**2)))**2 + ((r*sn(unit(tp)))**2 - r*r/2*(1 - cs(unit(tp)**2)))**2)
grid_check('L1b-x', [2], lambda tx: cs(I_*unit(tx)**2) + sn(unit(tx)**2), note='cos(pi/2 + 2x) = -sin 2x')
grid_check('L1b-den', [1, 1, 2, 2], lambda r, rho, tp, tt: -((r*cs(unit(tp)) - rho*cs(unit(tt)))**2 + (r*sn(unit(tp)) - rho*sn(unit(tt)))**2)/2
           - (-(r*r + rho*rho)/2 + r*rho*cs(unit(tp)*unit(tt).conj())))
def lsden(r, al, be, tt):
    if al == 0 or be == 0: return 0
    z = unit(tt); kr = r*r/2*(1/be**2 - 1/al**2)
    return -r*r*cs(z)**2/(2*al*al) - r*r*sn(z)**2/(2*be*be) - (-r*r/(2*be*be) + kr*cs(z)**2)
grid_check('LS-den', [1, 1, 1, 2], lsden)
def lsjac(r, al, be, tt):
    if al == 0 or be == 0: return 0
    z = unit(tt)
    det = (cs(z)/al)*(r*cs(z)/be) - (-r*sn(z)/al)*(sn(z)/be)
    return det - r/(al*be)
grid_check('LS-jac', [1, 1, 1, 2], lsjac)
def lcarc(Rv, tf, tt):
    zf, z = unit(tf), unit(tt); A, B = Rv*cs(zf), Rv*sn(zf)
    return A*cs(z) + B*sn(z) - Rv*cs(z*zf.conj())
grid_check('LC-arc', [1, 2, 2], lcarc, note='(A,B) = R e^{i phi} with R, cos phi, sin phi rational')
def p3dom(P, r, lam, Wabs):
    pref = r/(2*P)*2*lam*Wabs*r - lam*Wabs*r*r/P
    expo = (-(r*r + lam*lam*Wabs*Wabs)/2 + lam*Wabs*r) - (-(r - lam*Wabs)**2/2)
    return pref*pref + expo*expo
rand_check('P3-dom', 4, lambda P, r, lam, W: 0 if P == 0 else p3dom(P, r, lam, abs(W)), note='prefactor and exponent separately (pi free)')

# ---- Theorem B / B2 / Remark 7.1 ----
def mat(n, f): return [[f(i, j) for j in range(n)] for i in range(n)]
def mm(A, B): n = len(A); return [[sum(A[i][k]*B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
def madd(A, B, c=1): return [[A[i][j] + c*B[i][j] for j in range(len(A))] for i in range(len(A))]
def msc(A, c): return [[c*x for x in row] for row in A]
okc = okb = True
for N in range(2, 9):
    for _ in range(8):
        A = mat(N, lambda i, j: 0)
        for i in range(N):
            for j in range(i + 1, N):
                A[i][j] = F(rng.randint(-99, 99), rng.randint(1, 9)); A[j][i] = -A[i][j]
        sg = [F(rng.randint(1, 999), rng.randint(1, 9)) for _ in range(N)]
        gg = [F(rng.randint(-999, 999), rng.randint(1, 9)) for _ in range(N)]
        S = mat(N, lambda i, j: sg[i] if i == j else 0)
        C1 = madd(mm(A, S), mm(S, A), -1)
        C2 = msc(madd(mm(A, C1), mm(C1, A), -1), F(1, 2))
        okc &= all(C1[i][j] == A[i][j]*(sg[j] - sg[i]) for i in range(N) for j in range(N))
        okc &= all(C2[l][l] == sum(A[l][q]**2*(sg[q] - sg[l]) for q in range(N)) for l in range(N))
        # coefficients of e and e^2 in (I + eA + e^2 A^2/2) S (I - eA + e^2 A^2/2)
        Id = mat(N, lambda i, j: F(int(i == j)))
        A2h = msc(mm(A, A), F(1, 2))
        P0, P1, P2 = Id, A, A2h; Q0, Q1, Q2 = Id, msc(A, -1), A2h
        co1 = madd(mm(mm(P1, S), Q0), mm(mm(P0, S), Q1))
        co2 = madd(madd(mm(mm(P2, S), Q0), mm(mm(P1, S), Q1)), mm(mm(P0, S), Q2))
        okc &= co1 == C1 and co2 == C2
        lhs = sum(gg[l]*sum(A[l][q]**2*(sg[q] - sg[l]) for q in range(N)) for l in range(N))
        rhs = sum(A[i][j]**2*(sg[i] - sg[j])*(gg[j] - gg[i]) for i in range(N) for j in range(i + 1, N))
        okb &= lhs == rhs
    report(f'B-comm{N}', 'RAND', okc, f'(N={N}, 8 random exact antisymmetric A)')
    report(f'B-book{N}', 'RAND', okb, f'(N={N})')
okS = True
for n in range(0, 9):
    for Mv in range(1, n + 3):
        for kpt in range(n + 1):  # identity is linear in the law of K: point masses suffice
            for pi_ in (F(0), F(1, 3), F(1)):
                for pj_ in (F(0), F(2, 7), F(1)):
                    pb = {0: (1 - pi_)*(1 - pj_), 1: pi_*(1 - pj_) + pj_*(1 - pi_), 2: pi_*pj_}
                    lhs = sum(w*max(kpt + bb - Mv, 0) for bb, w in pb.items())
                    rhs = max(kpt - Mv, 0) + (pi_ + pj_)*(kpt >= Mv) + pi_*pj_*(kpt == Mv - 1)
                    okS &= lhs == rhs
                    okS &= ((1 - pj_)*(kpt >= Mv) + pj_*(kpt + 1 >= Mv)) == (kpt >= Mv) + pj_*(kpt == Mv - 1)
report('B-step5', 'EXH', okS, 'point masses of K, n <= 8, all M, 3x3 grid in (p_i,p_j) (degree 1 each)')
def jet_ok(diffs, scale=None):
    scale = scale or [arb(1)]*len(diffs)
    return all(d.contains(0) and d.rad() < arb('1e-25')*(1 + abs(sc)) for d, sc in zip(diffs, scale))
class J:  # second-order Taylor jet: f(x0 + h) = c0 + c1 h + c2 h^2
    def __init__(s, c0, c1=0, c2=0): s.c = (arb(c0), arb(c1), arb(c2))
    def _o(s, o): return o if isinstance(o, J) else J(o)
    def __add__(s, o): o = s._o(o); return J(*(x + y for x, y in zip(s.c, o.c)))
    __radd__ = __add__
    def __sub__(s, o): o = s._o(o); return J(*(x - y for x, y in zip(s.c, o.c)))
    def __rsub__(s, o): return s._o(o) - s
    def __neg__(s): return J(-s.c[0], -s.c[1], -s.c[2])
    def __mul__(s, o):
        o = s._o(o); a, b = s.c, o.c
        return J(a[0]*b[0], a[0]*b[1] + a[1]*b[0], a[0]*b[2] + a[1]*b[1] + a[2]*b[0])
    __rmul__ = __mul__
    def inv(s):
        a = s.c; i0 = 1/a[0]; i1 = -a[1]*i0*i0; i2 = -(a[2]*i0 + a[1]*i1)*i0
        return J(i0, i1, i2)
    def __truediv__(s, o): return s*s._o(o).inv()
    def __rtruediv__(s, o): return s._o(o)*s.inv()
    def comp(s, f0, f1, f2):  # f(x(h)) with f, f', f'' at x0
        a = s.c; return J(f0, f1*a[1], f1*a[2] + f2*a[1]*a[1]/2)
    def d2(s): return 2*s.c[2]
    def d1(s): return s.c[1]
def Jexp(j): e = j.c[0].exp(); return j.comp(e, e, e)
def Jcos(j): return j.comp(j.c[0].cos(), -j.c[0].sin(), -j.c[0].cos())
def Jsin(j): return j.comp(j.c[0].sin(), j.c[0].cos(), -j.c[0].sin())
def Jcosh(j): return j.comp(j.c[0].cosh(), j.c[0].sinh(), j.c[0].cosh())
def Jsqrt(j): r0 = j.c[0].sqrt(); return j.comp(r0, 1/(2*r0), -1/(4*r0*j.c[0]))
def Jatan(j): x = j.c[0]; return j.comp(x.atan(), 1/(1 + x*x), -2*x/(1 + x*x)**2)
def Jerfc(j):
    x = j.c[0]; e = (-x*x).exp()*2/pi.sqrt(); return j.comp(x.erfc(), -e, 2*x*e)
def rq(lo=1, hi=999, den=97): return arb(fmpq(rng.randint(lo, hi), rng.randint(1, den)))
diffs = []; scl = []
for _ in range(25):
    kap = rq(1, 300, 13); p0 = rq(1, 600, 97)
    p = J(p0, 1)
    Kj = 2*Jcosh(kap*Jcos(p)) + 2*Jcosh(kap*Jsin(p))
    diffs.append(Kj.d1() - 2*kap*(p0.cos()*(kap*p0.sin()).sinh() - p0.sin()*(kap*p0.cos()).sinh()))
    scl.append(kap*Kj.c[0])
report('K-der', 'JET', jet_ok(diffs, scl), '25 random points (tolerance relative to kappa K)')
ok = True
for _ in range(4):
    kap = rq(1, 200, 13); al = rq(1, 780, 1000); t1, t2 = rq(1, 780, 1000), rq(1, 780, 1000)
    Kf = lambda z: 2*(kap*z.cos()).cosh() + 2*(kap*z.sin()).cosh()
    Hf = lambda th: aint(Kf, pi/4 - al - th, pi/4 + al - th)
    rhs = aint(lambda th: Kf(pi/4 - th - al) - Kf(pi/4 - th + al), t1, t2)
    ok &= close(Hf(t2) - Hf(t1), rhs)
report('K2-der', 'INT', ok, 'H(t2)-H(t1) = int [K(delta-alpha)-K(delta+alpha)] d theta, 4 random cases')
diffs = []
for _ in range(25):
    s0 = rq(); t0 = rq()
    sj = J(s0, 1)
    pj = Jerfc(Jsqrt(t0/(2*sj)))
    q = t0.sqrt()*s0**arb(fmpq(-3, 2))*(-t0/(2*s0)).exp()/(2*pi).sqrt()
    diffs.append(pj.d1() - q)
report('B-dq', 'JET', jet_ok(diffs), '25 random (sigma, t)')
diffs = []
for _ in range(25):
    xv = rq(1, 999, 37)
    tail3 = (xv/2).gamma_upper(arb(fmpq(3, 2)), regularized=1)
    tail1 = (xv/2).gamma_upper(arb(fmpq(1, 2)), regularized=1)
    diffs.append(tail3 - tail1 - 2*xv.sqrt()*(-xv/2).exp()/(2*pi).sqrt())
    diffs.append(tail1 - (xv/2).sqrt().erfc())
report('B2-chi', 'JET', jet_ok(diffs[0::2]), 'regularized upper incomplete gamma Q(3/2,x/2) - Q(1/2,x/2) vs 2 sqrt(x) phi(sqrt x), 25 points')
report('B2-chi1', 'JET', jet_ok(diffs[1::2]), 'Q(1/2,x/2) vs erfc(sqrt(x/2)), 25 points')
report('B2-f3', 'JET', jet_ok([2**arb(fmpq(3, 2))*arb(fmpq(3, 2)).gamma() - (2*pi).sqrt()]))
diffs = []
for _ in range(25):
    s0, t0 = rq(), rq()
    phi_ = lambda z: (-z*z/2).exp()/(2*pi).sqrt()
    q = t0.sqrt()*s0**arb(fmpq(-3, 2))*phi_((t0/s0).sqrt())
    Qbar = (t0/(2*s0)).gamma_upper(arb(fmpq(3, 2)), regularized=1); pl = (t0/(2*s0)).sqrt().erfc()
    diffs.append(Qbar - pl - 2*s0*q)
report('B2-scale', 'JET', jet_ok(diffs), 'Qbar_l - p_l = 2 s_l q_l, 25 points (incomplete gamma)')
rand_check('B2-alg', 5, lambda si, sj, gi, gj, h: (si - sj)*((gj + 2*si*h) - (gi + 2*sj*h)) - ((si - sj)*(gj - gi) + 2*(si - sj)**2*h))
d1s, d2s, dQ, dI = [], [], [], []
for _ in range(20):
    a1, a2 = rq(), rq()
    def Phi2(x1, x2):
        return 2/pi*(x2*Jatan(Jsqrt(x1/x2)) + x1*Jatan(Jsqrt(x2/x1)) - Jsqrt(x1*x2))
    g1f = lambda u1, u2: 2/pi*((u2/u1).sqrt().atan() - (u1*u2).sqrt()/(u1 + u2))
    h12f = lambda u1, u2: 2/pi*(u1*u2).sqrt()/(u1 + u2)**2
    d1s.append(Phi2(J(a1, 1), J(a2)).d1() - g1f(a1, a2))
    # mixed partial by polarization: d1 d2 = (D2_{(1,1)} - D2_{(1,-1)})/4
    mix = (Phi2(J(a1, 1), J(a2, 1)).d2() - Phi2(J(a1, 1), J(a2, -1)).d2())/4
    d2s.append(mix - h12f(a1, a2))
    Q = (a1 - a2)*(g1f(a2, a1) - g1f(a1, a2)) + 2*(a1 - a2)**2*h12f(a1, a2)
    Qr = 2/pi*(a1 - a2)*((a1/a2).sqrt().atan() - (a2/a1).sqrt().atan()) + 4/pi*(a1 - a2)**2*(a1*a2).sqrt()/(a1 + a2)**2
    dQ.append(Q - Qr)
    cc = (1/a1 + 1/a2)/2
    Ih = acb.integral(lambda tt, _: tt*(a1*a2)**arb(fmpq(-3, 2))*(-cc*tt).exp()/(2*pi), 0, 2000*(a1 + a2), rel_tol=arb(2)**-120).real
    dI.append(Ih - h12f(a1, a2))
report('R71-g1', 'JET', jet_ok(d1s), '20 points')
report('R71-h12', 'JET', jet_ok(d2s), '20 points, polarization')
report('R71-h12i', 'INT', all(d.contains(0) for d in dI), 'int_0^{2000(s1+s2)} q1 q2 dt vs closed form (tail < e^{-1000})')
report('R71-Q', 'JET', jet_ok(dQ), '20 points')
a1 = arb(3)
seq = [float((2/pi*(a1 - e)*((a1/e).sqrt().atan() - (e/a1).sqrt().atan()) + 4/pi*(a1 - e)**2*(a1*e).sqrt()/(a1 + e)**2 - a1).mid()) for e in (arb(10)**-4, arb(10)**-8, arb(10)**-12)]
report('R71-lim', 'JET', abs(seq[2]) < abs(seq[1]) < abs(seq[0]) and abs(seq[2]) < 1e-5, f'sigma1 = 3, Q12 - sigma1 at sigma2 = 1e-4, 1e-8, 1e-12: {seq} (consistency only)')
# heat equation, N = 2 and 3, by jets
def gauss_density(C, xv):
    n = len(C)
    M = [row[:] + [xv[i]] for i, row in enumerate(C)]  # solve C y = x by elimination (jets)
    det = J(1)
    for col in range(n):
        piv = M[col][col]; det = det*piv
        for r_ in range(col + 1, n):
            fct = M[r_][col]/piv
            M[r_] = [M[r_][q] - fct*M[col][q] for q in range(n + 1)]
    y = [None]*n
    for r_ in range(n - 1, -1, -1):
        y[r_] = (M[r_][n] - sum((M[r_][q]*y[q] for q in range(r_ + 1, n)), J(0)))/M[r_][r_]
    quad = sum((xv[i]*y[i] for i in range(n)), J(0))
    return Jexp(-quad/2)/Jsqrt(det)/(2*pi)**(arb(n)/2)
h1d, h2d = [], []
for n in (2, 3):
    for _ in range(6):
        B = [[rq(-9, 9, 5) for _ in range(n)] for _ in range(n)]
        C0 = [[sum(B[i][k]*B[j][k] for k in range(n)) + (n if i == j else 0) for j in range(n)] for i in range(n)]
        x0 = [rq(-30, 30, 7) for _ in range(n)]
        def dens(dC=None, dx=None):
            C = [[J(C0[i][j], (dC[i][j] if dC else 0)) for j in range(n)] for i in range(n)]
            X = [J(x0[i], (dx[i] if dx else 0)) for i in range(n)]
            return gauss_density(C, X)
        E11 = [[int(i == 0 and j == 0) for j in range(n)] for i in range(n)]
        E12 = [[int((i, j) in ((0, 1), (1, 0))) for j in range(n)] for i in range(n)]
        lhs1 = dens(dC=E11).d1(); rhs1 = dens(dx=[1] + [0]*(n - 1)).d2()/2
        lhs2 = dens(dC=E12).d1()
        rhs2 = (dens(dx=[1, 1] + [0]*(n - 2)).d2() - dens(dx=[1, -1] + [0]*(n - 2)).d2())/4
        h1d.append(lhs1 - rhs1); h2d.append(lhs2 - rhs2)
report('B-heat1', 'JET', jet_ok(h1d), 'N = 2 and 3, 6 random (C, x) each')
report('B-heat2', 'JET', jet_ok(h2d), 'N = 2 and 3, polarization')
rand_check('B3-alg', 5, lambda a, s, tM, tM1, C0: (C0 + min(a - s, tM) + min(s, tM) + (min(s, tM1) - min(s, tM))) - (C0 + min(a - s, tM) + min(s, tM1)))
ok22 = True
for K_ in range(0, 41):
    for M_ in range(1, 41):
        for b_ in (0, 1, 2):
            lhs = max(K_ + b_ - M_, 0)
            ind = 1 if K_ >= M_ else 0
            rhs = max(K_ - M_, 0) + b_*ind + (1 if (b_ == 2 and K_ == M_ - 1) else 0)
            ok22 &= lhs == rhs
report('C-2.2', 'EXH', ok22, 'all K in [0,40], M in [1,40], b in {0,1,2}')

# ---- plans/P3 Gram-form vector identities: exact random integer vectors (degree <= 6 polynomials) ----
def crs(u, w): return (u[1]*w[2] - u[2]*w[1], u[2]*w[0] - u[0]*w[2], u[0]*w[1] - u[1]*w[0])
def dt(u, w): return sum(x*y for x, y in zip(u, w))
def det3(a, b_, c_): return dt(a, crs(b_, c_))
okL = okD = okC = okP = okG = True
for _ in range(60):
    n = [tuple(F(rng.randint(-50, 50)) for _ in range(3)) for _ in range(3)]
    r = [crs(n[(l + 1) % 3], n[(l + 2) % 3]) for l in range(3)]
    g = lambda p_, q_: dt(n[p_], n[q_])
    dN = det3(*n)
    for l in range(3):
        m_, k_ = (l + 1) % 3, (l + 2) % 3
        okL &= dt(r[l], r[l]) == g(m_, m_)*g(k_, k_) - g(m_, k_)**2
        okL &= dt(r[l], r[m_]) == g(m_, k_)*g(k_, l) - g(m_, l)*g(k_, k_)
        okC &= crs(r[m_], r[k_]) == tuple(dN*x for x in n[l])
    okD &= det3(*r) == dN**2
    okP &= dt(n[0], r[0]) == dN and dt(n[0], r[1]) == 0 and dt(n[0], r[2]) == 0
    A = [tuple(F(rng.randint(-50, 50)) for _ in range(3)) for _ in range(3)]
    for sj_ in (1, -1):
        for sk_ in (1, -1):
            nn = (A[0], tuple(sj_*y - x for x, y in zip(A[0], A[1])), tuple(sk_*y - x for x, y in zip(A[0], A[2])))
            C = [[dt(A[p_], A[q_]) for q_ in range(3)] for p_ in range(3)]
            cij, cik, cjk = sj_*C[0][1], sk_*C[0][2], sj_*sk_*C[1][2]
            claim = {(0, 0): C[0][0], (0, 1): cij - C[0][0], (0, 2): cik - C[0][0], (1, 1): C[1][1] - 2*cij + C[0][0],
                     (2, 2): C[2][2] - 2*cik + C[0][0], (1, 2): cjk - cij - cik + C[0][0]}
            okG &= all(dt(nn[p_], nn[q_]) == v for (p_, q_), v in claim.items())
report('P3-lag', 'RAND', okL, '60 random integer frames')
report('P3-det', 'RAND', okD)
report('P3-cross', 'RAND', okC)
report('P3-perp', 'RAND', okP)
report('P3-gram', 'RAND', okG, 'all four sign choices, as coded in p3lib.emin_cov')

# the INT companions that ids.py covers within one id are folded into the same id here
seen = {}
for cid, ok in results:
    seen[cid] = seen.get(cid, True) and ok
nf = sum(1 for v in seen.values() if not v)
print(f'checks: {len(seen)}, failed: {nf}')
print('RESULT: PASS' if nf == 0 else 'RESULT: FAIL')
