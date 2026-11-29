"""Smallest-case sanity checks for targets/mallat-zeitouni/PROOF.md (Prover, 2026-11-28).

Floating point only: every line printed here has status "numerical". Nothing in PROOF.md
depends on these numbers; they test the statements at their smallest cases (N = 2, 3).
Independent of every other script in the repository (own formulas, own quadrature).

Checks
  A  Lemma 1 representation formula (L1.1) and monotonicity, for the square [-1,1]^2.
  B  Layer-cake identity (2.1) for psi_M, N <= 5.
  C  N = 2, M = 1: closed form of Q_12 vs formula (B.2), vs Proposition B2 and vs a second
     difference of the objective along an actual rotation; monotonicity on [0, pi/4].
  D  N = 3, sigma = (3,2,1), M = 1, 2: formula (B.2) vs Proposition B2 vs second difference
     of a sphere quadrature of the objective along an actual rotation.
  E  Degenerate spectrum sigma = (2,1,0) (Proposition B3).
  F  Theorem C at N = 3: one-spike spectra against random orthogonal T; plane rotations.
  G  Lemma 4 (difference f(e_{pi/4}) - f(e_0)) on random data.
"""
import math
import sys
import numpy as np
import mpmath as mp

mp.mp.dps = 20
rng = np.random.default_rng(20261128)
FAIL = []


def report(name, ok, detail):
    print(f"[{'ok' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    if not ok:
        FAIL.append(name)


def psi(x, M):
    y = np.sort(np.asarray(x, dtype=float) ** 2, axis=-1)
    N = y.shape[-1]
    return y[..., : N - M].sum(axis=-1)


# ---------------------------------------------------------------- A
def K(kappa, phi):
    return 2 * mp.cosh(kappa * mp.cos(phi)) + 2 * mp.cosh(kappa * mp.sin(phi))


def H(theta, kappa, alpha):
    if alpha == 0:
        return mp.mpf(0)
    return mp.quad(lambda ph: K(kappa, ph - theta), [mp.pi / 4 - alpha, mp.pi / 4, mp.pi / 4 + alpha])


def alpha_square(r):
    if r <= 1:
        return mp.pi / 4
    if r >= mp.sqrt(2):
        return mp.mpf(0)
    return mp.asin(2 / r ** 2 - 1) / 2


def p_square_formula(theta, rho):
    f = lambda r: r * mp.exp(-(r * r + rho * rho) / 2) / (2 * mp.pi) * H(theta, r * rho, alpha_square(r))
    return mp.quad(f, [0, 1, mp.sqrt(2)])


def p_square_direct(theta, rho):
    out = mp.mpf(1)
    for c in (rho * mp.cos(theta), rho * mp.sin(theta)):
        out *= mp.ncdf(1 - c) - mp.ncdf(-1 - c)
    return out


mp.mp.dps = 15
worst = 0
for rho in (mp.mpf("0.7"), mp.mpf(2)):
    for theta in (mp.mpf(0), mp.mpf("0.2"), mp.mpf("0.5"), mp.pi / 4, mp.mpf("1.1"), mp.mpf("-0.3")):
        worst = max(worst, abs(p_square_formula(theta, rho) - p_square_direct(theta, rho)))
report("A1 Lemma 1 formula (L1.1), square", worst < 1e-10, f"max abs diff {mp.nstr(worst, 3)}")
grid = [mp.pi / 4 * k / 50 for k in range(51)]
mono = all(p_square_direct(grid[k + 1], 2) > p_square_direct(grid[k], 2) for k in range(50))
report("A2 Lemma 1 monotone on [0,pi/4], square, rho=2", mono, "strictly increasing on a 51-point grid")
mp.mp.dps = 20

# ---------------------------------------------------------------- B
worst = 0.0
for N in range(1, 6):
    for M in range(0, N):
        for _ in range(200):
            x = rng.normal(size=N)
            y = np.sort(x ** 2)
            pts = np.concatenate([[0.0], y])
            val = 0.0
            for a, b in zip(pts[:-1], pts[1:]):
                t = (a + b) / 2
                val += max(int((y > t).sum()) - M, 0) * (b - a)
            worst = max(worst, abs(val - psi(x, M)))
report("B layer cake (2.1), N<=5", worst < 1e-12, f"max abs diff {worst:.2e}")


# ---------------------------------------------------------------- formulas (B.2) and Proposition B2
def pmf_others(ps):
    pmf = [mp.mpf(1)]
    for p in ps:
        new = [mp.mpf(0)] * (len(pmf) + 1)
        for k, c in enumerate(pmf):
            new[k] += c * (1 - p)
            new[k + 1] += c * p
        pmf = new
    return pmf


def p_l(t, s):
    return mp.erfc(mp.sqrt(t / (2 * s))) if s > 0 else mp.mpf(0)


def q_l(t, s):
    return mp.sqrt(t) * s ** mp.mpf(-1.5) * mp.npdf(mp.sqrt(t / s))


def chi3_sf(x):
    return mp.gammainc(mp.mpf(3) / 2, x / 2, mp.inf, regularized=True)


def gh(sigma, M, i, j):
    """Q_ij by (B.1)-(B.2) and by Proposition B2; 0-based i, j."""
    sigma = [mp.mpf(s) for s in sigma]
    rest = [l for l in range(len(sigma)) if l not in (i, j)]
    U = mp.sqrt(2 * max(sigma) * 60)

    def parts(t):
        pmf = pmf_others([p_l(t, sigma[l]) for l in rest])
        ge = sum(pmf[M:]) if M < len(pmf) else mp.mpf(0)
        eq = pmf[M - 1] if 0 <= M - 1 < len(pmf) else mp.mpf(0)
        return ge, eq

    def integ(fun):
        return mp.quad(lambda u: 2 * u * fun(u * u), mp.linspace(0, U, 9))

    def f_g(a, b):
        def f(t):
            ge, eq = parts(t)
            return q_l(t, sigma[a]) * (ge + p_l(t, sigma[b]) * eq)
        return f

    def f_P(a, b):
        def f(t):
            ge, eq = parts(t)
            return q_l(t, sigma[a]) * (ge + chi3_sf(t / sigma[b]) * eq)
        return f

    gi, gj = integ(f_g(i, j)), integ(f_g(j, i))
    h = integ(lambda t: q_l(t, sigma[i]) * q_l(t, sigma[j]) * parts(t)[1])
    Pi, Pj = integ(f_P(i, j)), integ(f_P(j, i))
    d = sigma[i] - sigma[j]
    return d * (gj - gi) + 2 * d * d * h, d * (Pj - Pi)


# ---------------------------------------------------------------- C  (N = 2)
def Q12_closed(s1, s2):
    s1, s2 = mp.mpf(s1), mp.mpf(s2)
    return ((s1 - s2) * (2 / mp.pi) * (mp.atan(mp.sqrt(s1 / s2)) - mp.atan(mp.sqrt(s2 / s1)))
            + (4 / mp.pi) * (s1 - s2) ** 2 * mp.sqrt(s1 * s2) / (s1 + s2) ** 2)


def E2_closed(s1, s2):
    s1, s2 = mp.mpf(s1), mp.mpf(s2)
    return (2 / mp.pi) * (s2 * mp.atan(mp.sqrt(s1 / s2)) + s1 * mp.atan(mp.sqrt(s2 / s1)) - mp.sqrt(s1 * s2))


PH = (np.arange(2_000_000) + 0.5) * (2 * np.pi / 2_000_000)
CP, SP = np.cos(PH), np.sin(PH)


def E2_rot(s1, s2, theta):
    a, b = math.sqrt(s1), math.sqrt(s2)
    c, s = math.cos(theta), math.sin(theta)
    x1 = c * a * CP - s * b * SP
    x2 = s * a * CP + c * b * SP
    return 2 * np.minimum(x1 * x1, x2 * x2).mean()


for (s1, s2) in ((2, 1), (1, 0.5), (5, 0.3)):
    qf, qb = gh([s1, s2], 1, 0, 1)
    qc = Q12_closed(s1, s2)
    e0 = E2_rot(s1, s2, 0.0)
    th = 0.02
    d1 = (E2_rot(s1, s2, th) - e0) / th ** 2
    d2 = (E2_rot(s1, s2, 2 * th) - e0) / (2 * th) ** 2
    qd = (4 * d1 - d2) / 3
    report(f"C1 N=2 sigma=({s1},{s2}) E(I) closed vs quadrature", abs(e0 - E2_closed(s1, s2)) < 1e-9,
           f"diff {float(abs(e0 - E2_closed(s1, s2))):.2e}")
    report(f"C2 N=2 sigma=({s1},{s2}) Q12: (B.2) vs closed form", abs(qf - qc) < 1e-12,
           f"diff {mp.nstr(abs(qf - qc), 3)}")
    report(f"C3 N=2 sigma=({s1},{s2}) Q12: Prop B2 vs closed form", abs(qb - qc) < 1e-12,
           f"diff {mp.nstr(abs(qb - qc), 3)}")
    report(f"C4 N=2 sigma=({s1},{s2}) Q12: rotation second difference vs closed form",
           abs(qd - qc) < 1e-5 * max(1, qc), f"diff {float(abs(qd - qc)):.2e}  (Q12 closed = {mp.nstr(qc, 12)})")
    vals = [E2_rot(s1, s2, math.pi / 4 * k / 40) for k in range(41)]
    report(f"C5 N=2 sigma=({s1},{s2}) monotone in theta on [0,pi/4]",
           all(vals[k + 1] > vals[k] for k in range(40)), f"E(0)={vals[0]:.9f}  E(pi/4)={vals[-1]:.9f}")

# ---------------------------------------------------------------- sphere quadrature, N = 3
ZN, PN = 600, 1200
zg, zw = np.polynomial.legendre.leggauss(ZN)
pg = (np.arange(PN) + 0.5) * (2 * np.pi / PN)
ZZ, PP = np.meshgrid(zg, pg, indexing="ij")
RR = np.sqrt(1 - ZZ ** 2)
UU = np.stack([RR * np.cos(PP), RR * np.sin(PP), ZZ], axis=-1)
WW = (zw[:, None] / 2) * (1.0 / PN)


def E3(T, sigma, M):
    A = np.asarray(T) @ np.diag(np.sqrt(np.asarray(sigma, dtype=float)))
    X = UU @ A.T
    return 3 * float((psi(X, M) * WW).sum())


def rot(N, i, j, theta):
    R = np.eye(N)
    c, s = math.cos(theta), math.sin(theta)
    R[i, i] = c
    R[j, i] = s
    R[i, j] = -s
    R[j, j] = c
    return R


# ---------------------------------------------------------------- D
# Objective along an actual rotation R_ij(theta) for N = 3 (third coordinate independent), in doubles,
# by the layer-cake formula with the bivariate normal law of (X_i, X_j): all integrands are smooth,
# so Gauss-Legendre is accurate to about 1e-13 (the sphere quadrature E3 has kinks: about 1e-6).
_erf = np.vectorize(math.erf)
GX, GWt = np.polynomial.legendre.leggauss(240)


def _ncdf(x):
    return 0.5 * (1 + _erf(x / math.sqrt(2)))


def E3_rot_layer(sigma, M, i, j, theta):
    k = [l for l in range(3) if l not in (i, j)][0]
    c, s = math.cos(theta), math.sin(theta)
    v1 = sigma[i] * c * c + sigma[j] * s * s
    v2 = sigma[i] * s * s + sigma[j] * c * c
    cov = (sigma[i] - sigma[j]) * c * s
    a, r = cov / v1, math.sqrt(v2 - cov * cov / v1)
    U = math.sqrt(2 * max(sigma) * 40)
    total = 0.0
    nseg = 16
    for seg in range(nseg):
        lo, hi = U * seg / nseg, U * (seg + 1) / nseg
        u = (hi + lo) / 2 + (hi - lo) / 2 * GX            # u = sqrt(t)
        wu = (hi - lo) / 2 * GWt
        x = u[:, None] * GX[None, :]                      # inner variable on [-u, u]
        dens = np.exp(-x * x / (2 * v1)) / math.sqrt(2 * math.pi * v1)
        inner = dens * (_ncdf((u[:, None] - a * x) / r) - _ncdf((-u[:, None] - a * x) / r))
        both_in = (inner * GWt[None, :]).sum(axis=1) * u
        p1 = 1 - _erf(u / math.sqrt(2 * v1))
        p2 = 1 - _erf(u / math.sqrt(2 * v2))
        both_out = 1 - (1 - p1) - (1 - p2) + both_in
        pk = 1 - _erf(u / math.sqrt(2 * sigma[k]))
        # K in {0,1}: E(K-M)_+ = 0 for M >= 1; P(K>=M), P(K=M-1)
        if M == 1:
            ge, eq = pk, 1 - pk
        else:
            ge, eq = 0.0 * pk, pk
        total += float((2 * u * ((p1 + p2) * ge + both_out * eq) * wu).sum())
    return total


sig = (3, 2, 1)
for M in (1, 2):
    e0 = E3(np.eye(3), sig, M)
    e0L = E3_rot_layer(sig, M, 0, 1, 0.0)
    report(f"D0 N=3 sigma=(3,2,1) M={M} E(I): layer formula vs sphere quadrature", abs(e0 - e0L) < 2e-5,
           f"layer {e0L:.12f}  sphere {e0:.9f}")
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        qf, qb = gh(sig, M, i, j)
        th = 0.02
        b0 = E3_rot_layer(sig, M, i, j, 0.0)
        d1 = (E3_rot_layer(sig, M, i, j, th) - b0) / th ** 2
        d2 = (E3_rot_layer(sig, M, i, j, 2 * th) - b0) / (2 * th) ** 2
        qd = (4 * d1 - d2) / 3
        chk = abs(E3_rot_layer(sig, M, i, j, 0.3) - E3(rot(3, i, j, 0.3), sig, M))
        report(f"D1 N=3 sigma=(3,2,1) M={M} pair=({i+1},{j+1}) (B.2) vs Prop B2", abs(qf - qb) < 1e-12,
               f"Q by (B.2) = {mp.nstr(qf, 12)}  diff {mp.nstr(abs(qf - qb), 3)}")
        report(f"D2 N=3 sigma=(3,2,1) M={M} pair=({i+1},{j+1}) rotation second difference (layer formula)",
               abs(qd - qf) < 1e-6, f"Q_rot {qd:.10f}  diff {float(abs(qd - qf)):.2e}")
        report(f"D3 N=3 sigma=(3,2,1) M={M} pair=({i+1},{j+1}) layer formula vs sphere quadrature at theta=0.3",
               chk < 2e-5, f"diff {chk:.2e}")

# ---------------------------------------------------------------- E  degenerate sigma = (2,1,0)
PH2 = (np.arange(4_000_000) + 0.5) * (2 * np.pi / 4_000_000)


def Edeg(theta, M, plane):
    """sigma=(2,1,0): Y = (sqrt2 g1, g2, 0), (g1,g2) = r e_phi; objective along R_plane(theta)."""
    Y = np.stack([math.sqrt(2) * np.cos(PH2), np.sin(PH2), np.zeros_like(PH2)], axis=-1)
    X = Y @ rot(3, plane[0], plane[1], theta).T
    return 2 * float(psi(X, M).mean())


vals = [Edeg(t, 2, (0, 1)) for t in (0.0, 0.3, 0.7)]
report("E1 sigma=(2,1,0) M=2 plane (1,2): objective identically 0", max(abs(v) for v in vals) < 1e-15,
       f"values {vals}")


def secdiff(M, plane, th=0.002):
    """lim (E(theta)-E(0))/theta^2 by linear extrapolation in theta: for sigma_j = 0 the objective
    has a |theta|^3 term (it is not C^3 at 0), so Richardson in theta^2 would be biased."""
    e0 = Edeg(0.0, M, plane)
    d1 = (Edeg(th, M, plane) - e0) / th ** 2
    d2 = (Edeg(2 * th, M, plane) - e0) / (2 * th) ** 2
    d4 = (Edeg(4 * th, M, plane) - e0) / (4 * th) ** 2
    l1, l2 = 2 * d1 - d2, 2 * d2 - d4
    return (4 * l1 - l2) / 3


def pred(M, si, s_other):
    """Prop B3(iii): Q = E[ s_i W^2 1{tau_{M-1} > 0, tau_M < s_i W^2} ]; (W, G) = r e_phi, other = s_other G^2."""
    c2, s2 = np.cos(PH2) ** 2, np.sin(PH2) ** 2
    a, w = si * c2, s_other * s2
    if M == 1:      # tau_0 = inf, tau_1 = w
        ind = (w < a)
    else:           # M = 2: tau_1 = w, tau_2 = 0
        ind = (w > 0)
    return 2 * float((a * ind).mean())


for M in (1, 2):
    for plane, si, so in (((0, 2), 2.0, 1.0), ((1, 2), 1.0, 2.0)):
        qd, qp = secdiff(M, plane), pred(M, si, so)
        report(f"E2 sigma=(2,1,0) M={M} plane ({plane[0]+1},{plane[1]+1}) (sigma_j=0): second difference vs B3(iii)",
               abs(qd - qp) < 2e-3, f"Q_rot {qd:.6f}  predicted {qp:.6f}")
qd = secdiff(1, (0, 1))
report("E3 sigma=(2,1,0) M=1 plane (1,2): equals N=2 value", abs(qd - float(Q12_closed(2, 1))) < 2e-3,
       f"Q_rot {qd:.7f}  N=2 closed {mp.nstr(Q12_closed(2, 1), 10)}")


# ---------------------------------------------------------------- F  Theorem C at N = 3
def haar(n):
    Qm, Rm = np.linalg.qr(rng.normal(size=(n, n)))
    return Qm * np.sign(np.diag(Rm))


worst = np.inf
for sig3 in ((3, 1, 1), (1.2, 1, 1), (10, 0.1, 0.1), (2, 0, 0)):
    for M in (1, 2):
        e0 = E3(np.eye(3), sig3, M)
        for _ in range(12):
            worst = min(worst, E3(haar(3), sig3, M) - e0)
report("F1 Theorem C, N=3 one-spike (a,b,b), 96 random T", worst > -1e-5, f"min E(T)-E(I) = {worst:.3e}")
ok = True
for M in (1, 2):
    for (i, j) in ((0, 1), (0, 2), (1, 2)):
        vals = [E3(rot(3, i, j, math.pi / 4 * k / 10), (3, 2, 1), M) for k in range(11)]
        ok &= all(vals[k + 1] > vals[k] - 1e-7 for k in range(10))
report("F2 Corollary C1(a), N=3 sigma=(3,2,1), all planes, M=1,2", ok, "nondecreasing on an 11-point grid of [0,pi/4]")

# ---------------------------------------------------------------- G  Lemma 4
worst = 0.0
for _ in range(4000):
    n = int(rng.integers(0, 5))
    N = n + 2
    M = int(rng.integers(1, N))
    w = rng.exponential(size=n) * rng.integers(0, 2, size=n)      # some exact zeros
    a = float(rng.exponential()) * 2
    lhs = (psi(np.sqrt(np.concatenate([[a / 2, a / 2], w])), M)
           - psi(np.sqrt(np.concatenate([[a, 0.0], w])), M))

    def meas(lo, hi, k):          # |{t in (lo,hi): #{w>t} >= k}|
        if k <= 0:
            return hi - lo
        if k > n:
            return 0.0
        tau = np.sort(w)[::-1][k - 1]
        return max(0.0, min(hi, tau) - lo)

    rhs = meas(0.0, a / 2, M - 1) - meas(a / 2, a, M)
    worst = max(worst, abs(lhs - rhs))
report("G Lemma 4 identity, 4000 random cases, N<=6", worst < 1e-12, f"max abs diff {worst:.2e}")

print("FAILED:", FAIL if FAIL else "none")
sys.exit(1 if FAIL else 0)
