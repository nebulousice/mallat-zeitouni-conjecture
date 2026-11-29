"""Sanity checks for Section 8 of targets/mallat-zeitouni/PROOF.md (N = 3: Theorems A and D).

Floating point only: every line printed here has status "numerical". No proof step depends on it.
Independent of every other script in the repository (own formulas, brute-force grids, own quadrature).
It replaces the earlier prover/check_theoremA.py.

  T1  Theorems A and D directly: N = 3, M = 1, 2, repeated and distinct spectra, random orthogonal T.
  T2  Lemma 7: uniform measure of K_m on a great circle = (2/pi) sum g(n_i^2), and <= 4 rho_0 / pi.
  T3  Lemma 8: arcs in the doubled angle against a brute-force indicator on a grid.
  T4  Lemma 10 (gap lemma): every gap >= g_0 when at least two axes are active.
  T5  Lemma 11 (windows): (W1)-(W4) on random parameters.
  T6  The facts used in the case split of Proposition CAP.
  T7  Proposition CAP: U_tau >= U_tau0 for random frames, by number of active axes.
"""
import math
import sys
import numpy as np

rng = np.random.default_rng(2026112803)
FAIL = []


def report(name, ok, detail):
    print(f"[{'ok' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    if not ok:
        FAIL.append(name)


def psi(x, M):
    y = np.sort(np.asarray(x, dtype=float) ** 2, axis=-1)
    return y[..., : y.shape[-1] - M].sum(axis=-1)


def haar(n):
    Qm, Rm = np.linalg.qr(rng.normal(size=(n, n)))
    return Qm * np.sign(np.diag(Rm))


# ---------------------------------------------------------------- T1
ZN, PN = 500, 1000
zg, zw = np.polynomial.legendre.leggauss(ZN)
pg = (np.arange(PN) + 0.5) * (2 * np.pi / PN)
ZZ, PP = np.meshgrid(zg, pg, indexing="ij")
RR = np.sqrt(1 - ZZ ** 2)
UU = np.stack([RR * np.cos(PP), RR * np.sin(PP), ZZ], axis=-1)
WW = (zw[:, None] / 2) * (1.0 / PN)


def E3(T, sigma, M):
    A = np.asarray(T) @ np.diag(np.sqrt(np.asarray(sigma, dtype=float)))
    return 3 * float((psi(UU @ A.T, M) * WW).sum())


for label, spectra in (("T1a Theorem A, repeated variance (a,a,b)", ((1, 1, 0.5), (1, 1, 0.01), (2, 2, 1.9), (1, 1, 0))),
                       ("T1b Theorem D, distinct variances", ((3, 2, 1), (1, 0.5, 0.1), (5, 1, 0.2), (1, 0.9, 0)))):
    worst, cnt = np.inf, 0
    for sig in spectra:
        for M in (1, 2):
            e0 = E3(np.eye(3), sig, M)
            for _ in range(8):
                worst = min(worst, E3(haar(3), sig, M) - e0)
                cnt += 1
    report(f"{label}, N=3, {cnt} random T", worst > -2e-5, f"min E(T)-E(I) = {worst:.3e}")

# ---------------------------------------------------------------- frames, arcs, quadrature
NT = 1 << 17
TT = (np.arange(NT) + 0.5) * (2 * np.pi / NT)
CT, ST = np.cos(TT), np.sin(TT)
GLX, GLW = np.polynomial.legendre.leggauss(600)


def frame_from_normal(n):
    n = n / np.linalg.norm(n)
    a = np.eye(3)[int(np.argmin(np.abs(n)))]
    t1 = np.cross(n, a)
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(n, t1)
    ang = rng.uniform(0, 2 * np.pi)
    return math.cos(ang) * t1 + math.sin(ang) * t2, -math.sin(ang) * t1 + math.cos(ang) * t2


def random_frame(kind):
    """kind 0: Haar frame, m uniform; kind 1: near the three-active region."""
    if kind == 0:
        Q = haar(3)
        return Q[:, 0], Q[:, 1], rng.uniform(0.5, 1.0)
    s = np.array([1 / 3, 1 / 3, 1 / 3]) + rng.uniform(-0.07, 0.07, size=3)
    s = np.clip(s, 0, None)
    s /= s.sum()
    n = np.sqrt(s) * rng.choice([-1, 1], size=3)
    t1, t2 = frame_from_normal(n)
    return t1, t2, rng.uniform(0.5, max(0.5001, 1 - s.max()))


def arcs(t1, t2, m):
    """Lemma 8: list of (theta_l, h_l) for the active axes, theta in [0, 2 pi)."""
    c = t1 + 1j * t2
    v = np.abs(c) ** 2
    out = []
    for l in range(3):
        if v[l] > m:
            out.append(((2 * np.angle(c[l])) % (2 * np.pi), 2 * math.acos(math.sqrt(m / v[l]))))
    return sorted(out)


def gaps(ar):
    """Cyclic gaps (start, length) between consecutive arcs (needs >= 1 arc)."""
    out = []
    for q in range(len(ar)):
        th, h = ar[q]
        th2, h2 = ar[(q + 1) % len(ar)]
        start = th + h
        length = (th2 - h2 - start) % (2 * np.pi)
        if len(ar) == 1:
            length = 2 * np.pi - 2 * h
        out.append((start, length))
    return out


def window(k, lo, length):
    """int_lo^{lo+length} exp(k (cos s - 1)) ds by Gauss-Legendre on 8 panels."""
    tot = 0.0
    for q in range(8):
        a = lo + length * q / 8
        b = lo + length * (q + 1) / 8
        s = (a + b) / 2 + (b - a) / 2 * GLX
        tot += float((np.exp(k * (np.cos(s) - 1)) * GLW).sum()) * (b - a) / 2
    return tot


def logwin(k, lo, length):
    """log of int_lo^{lo+length} exp(k (cos s - 1)) ds, computed without underflow."""
    hi = lo + length
    if math.floor(hi / (2 * np.pi)) > math.floor(lo / (2 * np.pi)) or lo % (2 * np.pi) == 0:
        cmax = 1.0                                         # the window contains a multiple of 2 pi
    else:
        cmax = max(math.cos(lo), math.cos(hi))
    tot = 0.0
    for q in range(8):
        a = lo + length * q / 8
        b = lo + length * (q + 1) / 8
        s = (a + b) / 2 + (b - a) / 2 * GLX
        tot += float((np.exp(k * (np.cos(s) - cmax)) * GLW).sum()) * (b - a) / 2
    return k * (cmax - 1) + math.log(tot)


def logsum(vals):
    mx = max(vals)
    return mx + math.log(sum(math.exp(v - mx) for v in vals))


def logU_arcs(ar, k):
    if not ar:
        return logwin(k, -np.pi, 2 * np.pi)
    return logsum([logwin(k, st, ln) for st, ln in gaps(ar)])


def U_arcs(ar, k):
    if not ar:
        return window(k, 0.0, 2 * np.pi)
    return sum(window(k, st, ln) for st, ln in gaps(ar))


def U_brute(t1, t2, m, k):
    """Uncovered weight in the s variable from the definition (grid in t, weight exp(2k(cos^2 t - 1)))."""
    u2 = (np.outer(CT, t1) + np.outer(ST, t2)) ** 2
    w = np.exp(2 * k * (CT ** 2 - 1))
    return float((w * (u2.max(axis=1) < m)).sum()) * (2 * np.pi / NT)


def g7(s, m):
    return math.acos(math.sqrt(m / (1 - s))) if s < 1 - m else 0.0


# ---------------------------------------------------------------- T2
w1, slack = 0.0, np.inf
for it in range(240):
    t1, t2, m = random_frame(it % 2)
    n = np.cross(t1, t2)
    formula = (2 / math.pi) * sum(g7(x * x, m) for x in n)
    slack = min(slack, 4 * math.acos(math.sqrt(m)) / math.pi - formula)
    if it < 80:
        u2 = (np.outer(CT, t1) + np.outer(ST, t2)) ** 2
        w1 = max(w1, abs(float((u2.max(axis=1) >= m).mean()) - formula))
report("T2a Lemma 7 formula vs brute force, 80 circles", w1 < 2e-4, f"max abs diff {w1:.2e}")
report("T2b Lemma 7 inequality, 240 cases", slack > -1e-12, f"min (reference - competitor) = {slack:.3e}")

# ---------------------------------------------------------------- T3
w3 = 0.0
for it in range(60):
    t1, t2, m = random_frame(it % 2)
    ar = arcs(t1, t2, m)
    for k in (0.0, 1.0, 4.0):
        a, b = U_arcs(ar, k), U_brute(t1, t2, m, k)
        w3 = max(w3, abs(a - b) / max(b, 1e-300) if b > 1e-6 else abs(a - b))
report("T3 Lemma 8 arcs vs brute-force uncovered weight, 180 cases", w3 < 2e-3, f"max relative diff {w3:.2e}")

# ---------------------------------------------------------------- T4, T6, T7
min_gap = np.inf
max_h = -np.inf
max_fold = -np.inf          # n <= 2: |S bar| - 2H
max_cov = -np.inf           # n = 3, 0 covered: d1 + d2 - 2H
max_unc = -np.inf           # n = 3, 0 uncovered: d_r + d_l - 4H
min_log = {0: np.inf, 1: np.inf, 2: np.inf, 3: np.inf}
cnt = {0: 0, 1: 0, 2: 0, 3: 0}
KS = (0.0, 0.25, 1.0, 4.0, 16.0, 64.0, 1024.0)          # k = kappa / 2
TWO_PI = 2 * np.pi


def fold_measure(ar):
    """Measure of the image of the union of arcs in R / pi Z (arcs have half-width < pi/2)."""
    iv = []
    for th, h in ar:
        lo = (th - h) % np.pi
        if lo + 2 * h <= np.pi:
            iv.append((lo, lo + 2 * h))
        else:
            iv.append((lo, np.pi))
            iv.append((0.0, lo + 2 * h - np.pi))
    iv.sort()
    tot, cur_lo, cur_hi = 0.0, None, None
    for lo, hi in iv:
        if cur_hi is None or lo > cur_hi:
            if cur_hi is not None:
                tot += cur_hi - cur_lo
            cur_lo, cur_hi = lo, hi
        else:
            cur_hi = max(cur_hi, hi)
    if cur_hi is not None:
        tot += cur_hi - cur_lo
    return tot


for it in range(6000):
    t1, t2, m = random_frame(it % 2)
    H = 2 * math.acos(math.sqrt(m))
    g0 = np.pi - 2 * H
    ar = arcs(t1, t2, m)
    n = len(ar)
    cnt[n] += 1
    for th, h in ar:
        max_h = max(max_h, h - H)
    if n >= 2:
        for st, ln in gaps(ar):
            min_gap = min(min_gap, ln - g0)
    if n <= 2:
        max_fold = max(max_fold, fold_measure(ar) - 2 * H)
    if n == 3:
        cov = [(th, h) for th, h in ar if min(th % TWO_PI, TWO_PI - th % TWO_PI) <= h]
        if cov:
            th, h = cov[0]
            thc = th if th <= np.pi else th - TWO_PI          # representative in [-h, h]
            max_cov = max(max_cov, (thc + h) + (h - thc) - 2 * H)
        else:
            pos = sorted((th % TWO_PI, h) for th, h in ar)    # arcs by centre in (0, 2 pi)
            (thr, hr), (thl, hl) = pos[0], pos[-1]            # first to the right / to the left of 0
            d_r = thr + hr
            d_l = TWO_PI - thl + hl
            max_unc = max(max_unc, d_r + d_l - 4 * H)
    if it < 2400:
        for k in KS:
            min_log[n] = min(min_log[n], logU_arcs(ar, k) - (math.log(2) + logwin(k, H, g0)))
report("T4a Lemma 8(i): h_l <= H", max_h <= 1e-12, f"max (h - H) = {max_h:.3e}")
report(f"T4b Lemma 10 (gap lemma), frames with >= 2 active axes ({cnt[2] + cnt[3]} frames)", min_gap > -1e-9,
       f"min (gap - g_0) = {min_gap:.3e}")
report(f"T6a case n <= 2: image in R/pi Z has measure <= 2H ({cnt[0] + cnt[1] + cnt[2]} frames)", max_fold < 1e-9,
       f"max (|S bar| - 2H) = {max_fold:.3e}")
report("T6b case n = 3, 0 covered: d_1 + d_2 <= 2H", max_cov < 1e-9, f"max = {max_cov:.3e}")
report("T6c case n = 3, 0 uncovered: d_r + d_l <= 4H", max_unc < 1e-9, f"max = {max_unc:.3e}")
for n in (0, 1, 2, 3):
    if min_log[n] < np.inf:
        report(f"T7 Proposition CAP, n = {n} active axes, kappa/2 in {KS}", min_log[n] > -1e-9,
               f"min log(U_tau / U_tau0) = {min_log[n]:.3e}")
print(f"[info] frames by number of active axes: {cnt}")

# ---------------------------------------------------------------- T5 (Lemma 11)
w = {"W1": np.inf, "W2": np.inf, "W3": np.inf, "W4": np.inf}
for _ in range(1500):
    k = float(rng.choice([0.0, 0.3, 2.0, 10.0, 50.0, 150.0]))
    H = rng.uniform(1e-3, np.pi / 2 - 1e-3)
    g0 = np.pi - 2 * H
    Phi = lambda d: window(k, d, g0)
    g = rng.uniform(0, TWO_PI)
    c1, c2 = sorted(rng.uniform(0, np.pi, size=2))
    a, b = window(k, c1 - g / 2, g), window(k, c2 - g / 2, g)
    w["W1"] = min(w["W1"], (a - b) / max(a, 1e-300))
    d1, d2 = sorted(rng.uniform(0, 2 * H, size=2))
    w["W2"] = min(w["W2"], (Phi(d1) - Phi(d2)) / Phi(d1))
    x = rng.uniform(0, H)
    w["W3"] = min(w["W3"], (Phi(H - x) + Phi(H + x) - 2 * Phi(H)) / Phi(H))
    e1 = rng.uniform(0, 2 * H)
    e2 = rng.uniform(0, 2 * H - e1)
    w["W4"] = min(w["W4"], (Phi(e1) + Phi(e2) - 2 * Phi(H)) / Phi(H))
for key in ("W1", "W2", "W3", "W4"):
    report(f"T5 Lemma 11 ({key}), 1500 random cases", w[key] > -1e-9, f"min relative slack {w[key]:.3e}")

print("FAILED:", FAIL if FAIL else "none")
sys.exit(1 if FAIL else 0)
