"""Floating-point sanity checks for the hand arguments added to PROOF.md in the
stage-4 sync of 2026-11-28 (status of everything here: numerical).

  U1-U5  Proposition E (Section 8.7): closure identity (8.3), the chain
         (1)-(4) and inequality (E.1) on random frames with two active axes;
         smallest case tau_0.
  V1-V4  Theorem B, Step 4, general N: commutator entries, bookkeeping identity,
         remainder bound of the second-order expansion, for N beyond the range
         of the certificates (B-comm, B-book: N <= 8).
  V5     Theorem B, Step 5: the bracket of g_i equals P(#{l != i} >= M), n = 9.

Run:  python check_sync.py > check_sync.log
No file is read; seeds are fixed.
"""
import math
import sys

import numpy as np

FAILED = []


def report(tag, ok, msg):
    print(("[ok] " if ok else "[FAIL] ") + tag + " " + msg)
    if not ok:
        FAILED.append(tag)


def random_frame(rng):
    q, _ = np.linalg.qr(rng.standard_normal((3, 3)))
    return q[:, 0], q[:, 1]


def frame_data(t1, t2):
    c = t1 + 1j * t2                      # c_l = sqrt(v_l) e^{i phi_l}
    v = np.abs(c) ** 2
    theta = 2.0 * np.angle(c)             # theta_l = 2 phi_l
    return c, v, theta


def dist_mod(x, period):
    r = math.fmod(x, period)
    if r < 0:
        r += period
    return min(r, period - r)


def check_prop_e():
    rng = np.random.default_rng(20261128)
    max_closure = 0.0
    n_two = 0
    worst = {"concave": -1e9, "gamma": -1e9, "beta": -1e9, "final": -1e9,
             "E1": -1e9, "centre": -1e9, "sin2": 0.0, "red1": 0.0, "union": -1e9}
    for _ in range(60000):
        t1, t2 = random_frame(rng)
        c, v, theta = frame_data(t1, t2)
        max_closure = max(max_closure, abs(np.sum(c ** 2)), abs(np.sum(v) - 2.0))
        m = 0.5 + 0.5 * rng.random() ** 2          # m in (1/2, 1), denser near 1/2
        if not (0.5 < m < 1.0):
            continue
        active = [l for l in range(3) if v[l] > m]
        if len(active) != 2:
            continue
        i, j = active
        k = 3 - i - j
        vk = v[k]
        n_two += 1
        rho0 = math.acos(math.sqrt(m))
        di = math.acos(math.sqrt(m / v[i]))
        dj = math.acos(math.sqrt(m / v[j]))
        cg = -math.cos(theta[i] - theta[j])
        gamma = math.acos(max(-1.0, min(1.0, cg)))
        x = (v[i] - v[j]) / 2.0
        mid = 1.0 - vk / 2.0
        alpha = math.acos(math.sqrt(m / mid))
        beta = math.asin(min(1.0, vk / (2.0 - vk)))
        s2 = (vk * vk - 4 * x * x) / (4 * (mid * mid - x * x))
        worst["sin2"] = max(worst["sin2"], abs(math.sin(gamma / 2) ** 2 - s2))
        worst["concave"] = max(worst["concave"], di + dj - 2 * alpha)
        worst["gamma"] = max(worst["gamma"], gamma / 2 - beta)
        worst["beta"] = max(worst["beta"], beta - 2 * rho0)
        worst["final"] = max(worst["final"], 2 * alpha + beta - 2 * rho0)
        worst["E1"] = max(worst["E1"], di + dj + gamma / 2 - 2 * rho0)
        p, q = 2 * m - 1, 2 * math.sqrt(m * (1 - m))
        worst["red1"] = max(worst["red1"], abs((2 - vk) * math.cos(2 * rho0 - beta)
                                               - (2 * p * math.sqrt(1 - vk) + q * vk)))
        d = dist_mod(theta[i] - theta[j], math.pi)
        worst["centre"] = max(worst["centre"], d - gamma)
        hi, hj, H = 2 * di, 2 * dj, 2 * rho0
        worst["union"] = max(worst["union"], max(2 * hi, 2 * hj, hi + hj + d) - 2 * H)
    tol = 1e-9
    report("U1", max_closure < 1e-12,
           "closure (8.3) and sum v_l = 2, 60000 random frames: max abs residual %.2e" % max_closure)
    report("U2", worst["sin2"] < 1e-9 and worst["red1"] < 1e-12,
           "formula for sin^2(gamma/2) and identity S2-red1, %d two-active frames: max abs diff %.2e, %.2e"
           % (n_two, worst["sin2"], worst["red1"]))
    report("U3", worst["concave"] < tol and worst["gamma"] < tol and worst["beta"] < tol
           and worst["final"] < tol,
           "steps (1)-(4): max(d_i+d_j-2alpha) = %.3e, max(gamma/2-beta) = %.3e, "
           "max(beta-2rho0) = %.3e, max(2alpha+beta-2rho0) = %.3e"
           % (worst["concave"], worst["gamma"], worst["beta"], worst["final"]))
    report("U4", worst["E1"] < tol and worst["centre"] < tol and worst["union"] < tol,
           "(E.1): max(delta_i+delta_j+gamma/2-2rho0) = %.3e; centre distance mod pi minus gamma: max %.3e; "
           "union bound minus 2H: max %.3e" % (worst["E1"], worst["centre"], worst["union"]))
    # smallest case: reference frame, equality in (E.1)
    t1, t2 = np.array([1.0, 0, 0]), np.array([0, 1.0, 0])
    c, v, theta = frame_data(t1, t2)
    m = 0.6
    rho0 = math.acos(math.sqrt(m))
    gamma = math.acos(-math.cos(theta[0] - theta[1]))
    lhs = 2 * math.acos(math.sqrt(m / 1.0)) + gamma / 2
    report("U5", abs(lhs - 2 * rho0) < 1e-12 and abs(v[2]) < 1e-15,
           "reference frame tau_0, m = 0.6: (E.1) holds with equality, lhs - 2rho0 = %.1e" % (lhs - 2 * rho0))


def expm(a):
    """Matrix exponential by scaling and squaring with a Taylor series."""
    nrm = np.linalg.norm(a, 2)
    s = max(0, int(math.ceil(math.log2(max(nrm, 1e-16)))) + 4)
    b = a / (2.0 ** s)
    out = np.eye(a.shape[0])
    term = np.eye(a.shape[0])
    for n in range(1, 30):
        term = term @ b / n
        out = out + term
    for _ in range(s):
        out = out @ out
    return out


def check_step4():
    rng = np.random.default_rng(7)
    w1 = w2 = w3 = 0.0
    worst_ratio = 0.0
    for n in (2, 3, 9, 12):
        for _ in range(40):
            b = rng.standard_normal((n, n))
            a = (b - b.T) * rng.choice([0.02, 0.1, 0.4])
            sig = rng.random(n) * 3 + 0.1
            g = rng.standard_normal(n)
            S = np.diag(sig)
            v1 = a @ S - S @ a
            v2 = 0.5 * (a @ v1 - v1 @ a)
            pred1 = a * (sig[None, :] - sig[:, None])
            pred2 = np.array([sum(a[l, k] ** 2 * (sig[k] - sig[l]) for k in range(n)) for l in range(n)])
            w1 = max(w1, np.max(np.abs(v1 - pred1)))
            w2 = max(w2, np.max(np.abs(np.diag(v2) - pred2)))
            lhs = float(np.dot(g, pred2))
            rhs = sum(a[i, j] ** 2 * (sig[i] - sig[j]) * (g[j] - g[i])
                      for i in range(n) for j in range(i + 1, n))
            w3 = max(w3, abs(lhs - rhs))
            ea = expm(a)
            rem = np.linalg.norm(ea @ S @ ea.T - (S + v1 + v2), 2)
            na = np.linalg.norm(a, 2)
            bound = (2 * na) ** 3 * np.max(sig) / 6.0
            worst_ratio = max(worst_ratio, rem / bound)
    report("V1", w1 < 1e-12, "[A,Sigma]_ij = a_ij(sigma_j - sigma_i), N in (2,3,9,12): max abs diff %.2e" % w1)
    report("V2", w2 < 1e-12, "(1/2)[A,[A,Sigma]]_ll = sum_k a_lk^2(sigma_k - sigma_l): max abs diff %.2e" % w2)
    report("V3", w3 < 1e-10, "bookkeeping identity (pair (l,k) with (k,l)): max abs diff %.2e" % w3)
    report("V4", worst_ratio <= 1.0 + 1e-9,
           "operator norm of the remainder R_3 of (4b) / bound (2|A|)^3 |Sigma| / 6: max ratio %.4f" % worst_ratio)


def poisson_binomial(ps):
    dist = [1.0]
    for p in ps:
        new = [0.0] * (len(dist) + 1)
        for k, w in enumerate(dist):
            new[k] += w * (1 - p)
            new[k + 1] += w * p
        dist = new
    return dist


def check_step5():
    rng = np.random.default_rng(11)
    worst = 0.0
    for _ in range(200):
        n = 9                                   # number of indices other than i, j
        ps = list(rng.random(n))
        pj = rng.random()
        dk = poisson_binomial(ps)               # law of K_t
        dfull = poisson_binomial(ps + [pj])     # law of #{l != i : Y_l^2 > t}
        for M in range(1, n + 2):
            lhs = sum(dk[M:]) + pj * (dk[M - 1] if M - 1 < len(dk) else 0.0)
            rhs = sum(dfull[M:])
            worst = max(worst, abs(lhs - rhs))
    report("V5", worst < 1e-12,
           "P(K>=M) + p_j P(K=M-1) = P(#{l != i} >= M), n = 9, 200 random laws, all M: max abs diff %.2e" % worst)


if __name__ == "__main__":
    print("# check_sync.py; python %s; numpy %s" % (sys.version.split()[0], np.__version__))
    check_prop_e()
    check_step4()
    check_step5()
    print("FAILED: " + (", ".join(FAILED) if FAILED else "none"))
    sys.exit(1 if FAILED else 0)
