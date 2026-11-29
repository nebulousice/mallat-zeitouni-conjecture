"""CERT-Q, method 2 (independent cross-check): Proposition B2 of PROOF.md Section 7,
    Q_ij = (s_i - s_j) [P(j in S) - P(i in S)],
    P(i in S) = int_0^inf f_i(t) [P(K_t >= M) + Qbar_j(t) P(K_t = M-1)] dt,
with V_i = s_i chi^2_3 (density f_i), Qbar_j(t) = P(s_j chi^2_3 > t), K_t = #{l not in {i,j}: Y_l^2 > t}.
Different library (mpmath, 34 digits), different formula (B2 instead of (B.1)-(B.2)), different
special functions (regularized incomplete gamma for every tail probability, gamma-function density
for chi^2_3), different quadrature (composite Gauss-Legendre on panels at the scales sqrt(s_l) 2^k,
error estimated by comparing 48-node and 96-node rules), one pass per spectrum for all M and pairs.
For N = 2 the closed form of Remark 7.1 is evaluated as a third value.
Not rigorous by itself: it reproduces the Arb enclosures of certq.py (comparison in certq_compare.py).
Usage: python certq_x.py OUT.tsv [Nmax]
"""
import sys, time, random
from fractions import Fraction
import mpmath as mp
from mpmath.calculus.quadrature import GaussLegendre

mp.mp.dps = 34

def spectra(Nmax):
    out = []
    for N in range(2, Nmax + 1):
        out.append(('desc', N, [Fraction(N - k) for k in range(N)]))
        out.append(('pow2', N, [Fraction(1, 2 ** k) for k in range(N)]))
        out.append(('near1', N, [1 + Fraction(N - k, 1000) for k in range(N)]))
        out.append(('pow10', N, [Fraction(1, 10 ** k) for k in range(N)]))
        if N >= 3:
            out.append(('tie', N, [Fraction(3), Fraction(3)] + [Fraction(2)] * (N - 3) + [Fraction(1)]))
        r = random.Random(1000 * N + 20261128)
        out.append(('rand', N, [Fraction(r.randint(1, 1000), r.randint(1, 100)) for _ in range(N)]))
    return out

GL = GaussLegendre(mp.mp)
RULES = {deg: GL.calc_nodes(deg, mp.mp.prec + 20) for deg in (5, 6)}  # 48 and 96 nodes on [-1,1]

def panels(sig):
    pts = {mp.mpf(0)}
    smax = max(sig)
    for s in sig:
        r = mp.sqrt(mp.mpf(s.numerator) / s.denominator)
        for k in range(-4, 6):
            pts.add(r * mp.mpf(2) ** k)
    rmax = mp.sqrt(mp.mpf(smax.numerator) / smax.denominator)
    upper = 20 * rmax  # t up to 400 s_max; the integrands are below e^{-190} there
    x = 32 * rmax
    pts = sorted(p for p in pts if p < upper)
    x = pts[-1]
    while x < upper:
        x = min(x + rmax, upper)
        pts.append(x)
    return pts

def chi3_density(t, s):  # density of s * chi^2_3 at t
    x = t / s
    return mp.sqrt(x) * mp.exp(-x / 2) / (mp.mpf(2) ** mp.mpf(1.5) * mp.gamma(mp.mpf(1.5))) / s

def integrate_all(sig, deg):
    N = len(sig)
    sv = [mp.mpf(s.numerator) / s.denominator for s in sig]
    pts = panels(sig)
    # acc[(i,j)][M] = P(i in S) for V_j competitor; ordered pairs
    acc = {(i, j): [mp.mpf(0)] * N for i in range(N) for j in range(N) if i != j}
    for a, b in zip(pts[:-1], pts[1:]):
        half = (b - a) / 2
        mid = (a + b) / 2
        for (x0, w0) in RULES[deg]:
            u = mid + half * x0
            w = w0 * half
            t = u * u
            p = [mp.gammainc(mp.mpf(0.5), t / (2 * s), mp.inf, regularized=True) for s in sv]  # P(Y^2 > t)
            Qb = [mp.gammainc(mp.mpf(1.5), t / (2 * s), mp.inf, regularized=True) for s in sv]  # P(s chi^2_3 > t)
            f = [chi3_density(t, s) * 2 * u for s in sv]  # density in u (dt = 2u du)
            for i in range(N):
                for j in range(i + 1, N):
                    d = [mp.mpf(1)]
                    for l in range(N):
                        if l == i or l == j:
                            continue
                        nd = [mp.mpf(0)] * (len(d) + 1)
                        for k, v in enumerate(d):
                            nd[k] += v * (1 - p[l])
                            nd[k + 1] += v * p[l]
                        d = nd
                    ge = [mp.mpf(0)] * (N + 1)  # ge[M] = P(K >= M)
                    for k in range(len(d) - 1, -1, -1):
                        ge[k] = ge[k + 1] + d[k]
                    for M in range(1, N):
                        eq = d[M - 1] if M - 1 < len(d) else mp.mpf(0)
                        acc[(i, j)][M] += w * f[i] * (ge[M] + Qb[j] * eq)
                        acc[(j, i)][M] += w * f[j] * (ge[M] + Qb[i] * eq)
    return acc

def main(out_path, Nmax):
    t0 = time.time()
    lines = []
    worst_err_rel = mp.mpf(0)
    n2max = mp.mpf(0)
    for fam, N, sig in spectra(Nmax):
        A5 = integrate_all(sig, 5)
        A6 = integrate_all(sig, 6)
        sv = [mp.mpf(s.numerator) / s.denominator for s in sig]
        for M in range(1, N):
            for i in range(N):
                for j in range(i + 1, N):
                    sstr = ','.join(str(s) for s in sig)
                    if sig[i] == sig[j]:
                        lines.append((fam, N, M, i + 1, j + 1, sstr, 'EXACT0', '0', '0'))
                        continue
                    ds = sv[i] - sv[j]
                    q6 = ds * (A6[(j, i)][M] - A6[(i, j)][M])
                    q5 = ds * (A5[(j, i)][M] - A5[(i, j)][M])
                    err = abs(q6 - q5) * 10 + abs(q6) * mp.mpf(10) ** -30 + mp.mpf(10) ** -40
                    worst_err_rel = max(worst_err_rel, err / abs(q6))
                    if N == 2:
                        s1, s2 = sv
                        cf = 2 / mp.pi * (s1 - s2) * (mp.atan(mp.sqrt(s1 / s2)) - mp.atan(mp.sqrt(s2 / s1))) \
                            + 4 / mp.pi * (s1 - s2) ** 2 * mp.sqrt(s1 * s2) / (s1 + s2) ** 2
                        n2max = max(n2max, abs(cf - q6) / abs(cf))
                    lines.append((fam, N, M, i + 1, j + 1, sstr, 'VAL', mp.nstr(q6, 32), mp.nstr(err, 5)))
        print(f'{fam:6s} N={N}: done, elapsed {time.time() - t0:8.1f} s', flush=True)
    with open(out_path, 'w') as fh:
        fh.write('family\tN\tM\ti\tj\tsigma\tkind\tQ\terr_est\n')
        for r in lines:
            fh.write('\t'.join(str(x) for x in r) + '\n')
    vals = [mp.mpf(r[7]) for r in lines if r[6] == 'VAL']
    npos = sum(1 for v in vals if v > 0)
    print(f'rows: {len(lines)}; nonzero-prefactor rows: {len(vals)}, of which positive: {npos}')
    print(f'largest relative error estimate: {mp.nstr(worst_err_rel, 3)}')
    print(f'N = 2: max relative difference B2 vs closed form of Remark 7.1: {mp.nstr(n2max, 3)}')
    ok = npos == len(vals) and n2max < mp.mpf(10) ** -25 and worst_err_rel < mp.mpf(10) ** -12
    print('RESULT: PASS' if ok else 'RESULT: FAIL')

if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 8)
