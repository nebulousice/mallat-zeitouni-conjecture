"""CERT-Q, method 1 (primary): rigorous Arb enclosures of the second variation Q_ij of
PROOF.md Section 7, formulas (B.1)-(B.2), with rigorous tail bounds (PROOF.md Section 10, item 1).

  Q_ij = (s_i - s_j)(g_j - g_i) + 2 (s_i - s_j)^2 h_ij
  g_l  = int_0^inf q_l(t) P(#{m != l : Y_m^2 > t} >= M) dt
  h_ij = int_0^inf q_i(t) q_j(t) P(K^{ij}_t = M - 1) dt,   K^{ij}_t = #{m not in {i,j}: Y_m^2 > t}

(the bracket of g_l in (B.2) is P(K>=M) + p_j P(K=M-1) = P(#{m != l: Y_m^2>t} >= M), an identity
certified separately in ids.py, item B5a). Substitution t = u^2 (all integrands entire in u):
  q_l dt      = 2 u^2 s_l^{-3/2} phi(u/sqrt(s_l)) du
  q_i q_j dt  = 2 u^3 (s_i s_j)^{-3/2} phi(u/sqrt(s_i)) phi(u/sqrt(s_j)) du
  p_l         = erfc(u / sqrt(2 s_l)).
Integration: acb.integral (Petras-type rigorous quadrature) on [0, sqrt(T)], T = 300 max(s).
Tails beyond T (rigorous, see PROOF.md Section 10):
  g_l : [0, erfc(sqrt(T/(2 s_l))) + 2 sqrt(T/s_l) phi(sqrt(T/s_l))]
  h_ij: [0, (2 pi)^{-1} (s_i s_j)^{-3/2} (T/c + 1/c^2) e^{-cT}],  c = (1/s_i + 1/s_j)/2.
Pass criteria: s_i != s_j  =>  the whole ball of Q_ij is > 0;  s_i == s_j  =>  Q_ij = 0 exactly
(exact rational zero prefactor). Output: one TSV row per (family, N, M, i, j) for certq_compare.py.
Usage: python certq.py OUT.tsv [Nmax]
"""
import sys, time, random
from fractions import Fraction as Fr
from flint import arb, acb, ctx, fmpq

ctx.prec = 128

def families(Nmax):
    fam = {}
    for N in range(2, Nmax + 1):
        fam[('desc', N)] = [Fr(N - k) for k in range(N)]
        fam[('pow2', N)] = [Fr(1, 2 ** k) for k in range(N)]
        fam[('near1', N)] = [1 + Fr(N - k, 1000) for k in range(N)]
        fam[('pow10', N)] = [Fr(1, 10 ** k) for k in range(N)]
        if N >= 3:
            fam[('tie', N)] = [Fr(3), Fr(3)] + [Fr(2)] * (N - 3) + [Fr(1)]
        rng = random.Random(1000 * N + 20261128)
        fam[('rand', N)] = [Fr(rng.randint(1, 1000), rng.randint(1, 100)) for _ in range(N)]
    return fam

def A(x):  # exact rational -> arb ball
    return arb(fmpq(x.numerator, x.denominator))

INV_SQRT_2PI = 1 / (2 * arb.pi()).sqrt()

def pb_dist(ps):
    """Poisson-binomial law of a sum of independent Bernoulli(p) (acb entries)."""
    d = [acb(1)]
    for p in ps:
        nd = [acb(0)] * (len(d) + 1)
        for k, v in enumerate(d):
            nd[k] = nd[k] + v * (1 - p)
            nd[k + 1] = nd[k + 1] + v * p
        d = nd
    return d

def run(out_path, Nmax):
    fam = families(Nmax)
    rows = []
    nfail = 0
    t0 = time.time()
    tol = arb(2) ** -110
    for (fname, N), sig in fam.items():
        S = [A(s) for s in sig]
        smax = max(sig)
        T = A(300 * smax)
        U = T.sqrt()
        sq2s = [(2 * s).sqrt() for s in S]
        sqs = [s.sqrt() for s in S]
        s32 = [s ** arb(fmpq(-3, 2)) for s in S]
        def p_of(u, l):
            return (u / sq2s[l]).erfc()
        def phi(z):
            return (-(z * z) / 2).exp() * INV_SQRT_2PI
        for M in range(1, N):
            g = []
            for l in range(N):
                others = [m for m in range(N) if m != l]
                def f(u, analytic, l=l, others=others):
                    d = pb_dist([p_of(u, m) for m in others])
                    tail = sum(d[M:], acb(0))
                    return 2 * u * u * s32[l] * phi(u / sqs[l]) * tail
                I = acb.integral(f, 0, U, rel_tol=tol, abs_tol=tol).real
                x = (T / S[l]).sqrt()
                tb = (T / (2 * S[l])).sqrt().erfc() + 2 * x * phi(acb(x)).real
                g.append(I + arb(tb / 2, tb / 2))
            for i in range(N):
                for j in range(i + 1, N):
                    key = (fname, N, M, i + 1, j + 1)
                    sstr = ','.join(str(s) for s in sig)
                    if sig[i] == sig[j]:
                        rows.append((*key, sstr, 'EXACT0', '0', '0', 'PASS'))
                        continue
                    others = [m for m in range(N) if m not in (i, j)]
                    def fh(u, analytic, i=i, j=j, others=others):
                        d = pb_dist([p_of(u, m) for m in others])
                        pm = d[M - 1] if M - 1 < len(d) else acb(0)
                        return 2 * u ** 3 * s32[i] * s32[j] * phi(u / sqs[i]) * phi(u / sqs[j]) * pm
                    Ih = acb.integral(fh, 0, U, rel_tol=tol, abs_tol=tol).real
                    c = (1 / S[i] + 1 / S[j]) / 2
                    th = INV_SQRT_2PI ** 2 * s32[i] * s32[j] * (T / c + 1 / c ** 2) * (-c * T).exp()
                    h = Ih + arb(th / 2, th / 2)
                    ds = S[i] - S[j]
                    Q = ds * (g[j] - g[i]) + 2 * ds * ds * h
                    ok = bool(Q > 0)
                    nfail += (not ok)
                    rows.append((*key, sstr, 'BALL', Q.mid().str(40, radius=False), Q.rad().str(5, radius=False), 'PASS' if ok else 'FAIL'))
        print(f'{fname:6s} N={N}: done, elapsed {time.time() - t0:8.1f} s', flush=True)
    with open(out_path, 'w') as fh_:
        fh_.write('family\tN\tM\ti\tj\tsigma\tkind\tQ_mid\tQ_rad\tverdict\n')
        for r in rows:
            fh_.write('\t'.join(str(x) for x in r) + '\n')
    nz = sum(1 for r in rows if r[6] == 'EXACT0')
    nb = len(rows) - nz
    mins = min((arb(r[7]) for r in rows if r[6] == 'BALL'), key=lambda a: float(a.mid()))
    maxrel = max(float(arb(r[8]) / abs(arb(r[7]))) for r in rows if r[6] == 'BALL')
    print(f'rows: {len(rows)} ({nb} with s_i != s_j, {nz} exact zeros); failures: {nfail}')
    print(f'smallest Q_ij (midpoint) over rows with s_i != s_j: {mins.mid().str(12, radius=False)}')
    print(f'largest relative radius rad/|mid|: {maxrel:.3e}')
    print('RESULT: PASS' if nfail == 0 else 'RESULT: FAIL')

if __name__ == '__main__':
    run(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 8)
