"""CERT-Q comparison: every row of certq.py (Arb ball) must intersect the certq_x.py value
[Q - err_est, Q + err_est]; inputs (family, N, M, i, j, exact sigma) must coincide; exact zeros
must coincide. Uses exact decimal-rational arithmetic (fractions) on the printed digits.
Usage: python certq_compare.py certq.tsv certq_x.tsv
"""
import sys
from fractions import Fraction

def load(p):
    with open(p) as f:
        head = f.readline()
        return {tuple(r[:5]): r for r in (l.rstrip('\n').split('\t') for l in f)}

a, b = load(sys.argv[1]), load(sys.argv[2])
bad = []
if set(a) != set(b):
    bad.append(('key sets differ', len(set(a) ^ set(b))))
maxrel = Fraction(0)
n = 0
for k in sorted(set(a) & set(b)):
    ra, rb = a[k], b[k]
    if ra[5] != rb[5]:
        bad.append((k, 'sigma differs'))
        continue
    if ra[6] == 'EXACT0' or rb[6] == 'EXACT0':
        if not (ra[6] == 'EXACT0' and rb[6] == 'EXACT0'):
            bad.append((k, 'exact-zero mismatch'))
        continue
    qa, rada = Fraction(ra[7]), Fraction(ra[8])
    qb, eb = Fraction(rb[7]), Fraction(rb[8])
    n += 1
    if abs(qa - qb) > rada + eb:
        bad.append((k, 'no intersection', ra[7], rb[7]))
    if ra[9] != 'PASS':
        bad.append((k, 'method-1 verdict ' + ra[9]))
    maxrel = max(maxrel, abs(qa - qb) / abs(qa))
print(f'rows compared: {len(set(a) & set(b))} ({n} enclosure comparisons)')
print(f'max relative difference |Q1 - Q2| / |Q1|: {float(maxrel):.3e}')
for x in bad[:20]:
    print('MISMATCH', x)
print('RESULT: PASS' if not bad else f'RESULT: FAIL ({len(bad)} problems)')
