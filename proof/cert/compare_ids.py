"""Compare a primary identity certificate output with its cross-check output: every check id printed by the
primary must be printed by the cross-check, and both must say PASS. Extra cross-check ids are listed.
Usage: python compare_ids.py primary.out crosscheck.out
"""
import re, sys

def ids(path):
    out = {}
    for line in open(path, encoding='utf-8'):
        mt = re.match(r'^(\S+)\s+(PASS|FAIL)\b', line)
        if mt and not line.startswith(('RESULT', 'FINAL')):
            out[mt.group(1)] = out.get(mt.group(1), True) and mt.group(2) == 'PASS'
    return out

a, b = ids(sys.argv[1]), ids(sys.argv[2])
bad = []
for k in a:
    if k not in b:
        bad.append(f'{k}: missing in cross-check')
    elif not (a[k] and b[k]):
        bad.append(f'{k}: primary {"PASS" if a[k] else "FAIL"}, cross-check {"PASS" if b[k] else "FAIL"}')
print(f'primary ids: {len(a)}; cross-check ids: {len(b)}; extra cross-check ids: {sorted(set(b) - set(a))}')
for x in bad:
    print('MISMATCH', x)
print('RESULT: PASS' if not bad else f'RESULT: FAIL ({len(bad)})')
