import re, sys, os, hashlib
W = sys.argv[1]          # writer's scratch run
P = sys.argv[2]          # proof/cert folder
N1 = os.path.join(P, 'out', '2026-11-28-N1-dbdd8d6')
K10 = os.path.join(P, 'out', '2026-11-28-K10-b67b81e')
R4 = os.path.join(P, 'out', '2026-11-28-N2N5-r4')

def body(path):
    with open(path, 'rb') as f:
        t = f.read().decode('utf-8').replace('\r', '')
    out = []
    for line in t.split('\n'):
        if line.startswith('#') or line.startswith('FINAL:'):
            continue
        line = re.sub(r'elapsed\s+[0-9.]+ s', 'elapsed X s', line)
        line = re.sub(r'\(\s*[0-9.]+ s\)', '(X s)', line)
        line = re.sub(r'out/[0-9A-Za-z_.\-]+/', 'out/DIR/', line)
        line = re.sub(r'[A-Za-z]:[\\/][^ ]*|/c/[^ ]*', 'PATH', line)
        out.append(line)
    return out

def last(path):
    with open(path, 'rb') as f:
        lines = [l for l in f.read().decode('utf-8').replace('\r', '').split('\n') if l.strip()]
    return lines[-1] if lines else ''

pairs = [(n, os.path.join(K10 if n == 'certc_x.out' else N1, n)) for n in
         ['ids.out', 'ids_x.out', 'ids_cmp.out', 'certc.out', 'certc_x.out', 'certc_cmp.out',
          'certs2.out', 'certs2_x.out', 'certs2_cmp.out', 'certq.out', 'certq_x.out', 'certq_cmp.out']]
pairs += [(n, os.path.join(R4, n)) for n in ['certn.out', 'certn_x.out', 'certn_cmp.out']]
bad = 0
for n, ref in pairs:
    a, b = body(os.path.join(W, n)), body(ref)
    diff = [(i, x, y) for i, (x, y) in enumerate(zip(a, b)) if x != y]
    same = (len(a) == len(b)) and not diff
    if not same:
        bad += 1
    print('%-14s last=%-12r vs %-40s %s' % (n, last(os.path.join(W, n)), os.path.relpath(ref, P),
          'body identical' if same else 'DIFF %d lines (len %d/%d)' % (len(diff), len(a), len(b))))
    for i, x, y in diff[:3]:
        print('    new:', x[:160]); print('    old:', y[:160])
for t in ['certq.tsv', 'certq_x.tsv']:
    a = open(os.path.join(W, t), 'rb').read().replace(b'\r', b'')
    b = open(os.path.join(N1, t), 'rb').read().replace(b'\r', b'')
    print(t, 'identical to N1 (CR removed):', a == b, hashlib.sha256(a).hexdigest()[:16])
print('MISMATCHES:', bad)
