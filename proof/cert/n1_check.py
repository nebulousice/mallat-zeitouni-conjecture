"""N1 provenance check for an LF-normalized rerun of run_cert.sh.
Usage: python n1_check.py <new_dir> <old_dir> <commit>
For every <id>.out in <new_dir>:
  - the '# commit:' line names <commit> with 0 uncommitted files under cert/;
  - the '# script sha256:' equals sha256 of `git show <commit>:targets/mallat-zeitouni/cert/<script>` (the LF blob);
  - the last line is 'FINAL: PASS';
  - the body (lines not starting with '#') equals the body of <old_dir>/<id>.out after removing carriage returns,
    with elapsed-time values masked ('elapsed <t> s').
Also: <new_dir>/certq.tsv and certq_x.tsv equal the old ones after removing carriage returns (a missing file is reported).
Carriage returns (Python text-mode output on Windows) are counted and reported, and removed before every comparison.
"""
import hashlib, os, re, subprocess, sys

new, old, commit = sys.argv[1], sys.argv[2], sys.argv[3]
PFX = 'targets/mallat-zeitouni/cert/'
bad = []
def body(path):
    with open(path, 'rb') as fh:
        lines = fh.read().decode('utf-8').replace('\r', '').split('\n')
    return [re.sub(r'elapsed\s+[0-9.]+ s', 'elapsed <t> s', ln) for ln in lines if ln and not ln.startswith('#')]
outs = sorted(f for f in os.listdir(new) if f.endswith('.out'))
for f in outs:
    p = os.path.join(new, f)
    raw = open(p, 'rb').read().decode('utf-8')
    ncr = raw.count('\r')   # Python text-mode stdout on Windows writes CRLF; git (eol=lf) stores LF; compared CR-free
    txt = raw.replace('\r', '')
    hdr = {ln.split(':', 1)[0]: ln.split(':', 1)[1].strip() for ln in txt.split('\n') if ln.startswith('# ') and ':' in ln}
    cm = hdr.get('# commit', '')
    if not cm.startswith(commit) or '(uncommitted files under cert/: 0)' not in cm:
        bad.append(f'{f}: commit line {cm!r}')
    script = hdr.get('# command', '').split()[1]
    blob = subprocess.run(['git', 'show', f'{commit}:{PFX}{script}'], capture_output=True).stdout
    want = hashlib.sha256(blob).hexdigest()
    got = hdr.get('# script sha256', '')
    if got != want:
        bad.append(f'{f}: script sha256 {got} != blob {want}')
    last = [ln for ln in txt.split('\n') if ln][-1]
    if last != 'FINAL: PASS':
        bad.append(f'{f}: last line {last!r}')
    op = os.path.join(old, f)
    if not os.path.exists(op):
        bad.append(f'{f}: no old output')
        status = 'no old'
    else:
        b1, b0 = body(p), body(op)
        if b1 == b0:
            status = 'body identical'
        else:
            diffs = [(i, x, y) for i, (x, y) in enumerate(zip(b1, b0)) if x != y]
            status = f'body differs: {len(diffs)} lines, lengths {len(b1)}/{len(b0)}'
            for i, x, y in diffs[:10]:
                print(f'  {f} line {i}: new {x!r} | old {y!r}')
            bad.append(f'{f}: {status}')
    print(f'{f:<16} script {script:<18} sha256 {got[:16]}.. blob-match {got == want}  last {last!r}  CR {ncr}  {status}')
for t in ['certq.tsv', 'certq_x.tsv']:
    pn, po = os.path.join(new, t), os.path.join(old, t)
    if not os.path.exists(pn):
        print(f'{t:<16} not produced in {new}'); bad.append(f'{t}: missing'); continue
    a = open(pn, 'rb').read().replace(b'\r', b''); b = open(po, 'rb').read().replace(b'\r', b'')
    same = a == b
    print(f'{t:<16} sha256 (LF) {hashlib.sha256(a).hexdigest()}  identical to old (CR removed on both sides): {same}')
    if not same: bad.append(f'{t}: differs')
for x in bad:
    print('MISMATCH', x)
print('RESULT: PASS' if not bad else f'RESULT: FAIL ({len(bad)})')
