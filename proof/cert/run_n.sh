#!/usr/bin/env bash
# Run the N-series certificates (N2-N5: certn.py, certn_x.py, compared by compare_ids.py) and archive them
# into a dated folder. Usage (from any directory inside a checkout):
#   bash targets/mallat-zeitouni/cert/run_n.sh [outdir]      (default: out/<UTC date>-N2N5, relative to cert/)
# Each output records: command, UTC date, HEAD commit, the number of uncommitted files under cert/, the sha256 of the
# script as an LF file and its git blob id (git hash-object, comparable with `git ls-tree HEAD`), tool versions.
set -u
ROOT=$(git rev-parse --show-toplevel)
cd "$ROOT/targets/mallat-zeitouni/cert" || exit 2
export OMP_NUM_THREADS=1 PYTHONHASHSEED=0
PY=${PY:-python}
OUT=${1:-out/$(date -u +%Y-%m-%d)-N2N5}
if [ -e "$OUT" ]; then echo "refusing to overwrite $OUT"; exit 3; fi
mkdir -p "$OUT"
COMMIT=$(git rev-parse HEAD)
DIRTY=$(git status --porcelain -- . | wc -l | tr -d ' ')
VERS=$($PY -c "import sys, platform, flint, mpmath, sympy; print('python', sys.version.split()[0], '| python-flint', flint.__version__, '| mpmath', mpmath.__version__, '| sympy', sympy.__version__, '| platform', platform.platform())")
lfsha() { tr -d '\r' < "$1" | sha256sum | cut -c1-64; }
run() {  # run <id> <command...>
  local id=$1; shift
  local out="$OUT/$id.out" t0 t1 rc
  t0=$(date +%s)
  {
    echo "# certificate: $id"
    echo "# command: $*   (cwd: targets/mallat-zeitouni/cert)"
    echo "# date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "# commit: $COMMIT (uncommitted files under cert/: $DIRTY)"
    echo "# script sha256 (LF): $(lfsha "$2")"
    echo "# script git blob: $(tr -d '\r' < "$2" | git hash-object --stdin)"
    echo "# versions: $VERS"
    echo "# OMP_NUM_THREADS=$OMP_NUM_THREADS"
  } > "$out"
  "$@" >> "$out" 2>&1
  rc=$?
  t1=$(date +%s)
  echo "# exit code: $rc; runtime: $((t1 - t0)) s" >> "$out"
  if [ $rc -eq 0 ] && grep -q '^RESULT: PASS' "$out"; then echo "FINAL: PASS" >> "$out"; else echo "FINAL: FAIL" >> "$out"; fi
  echo "$id: $(tail -n 1 "$out") ($((t1 - t0)) s)"
}
run certn   $PY certn.py
run certn_x $PY certn_x.py
run certn_cmp $PY compare_ids.py "$OUT/certn.out" "$OUT/certn_x.out"
grep -H '^FINAL' "$OUT"/*.out
