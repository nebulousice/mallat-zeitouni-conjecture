#!/usr/bin/env bash
# Run every mallat-zeitouni certificate and archive its output with tool versions.
# Usage (from any directory inside a checkout):  bash targets/mallat-zeitouni/cert/run_cert.sh
# At most two heavy processes run at once (certq_x.py in the background, everything else in sequence).
set -u
ROOT=$(git rev-parse --show-toplevel)
cd "$ROOT/targets/mallat-zeitouni/cert" || exit 2
export OMP_NUM_THREADS=1 PYTHONHASHSEED=0
PY=${PY:-python}
COMMIT=$(git rev-parse HEAD)
DIRTY=$(git status --porcelain -- . | wc -l | tr -d ' ')
VERS=$($PY -c "import sys, platform, flint, mpmath, sympy; print('python', sys.version.split()[0], '| python-flint', flint.__version__, '| mpmath', mpmath.__version__, '| sympy', sympy.__version__, '| platform', platform.platform())")
{ echo "date $(date -u +%Y-%m-%dT%H:%M:%SZ)"; echo "commit $COMMIT"; echo "$VERS"; } > VERSIONS.txt

run() {  # run <id> <command...> ; writes <id>.out
  local id=$1; shift
  local out="$id.out" t0 t1 rc
  t0=$(date +%s)
  {
    echo "# certificate: $id"
    echo "# command: $*   (cwd: targets/mallat-zeitouni/cert)"
    echo "# date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo "# commit: $COMMIT (uncommitted files under cert/: $DIRTY)"
    echo "# script sha256: $(sha256sum "$2" | cut -c1-64)"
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

run certq_x $PY certq_x.py certq_x.tsv 8 &
BG=$!
run certq  $PY certq.py  certq.tsv 8
run ids    $PY ids.py
run ids_x  $PY ids_x.py
run certc  $PY certc.py
run certc_x $PY certc_x.py
run certs2 $PY certs2.py
run certs2_x $PY certs2_x.py
wait $BG
run ids_cmp    $PY compare_ids.py ids.out ids_x.out
run certc_cmp  $PY compare_ids.py certc.out certc_x.out
run certs2_cmp $PY compare_ids.py certs2.out certs2_x.out
run certq_cmp  $PY certq_compare.py certq.tsv certq_x.tsv
grep -H '^FINAL' ./*.out
