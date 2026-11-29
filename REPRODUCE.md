# Reproducing the computations and the paper

No proof in the paper depends on a computation. The commands below rerun the certificate scripts (classes C and P and the table of $Q_{ij}$), the floating-point checks of small cases, the convention check against the source, and the LaTeX build. All paths are relative to the root of this folder.

## 0. Get a byte-exact copy

Clone with line-ending conversion switched off, so that the archived scripts and outputs keep their exact bytes and recorded SHA-256 values:

```bash
git -c core.autocrlf=false clone <URL-of-this-repository> mz
cd mz
git config core.autocrlf false
```

`.gitattributes` marks `proof/**`, `reruns/**` and `paper.tex` as `-text` (no line-ending conversion), so `paper.tex` keeps its LF line ends and the SHA-256 recorded in Section 5. Some archived outputs (`proof/cert/out/2026-11-28-K10-b67b81e/`, and the rerun of 2026-11-29 in `proof/final-gate/`) have CRLF line ends by design.

## 1. Versions

| Tool | Version used | Where recorded |
| --- | --- | --- |
| Python | 3.12.10 | every output header; `proof/cert/VERSIONS.txt` |
| python-flint (Arb) | 0.7.1 | same |
| mpmath | 1.3.0 | same |
| sympy | 1.14.0 | same |
| numpy | 2.5.5 | `proof/scripts/out/VERSIONS.txt`, `proof/prover/versions.txt` |
| scipy | 1.18.1 | `proof/scripts/out/VERSIONS.txt` (convention check only) |
| OS | Windows 11 (10.0.26200) | output headers |
| Tectonic | the build used `tectonic -X compile` | Section 5 below |

```bash
python -m pip install "python-flint==0.7.1" "mpmath==1.3.0" "sympy==1.14.0" "numpy==2.5.5" "scipy==1.18.1"
```

## 2. Certificates, standalone (recommended; works in this folder)

Run the scripts in an empty scratch directory, never in `proof/cert/`, so that the archived outputs are not overwritten and a stale `.tsv` cannot make a comparison pass.

```bash
W=$(mktemp -d)
cp proof/cert/*.py "$W"/
cd "$W"
export OMP_NUM_THREADS=1 PYTHONHASHSEED=0
python certq_x.py certq_x.tsv 8 > certq_x.out 2>&1 &   # the long run; see runtimes
python certq.py certq.tsv 8 > certq.out 2>&1
for s in ids ids_x certc certc_x certs2 certs2_x certn certn_x; do python $s.py > $s.out 2>&1; done
python compare_ids.py ids.out ids_x.out       > ids_cmp.out    2>&1
python compare_ids.py certc.out certc_x.out   > certc_cmp.out  2>&1
python compare_ids.py certs2.out certs2_x.out > certs2_cmp.out 2>&1
python compare_ids.py certn.out certn_x.out   > certn_cmp.out  2>&1
wait
python certq_compare.py certq.tsv certq_x.tsv > certq_cmp.out 2>&1
grep -H '^RESULT' ./*.out
cd -
python reruns/2026-11-29-writer-standalone/compare_bodies.py "$W" proof/cert
```

**Expected output.**

- Each of the fifteen `.out` files ends with the line `RESULT: PASS` (the repository runner, Section 3, adds a header of `#` lines and a final line `FINAL: PASS`; the standalone route has neither).
- `compare_bodies.py` removes carriage returns, header lines, `FINAL:` lines and timings, and compares each body with the archive. It prints `body identical` for all fifteen outputs, `identical to N1 (CR removed): True` for both `.tsv` files, and ends with `MISMATCHES: 0`. The references are:
  - `proof/cert/out/2026-11-28-N1-dbdd8d6/` for the twelve outputs of the identities, of Lemma 7, of the supplementary computation and of the table of $Q_{ij}$, and for both `.tsv` files;
  - **`proof/cert/out/2026-11-28-K10-b67b81e/certc_x.out` for `certc_x.out`.** A fresh `certc_x.out` matches this corrected run, not the top-level historical output and not the N1 output: those two differ from it in the lines `C4-fact` and `C4-sturm` only (a corrected sub-row; see the paper, section "Computer verification", runs and provenance, item 4);
  - `proof/cert/out/2026-11-28-N2N5-r4/` for `certn.out`, `certn_x.out` and `certn_cmp.out`.
- **`certq_cmp.out` counts only if `certq_x.out` of the same run ends with `RESULT: PASS`** (or `FINAL: PASS` under the runner). `certq_compare.py` compares `certq.tsv` with whatever `certq_x.tsv` is present, and `certq_x.py` writes its `.tsv` only on completion; after an interrupted `certq_x.py` run in a directory that still holds an older `certq_x.tsv`, the comparison can still pass.

**Runtimes** (one Windows 11 machine):

| Script | Runtime |
| --- | --- |
| `certq_x.py` (mpmath, $N \le 8$) | about 17–71 minutes: last progress line 993.2 s (rerun 2026-11-29 05:16Z), 1203.8 s (standalone rerun 2026-11-29 05:46Z), 1232.2 s (clean rerun at `dbdd8d6`), 4242.8 s (historical run) |
| `certq.py` (Arb) | 40–54 s (54 s historical run, 52 s clean rerun at `dbdd8d6`, 45 s rerun 2026-11-29 05:16Z, 40 s standalone rerun) |
| `ids.py`, `ids_x.py`, `certc.py`, `certc_x.py`, `certs2.py`, `certs2_x.py`, `certn.py`, `certn_x.py`, comparisons | 1–7 s each |

A standalone run of this route (2026-11-29, 05:46:07Z to 06:06:14Z; `certq_x.py` 1205 s wall clock) is archived in `reruns/2026-11-29-writer-standalone/`, with `VERSIONS.txt`, `times.txt`, `SHA256SUMS.txt` and `body_compare.log` (all fifteen bodies identical, both `.tsv` identical, `MISMATCHES: 0`).

## 3. Certificates with the archived runners (development repository only)

The archived runners `proof/cert/run_cert.sh` and `proof/cert/run_n.sh` locate the certificate folder through `git rev-parse --show-toplevel` and a fixed path of the development repository in which the certificates were first run (the path is written in the scripts). So they do not run in this folder or in a `git archive` extract inside another checkout; they are kept as the record of how the archived outputs were produced, and Section 2 is the way to rerun the certificates here. In a fresh clone of the development repository (`core.autocrlf=false`), from its root, the commands were:

```bash
bash <certificate folder>/run_n.sh      # rows of the third proof of Lemma 7 and of Proposition 1.1(i)
bash <certificate folder>/run_cert.sh   # the twelve outputs of Section 2
grep -H '^FINAL' <certificate folder>/*.out
```

- **Run `run_n.sh` before `run_cert.sh`, or in a second fresh clone.** `run_cert.sh` writes `VERSIONS.txt`, the twelve `.out` files and both `.tsv` files into the top level of `cert/`, which overwrites the historical archive and leaves the tree modified; the outputs record the number of uncommitted files under `cert/` in their headers.
- `run_n.sh` without an argument refuses to run when its dated output folder already exists.
- Expected: every output ends with `FINAL: PASS`. Bodies compare as in Section 2 (after removing carriage returns and the `#` header lines, and masking the `elapsed … s` timings of `certq` and `certq_x`), with `certc_x.out` matching the corrected run in `out/2026-11-28-K10-b67b81e/`. The rerun of 2026-11-29 compared its outputs with the N1 run using `proof/cert/n1_check.py`; the logs `proof/final-gate/2026-11-29T051548Z/cert-rerun/n1_check_vs_N1.log` and `n1_check_vs_toplevel.log` report one mismatch, `certc_x.out` (2 lines), and end `RESULT: FAIL (1)`. That mismatch is the documented correction, and it is the expected result of this check.

## 4. Floating-point checks and the convention check (numerical; no proof uses them)

```bash
cd proof/scripts && python rows.py && cd -        # convention check against the source
cd proof/prover && python check_small.py && python check_n3.py && python check_sync.py && cd -
```

- `rows.py` (imports `mz3.py` from the same folder) should print the value $1 - 3\sqrt{3}/(2\pi) = 0.173006656867311925733010252531$ and `0.1927984737408400697960478361557665383813`, the line `matches the source's two-decimal values 0.17 and 0.19: YES`, and end with `RESULT: ALL CHECKS AGREE` (archived log: `proof/scripts/out/rows.log`; each Monte Carlo value is compared with the exact value against a tolerance printed on the same line).
- The three prover scripts reproduce their archived logs in `proof/prover/` (floating point; cover $N \le 3$, and $N \le 6$ or $N \le 12$ for two algebraic checks).
- Runtimes of these scripts were not recorded.

## 5. The paper

```bash
tectonic -X compile paper.tex
```

Expected: `paper.pdf`, 39 pages, with no errors, no undefined references or citations, and no overfull boxes (build of 2026-11-29 with Tectonic's `-X compile` interface). `latexmk -pdf paper.tex` with a TeX Live installation that has `amsart`, `mathtools`, `enumitem`, `booktabs`, `longtable` and `hyperref` should also work; it was not tried.

SHA-256 of the shipped files. The `paper.tex` value is for the file with LF line ends, as committed and as checked out under the `.gitattributes` line `paper.tex -text` (with `core.autocrlf=false` or not). The `paper.pdf` value is for the shipped file: a rebuild gives the same text but different bytes, because the PDF embeds its build time, so it cannot be reproduced by rebuilding.

```text
paper.tex  cb122fe7202481cf0fd11acb2e0a4ae826e0257994920c2a1ce311378d346eb1
paper.pdf  377d22571ba7e4b4dee475d588c7930d589e9275a862c65dc2761719e7219816
```
