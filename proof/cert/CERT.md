# Mallat–Zeitouni: certificates

*Public copy: this file has been edited for wording only (notes on the internal working process reworded or removed); no statement, argument, number, status word or hash was changed. The reviewed version is archived privately.*

Certificate run, 2026-11-28. Base commit `48794b4`. At the time of the run the scripts in this folder were not committed (they were committed afterwards, in `3e9c7ac`); each `.out` records the base commit, the sha256 of the working copy of its script, the tool versions and the runtime. Three of those working copies (`ids.py`, `ids_x.py`, `certc_x.py`) had CRLF line endings, so their recorded hashes differ from the committed LF blobs (see "R1 corrections" at the end). All outputs were produced by `run_cert.sh` in a fresh clone of the repo at `48794b4` (scratch directory), with the scripts of this folder copied in, and copied back here unchanged. No output was edited by hand.

Reproduce from the repo root of a **fresh clone** (added 2026-11-28, R2 checker item 7). `run_cert.sh` writes `VERSIONS.txt`, the twelve `.out` files and both `.tsv` files into this folder, so running it here overwrites the historical archive kept here. Both runners find this folder through `git rev-parse --show-toplevel`, so run them inside the clone itself, not from a `git archive` extract inside another checkout. By the R2 checker's report, `run_n.sh` without an argument refuses to run when its dated output folder already exists. Runner fixes were requested in the R2 review response.

Warning (added 2026-11-29, R7 adversary item 4; text only, no code changed): `certq_x.py` takes about 71 minutes (4245 s in the archived run) and writes `certq_x.tsv` only on completion, and `certq_compare.py` compares `certq.tsv` with the `certq_x.tsv` present in the tree, which in a fresh clone is the committed file. So after a failed or interrupted `certq_x.py` run, `certq_cmp.out` can still end `FINAL: PASS`. The `certq_cmp.out` of a rerun counts only if `certq_x.out` of the same run ends `FINAL: PASS`. The archived runs are unaffected: `certq_x.out` in this folder and in `out/2026-11-28-N1-dbdd8d6/` ran through N = 8 and ends `FINAL: PASS`.

```
bash <certificate folder>/run_cert.sh   # in the development repository; for the public copy see REPRODUCE.md
```

Tool versions: `VERSIONS.txt` (python 3.12.10, python-flint 0.7.1, mpmath 1.3.0, sympy 1.14.0, Windows 11). `OMP_NUM_THREADS=1`; at most two heavy processes at once.

## Files

| Certificate | Primary (exact / interval) | Independent cross-check | Comparison |
| --- | --- | --- | --- |
| IDS: exact identities used by proof steps | `ids.py` → `ids.out` (sympy, exact symbolic zero) | `ids_x.py` → `ids_x.out` (no sympy: exact Gaussian-rational grid proofs, exact random/exhaustive checks, Arb jets, Arb rigorous integrals) | `compare_ids.py` → `ids_cmp.out` |
| CERT-C (Lemma C) | `certc.py` → `certc.out` (sympy + Arb bisection) | `certc_x.py` → `certc_x.out` (exact algebraic proof of the inequality on all of (1/2, 2/3], own Sturm code, Arb jets) | `certc_cmp.out` |
| CERT-S2 (Prop. E, (S2)) | `certs2.py` → `certs2.out` (sympy) | `certs2_x.py` → `certs2_x.out` (exact rational parametrizations, own Sturm code, Arb jets) | `certs2_cmp.out` |
| CERT-Q (table of Q_ij) | `certq.py` → `certq.out`, `certq.tsv` (Arb `acb.integral`, 128 bits, rigorous tails) | `certq_x.py` → `certq_x.out`, `certq_x.tsv` (mpmath, Prop. B2 formula, incomplete-gamma tails, composite Gauss–Legendre) | `certq_compare.py` → `certq_cmp.out` |
| N2–N5 (R1 requests, added 2026-11-28) | `certn.py` → `out/2026-11-28-N2N5-r4/certn.out` (sympy; python-flint Arb; brute-force enumeration) | `certn_x.py` → `out/2026-11-28-N2N5-r4/certn_x.out` (no sympy, no flint: exact Gaussian-rational GRID, Cayley-chart GRID of SO(3), Q(√2)/Q(√3) arithmetic, mpmath.iv, exact linear reduction, own Sturm code, dynamic programming) | `compare_ids.py` → `out/2026-11-28-N2N5-r4/certn_cmp.out`; runner `run_n.sh` |
| K10, K11 (C4-sturm coefficient, C4-fact distinct-point assertion; 2026-11-28) | `certc.py` → `out/2026-11-28-K10-b67b81e/certc.out` | `certc_x.py` (edited lines C4-fact, C4-sturm only) → `out/2026-11-28-K10-b67b81e/certc_x.out` | `compare_ids.py` → `out/2026-11-28-K10-b67b81e/certc_cmp.out`; body diff against `out/2026-11-28-N1-dbdd8d6/` in `body_diff.txt`; hashes in `SHA256SUMS.txt` |
| N1 (LF rerun of everything above at `dbdd8d6`) | `run_cert.sh` in a fresh clone → `out/2026-11-28-N1-dbdd8d6/` (all twelve outputs and both tsv files) | (the cross-checks are part of the rerun) | `n1_check.py` → `out/2026-11-28-N1-dbdd8d6/n1_check.log` |

Methods of `ids_x.py` (stated per check in its output):
- **GRID** (an exact proof): angles enter as exact unit Gaussian rationals ((1−t²)+2ti)/(1+t²); after clearing the nonvanishing denominators the residual is a polynomial of degree ≤ 2n in each parameter, evaluated exactly on a product grid of 4n+1 points per parameter. `exp` of a rational argument is an uninterpreted positive rational with ex(−w) = 1/ex(w) (hash of |w|), so an identity that holds there holds for exp. Where a denominator vanishes at grid points, the lambda skips those points without evaluating (added 2026-11-29, R6 adversary item 3): in the class-C rows E-sin2 (13 of 169 points, at most 2 on any grid line), E-sin3 (2 of 169, at most 1 on any grid line) and LS-den (every point with α = 0 or β = 0, which leaves a 4 × 4 product grid of (α, β) for a residual of degree 2 in each after clearing α²β²). The principle is applied on the remaining points: on every grid line the number of evaluated points exceeds the degree bound (PROOF.md §10.2, note (h)). The class-S rows E-sin1, K-ab and LS-jac skip points too.
- **RAND**: exact rational arithmetic at seeded pseudo-random points: 60 points in `rand_check` (numerators up to 10⁶, denominators up to 10⁴ in absolute value), 8 random triples (A, σ, g) per N for B-comm and B-book, 60 integer frames for P3-*; linear identities with π as a free variable. A randomized test, not a proof: for a polynomial residual of degree d the Schwartz–Zippel bound describes it only under the idealization that the seeded points are random (PROOF.md §10.2, note (g)), and for B3-alg, whose residual is built from min, it does not apply. RAND-only rows are class P. (Corrected 2026-11-28, R2 checker item 3 and adversary item 3: this line said "≥ 40 random points".) The docstring of `ids_x.py` still says "Schwartz-Zippel, >= 40 points"; it is kept unedited so that the archived script hashes stay valid, and the counts above (60 in `rand_check`, and 8 per N for B-comm and B-book) are the ones the code uses (note added 2026-11-29, R4 revision, R4 checker item 6).
- **EXH**: exhaustive finite check.
- **JET**: Arb balls with hand-written second-order Taylor jets at random rational points (a consistency check of a derivative identity, not a proof).
- **INT**: Arb rigorous integration of both sides at random parameters; the enclosures must intersect (a consistency check).
- **DUAL** (implementation 2 of row E-sin3 only; added 2026-11-29, R7 adversary item 3; text only): exact arithmetic in ℚ[ε]/(ε²), class `Du` of `ids_x.py`. Its proof principle is that the ε-coefficient of a rational expression evaluated at y + ε is its derivative at y (the sum, product and quotient rules, coded once in class `Du`); the ε-coefficient is then checked by GRID. This principle is one of the proof principles of PROOF.md §10.2, note (h); E-sin3 stays class C.

## Table 1: identities used by proof steps

"Proof" means the implementation is by itself a proof of the identity; "check" means a pointwise rigorous consistency check. Sources: PROOF.md (P), the exploration notes of plan P4, run 2 (R2), and the library `p3lib.py` of plan P3 (P3); the last two are not in the public copy.

| Id | Identity | Used in | Impl. 1 (ids.py etc.) | Impl. 2 (ids_x.py etc.) | Result |
| --- | --- | --- | --- | --- | --- |
| LM-I1 | cos(c+g/2) − cos(c−g/2) = −2 sin c sin(g/2) | R2 Lemma M (M1) | sympy, proof | GRID, proof | agree; class S since the R6 revision (sympy's simplifier applies this sum-to-product formula as a rewrite rule; PROOF.md §10.2 note (h)) |
| LM-I2 | cos(d+g) − cos d = −2 sin(d+g/2) sin(g/2) | R2 (M2) | sympy, proof | GRID, proof | agree |
| LM-I3 | **pairing identity** cos²(H−x) − cos²(H+x) = sin 2H · sin 2x | R2 (M3) step 3 | sympy, proof | GRID, proof | agree |
| LM-I4 | Ψ′(x) = 2cosh(k cos(H−x)) − 2cosh(k cos(H+x)), Ψ(x) = ∫_{H−x}^{π−H−x} 2cosh(k cos s) ds | R2 (M3) step 2 | sympy (Leibniz rule), proof | INT: Ψ(x₂)−Ψ(x₁) = ∫ Ψ′ (6 cases), check | agree |
| LM-I5, I5a–e | **Φ integral identity** Φ(H−x) + Φ(H+x) = Ψ(x), Φ(d) = ∫_d^{d+π−2H} e^{k cos s} ds: endpoints of s ↦ π−s, transformed integrand e^{−k cos u}, e^a+e^{−a} = 2cosh a, common interval | R2 (M3) step 1 | sympy (`Integral.transform`), proof of each part | RAND checks (I5a, I5b, I5e; class P) and GRID (I5c, I5d; restating definitions, class S) of the parts; INT of the full identity (6 cases, check) | agree |
| LM-M3s4 | sinh(k cos(π−s)) = −sinh(k cos s), [H, π−H] symmetric about π/2 (so Ψ(0) = 2Φ(H)) | R2 (M3) step 4 | sympy, proof | GRID/RAND check; INT of Ψ(0) = 2Φ(H) (not cited; would be class S) | agree |
| LM-F0 | cos(2π−s) = cos s, H+g₀ = π−H (so U_I = 2Φ(H)) | R2 (F0) | sympy, proof | GRID (restates the encoding); INT of U_I = 2Φ(H) (check); class P | agree |
| LM-M2 | centre bound d+g₀/2 ≤ π/2+H at d = 2H | R2 (M2) | sympy | RAND | agree |
| TC-n2a,b | c−π = (G₁−G₂)/2; G₁+G₂−2g₀ = 4H−2h₁−2h₂ | R2 Thm C, n = 2 | sympy | RAND | agree (TC-n2a is definitional in both implementations: G₂ is defined from the length constraint; R1 correction) |
| TC-n3a–c | d_r+d_l = 2π−G₂−G₃−2h₃; 2π−2g₀ = 4H; d₁+d₂ = 2h_i | R2 Thm C, n = 3 | sympy | RAND | agree (TC-n3a and TC-n3c are definitional in both implementations; R1 correction) |
| EO | D(s)+D(s+π) = 2cosh(k cos s) | R2 Lemma E/O | sympy | GRID | agree |
| FOLD-00..11, FOLD-CO | **folding identity** Dχ + D(·+π)χ′ = C(χ+χ′) + O(χ−χ′) for all four (χ,χ′); C² − O² = 1 | P Prop. E (folding) | sympy | GRID | agree |
| E-82 | (8.2): Σ c_l² = ‖t₁‖² − ‖t₂‖² + 2i t₁·t₂ | P Prop. E | sympy | GRID (4⁶ points) | agree; class S since the R6 revision (a regrouping of the definition of the complex square; PROOF.md §10.2 note (h)) |
| E-tri | \|v_i e^{iA} + v_j e^{iB}\|² = v_i² + v_j² + 2v_iv_j cos(A−B) | P Prop. E, two active axes | sympy | GRID | agree |
| E-sin1–3 | E-sin1: (1−c)/2 = (v²−(v_i−v_j)²)/(4v_iv_j) for the typed c = (v_i²+v_j²−v²)/(2v_iv_j) (that c = cos γ, by (8.4), and that (1−cos γ)/2 = sin²(γ/2) are by hand: class S since the R5 revision); E-sin2: (v²−(v_i−v_j)²)/(4v_iv_j) = (v²−4x²)/(4((1−v/2)²−x²)) with v_i = 1−v/2+x, v_j = 1−v/2−x; E-sin3: d/d(x²) of the last expression = −(1−v)/((1−v/2)²−x²)² | P Prop. E step (2) | sympy | GRID (exact dual numbers for the derivative) | agree |
| K-sum, K-per, K-even, K-ref | Σ_k e^{κ cos(φ+kπ/2)} = 2cosh(κ cos φ)+2cosh(κ sin φ); π/2-periodic, even, K(π/4+x) = K(π/4−x) | P Lemma 1a (K1) | sympy | GRID | agree |
| K-der, K-ab | K′ = 2κ[cos φ sinh(κ sin φ) − sin φ sinh(κ cos φ)] = 2ab(sinh a/a − sinh b/b) | P Lemma 1a (K1) | sympy | JET (K-der, check; class P); GRID (K-ab; a substitution of the definitions of a and b, class S since the R3 revision, PROOF.md §10.2 note (h)) | agree |
| K2-der, K3-ref | ∂_θH = K(δ−α) − K(δ+α); K′(π/4+α) = −K′(π/4−α) | P Lemma 1a (K2), (K3) | sympy | INT (K2-der, check; class P); GRID (K3-ref; restates the encoding, class S, PROOF.md §10.2 note (h)) | agree |
| L1b-sq, L1b-x, L1b-den | squares r²/2(1 ± cos 2φ); cos 2(π/4+x) = −sin 2x; polar Gaussian exponent −\|r e_φ − ρ e_θ\|²/2 = −(r²+ρ²)/2 + rρ cos(φ−θ) | P Lemma 1b | sympy | GRID | agree; L1b-den class C; L1b-x class S (restates a primitive); L1b-sq class S since the R5 revision (its first identity is the double-angle formula, which sympy applies as a rewrite rule; PROOF.md §10.2 note (h)) |
| LS-den, LS-jac | −r²cos²t/(2α²) − r²sin²t/(2β²) = −r²/(2β²) + κ(r)cos²t; Jacobian r/(αβ) of (r,t) ↦ (r cos t/α, r sin t/β) | P Lemma S | sympy (LS-jac: `Matrix.jacobian`) | GRID (LS-jac: the four partial derivatives are typed by hand, and only their determinant is checked) | agree; LS-den class C; LS-jac class S since the R5 revision (PROOF.md §10.2 note (h)) |
| LC-arc | A cos t + B sin t = R cos(t−φ); with (t₁)ᵢ² + (t₂)ᵢ² = 1 − nᵢ² this is (8.2) | P Lemma C (formula); PROOF (8.2) | `ids.py` row is tautological (R1 correction). **Replaced by N2** (`certn.py`: N2-phi, N2-arc, N2-frame, N2-spec; sympy `expand_trig(√v cos(t−φ))`, quaternion chart of SO(3)) | GRID in `ids_x.py`; and N2 rows of `certn_x.py` (cos(t−φ) := Re e^{i(t−φ)}, 13³ GRID; Cayley-chart 13³ GRID of SO(3)) | agree; the frame part (N2-frame, N2-spec) was class C from N2 until the R4 revision and is class S since (the passage from the chart to every orthonormal pair is a comment in each implementation); the trigonometric part (LC-arc GRID, N2-arc) is class S since the R2 revision |
| P3-dom | m(r,W)·2κe^κ = (λ\|W\|r²/π) e^{−(r−λ\|W\|)²/2} | P Prop. P (P3) | sympy | RAND | agree |
| B-comm2..5 | [A,Σ]_ij = a_ij(σ_j−σ_i), ½[A,[A,Σ]]_ll = Σ_k a_lk²(σ_k−σ_l), 2nd-order expansion of e^AΣe^{−A} | P Thm B Step 4 | sympy N = 2..5 | RAND N = 2..8 | agree |
| B-book2..5 | Σ_l g_l Σ_k a_lk²(σ_k−σ_l) = Σ_{i<j} a_ij²(σ_i−σ_j)(g_j−g_i) | P Thm B Step 4 | sympy N = 2..5 | RAND N = 2..8 | agree |
| B-step5 | E(B_t−M)₊ = E(K−M)₊ + (p_i+p_j)P(K≥M) + p_ip_jP(K=M−1); bracket of g_i = P(#{l≠i} ≥ M) | P Thm B Step 5, (B.2) | sympy, symbolic law of K, n ≤ 6 | EXH, point masses, n ≤ 8 | agree; class S since the R4 revision (the reduction to point masses is a comment in implementation 2; PROOF.md §10.2 note (h)) |
| B-dq | ∂p_l/∂σ_l = q_l | P Thm B | sympy | JET | agree |
| B-heat1,2 | ∂φ_C/∂C_ll = ½∂²φ/∂x_l², ∂φ_C/∂c_ij = ∂²φ/∂x_i∂x_j | P Thm B Step 3 | sympy N = 2 | JET N = 2, 3 | agree |
| B2-chi, B2-chi1, B2-f3 | P(χ²₃>x) − P(χ²₁>x) = 2√x φ(√x); P(χ²₁>x) = erfc(√(x/2)) | P Prop. B2 | sympy (integration), proof | JET vs regularized incomplete gamma (independent special function) | agree |
| B2-scale, B2-alg | Q̄_l − p_l = 2σ_l q_l; (σ_i−σ_j)[P(j∈S)−P(i∈S)] = Q_ij of (B.1) | P Prop. B2 (**Q_ij closed form**) | sympy | JET; RAND | agree |
| R71-g1, -h12, -h12i, -Q, -lim | Remark 7.1: g₁ = ∂Φ/∂σ₁, h₁₂ = ∂²Φ/∂σ₁∂σ₂ = ∫q₁q₂, displayed Q₁₂, limit σ₁ | P Remark 7.1 | sympy | JET; INT; limit by values (check only) | agree |
| B3-alg | C₀ + min(c,τ_M) + min(s,τ_M) + [min(s,τ_{M−1}) − min(s,τ_M)] = C₀ + min(a−s,τ_M) + min(s,τ_{M−1}) | P Prop. B3 (iii) | sympy | RAND | agree |
| C-2.2 | (2.2) (K+b−M)₊ = (K−M)₊ + b·1{K≥M} + 1{b=2}1{K=M−1}, covered only on 0 ≤ K ≤ 40, 1 ≤ M ≤ 40, −30 ≤ K−M ≤ 30, b ∈ {0,1,2}, and class S since the R4 revision (implementation 1 rewrites the identity in d = K−M in a comment; PROOF.md §10.2 note (h)) (the range both implementations cover; the general case is the hand proof, PROOF.md §2.3 and §10.2 note (b); R3 adversary item 3) | P (2.2), Lemma 4, Thm B, Prop. B3 | EXH in d = K−M ∈ [−30,30], b ∈ {0,1,2} (that both sides depend on d only and equal d+b for d ≥ 0 and 0 for d ≤ −3 is an argument in the comment, not a check) | EXH 0 ≤ K ≤ 40, 1 ≤ M ≤ 40, b ∈ {0,1,2} | agree |
| C1-gpp, C1-sign | g_m″ = −x⁵(3−2x²)/(4m²(1−x²)^{3/2}) < 0 | P Lemma C (concavity) | sympy, proof | JET (30 points), check (C1-gpp); C1-sign: 100-point grid, check (R2 correction) | agree |
| C2-third, C2-zero | g_m(1/3) = arccos√(3m/2), g_m(0) = ρ₀ | P Lemma C (Jensen) | sympy | JET (C2-third); C2-zero: hard-coded pass, no check (R2 correction) | agree |
| C3-lp, C3-equiv, C3-l0, C3-m | ℓ′ formula; C3-equiv: (27/2)sin²ρ − 4(1 − (3/2)cos²ρ) = (15/2)sin²ρ + 2 (the identity behind ℓ′ > 0 ⟺ (15/2)sin²ρ + 2 > 0; the squaring step is by hand); ℓ(π/4) = 0 | P Lemma C (last step) | sympy, proof | JET; exact GRID; C3-l0: product of hand-typed values, class S; C3-m: hard-coded pass, no check (R2 correction) | agree |
| C4 | 3 arccos√(3m/2) − 2 arccos√m < 0 (class S since the R4 revision: both implementations take steps from comments, PROOF.md §10.2 note (h)) | P Lemma C (last step) | Arb bisection on [1/2+2⁻³⁰, 2/3] (28 boxes); **and N3** (`certn.py` N3-deriv, N3-F0, N3-arb, N3-concl): Arb enclosure F′([1/2, 1/2+2⁻³⁰]) ⊂ [−3.1961524 ± 3.91e−8] < 0, F(1/2) = 0, mean value theorem | **exact proof on all of (1/2, 2/3]**: ⟺ 4a³−3a > 2m−1, a = √(3m/2), and 4a³−3a−(2m−1) = (2m−1)(3a−1); Sturm (row C4-sturm coded the wrong polynomial 27m² − (29/2)m + 1 until item K10; corrected to 27m² − (31/2)m + 1 and rerun in `out/2026-11-28-K10-b67b81e/`; C4-trig, C4-fact, C4-range and C4-sturm exist only in `certc_x.out` and are class S as rows of their own since the R3 revision, and C4 itself is class S since the R4 revision; see the end of this file); **and N3** (`certn_x.py`): F′ < 0 ⟺ m(19−15m) > 0 (exact), mpmath.iv enclosure, F(1/2) = 0 in Q(√2), Q(√3) | agree; two implementations on all of (1/2, 2/3] since N3 (in `certc_x.py` the row C4-half is a hard-coded pass; F(1/2) = 0 is row N3-F0, class S since the R4 revision; C3-l0 is class S; R2 correction) |
| S2-dpp | δ″ = −z⁵(3−2z²)/(4m²(1−z²)^{3/2}) | P Prop. E step (1) | sympy | JET | agree |
| S2-cos2a, -cosb2, -cosb, -p, -q | S2-cos2a: 2m/(1−v/2) − 1 = (4m−2+v)/(2−v) (that this is cos 2α, with cos²α = m/(1−v/2), is the double-angle formula, typed by hand in both implementations); S2-cosb2: 1 − sin²β = 4(1−v)/(2−v)² with sin β = v/(2−v); S2-cosb: cos β = 2√(1−v)/(2−v); p = 2m−1, q = 2√(m(1−m)) | P Prop. E step (4) | sympy | exact grid (rational parametrizations); S2-q (both sides are the expression 2cs) and S2-cosb (implementation 1 compares an expression with itself) are class S since the R2 revision; S2-cos2a (the double-angle step is typed by hand in both implementations) and S2-p (implementation 1 applies the double-angle formula as a sympy rewrite rule) are class S since the R5 revision; S2-cosb2 is class C | agree |
| S2-red1, -red2 | S2-red1: (2−v)cos(2ρ₀−β) = 2p√(1−v) + qv; S2-red2: (4m−2+v) − [2p√(1−v) + qv] = 2p(1−√(1−v)) + v(1−q) (the sign ≥ 0 is by hand) | P Prop. E step (4) | sympy | exact grid; S2-red1 is class S since the R2 revision (the subtraction formula with S2-p, S2-q, S2-cosb substituted); S2-red2 is class S since the R6 revision (the definition p = 2m − 1 and a regrouping of identical summands) | agree |
| S2-act, -q1, -sbinc, -sbend, -cubic, -sq, -disc | S2-act: v < 2−2m ⟺ 1−v/2 > m; S2-q1: 1 − (2m−1)² = 4m(1−m) (so q ≤ 1, by hand); S2-sbinc: v/(2−v) is increasing; S2-sbend: v/(2−v) = (1−m)/m at v = 2−2m; S2-sq: [4m(1−m) − ((1−m)/m)²]m² = (1−m)(4m³+m−1); S2-cubic: 4m³+m−1 = (2m−1)(2m²+m+1) ≥ 0 on [1/2, 1]; S2-disc: 2m²+m+1 > 0 | P Prop. E step (3) | sympy | exact; Sturm (own code); S2-act (15 × 10 grid) and S2-sbinc (20-point grid, hand-typed derivative numerator) are class P; S2-cubic and S2-disc are class S since the R4 revision (hand-typed sign anchors in implementation 2); S2-sbend and S2-sq are class S since the R6 revision (a substitution, and a regrouping of identical summands); S2-q1 is class C | agree |
| P3-lag, -det, -cross, -perp, -gram | Gram-form identities of L0's implementation: \|r_l\|² = g_mm g_kk − g_mk², r_l·r_m = g_mk g_kl − g_ml g_kk, det[r] = Δ, r_m × r_k = det(N) n_l, a_i·r₂ = a_i·r₃ = 0, Gram entries in terms of C | P3 `cone_term_gram`, `emin_cov` | sympy, proof | RAND (60 integer frames, all signs) | agree |

## Table 2: CERT-Q

Inputs: N = 2..8, every M = 1..N−1, every pair i < j, six spectrum families (desc (N,…,1); pow2 (2^−k); near1 (1+(N−k)/1000); pow10 (10^−k); tie (3,3,2,…,2,1), N ≥ 3; rand, seeded rationals p/q with p ≤ 1000, q ≤ 100). All σ_l are exact rationals > 0.

| Quantity | Value (from the archived outputs) |
| --- | --- |
| rows (family, N, M, i, j) | 2771 |
| rows with σ_i ≠ σ_j | 2619: every Arb ball lies in (0, ∞) (`certq.out`, failures: 0) |
| rows with σ_i = σ_j | 152: Q_ij = 0 exactly (exact rational zero prefactor), in both methods |
| smallest Q_ij midpoint (method 1) | 6.61005282921e-16 (pow10 family); its ball radius is below 7.4e-26 × the midpoint |
| largest relative radius of a method-1 ball | 7.384e-26 |
| method 2: largest relative error estimate | 3.15e-25 |
| method 1 vs method 2: largest relative difference | 3.204e-25; every row intersects (`certq_cmp.out`) |
| N = 2: B2 formula vs closed form of Remark 7.1 | relative difference ≤ 1.73e-32 |
| check values, σ = (3,2,1), M = 2 | Q_12 = 0.0352606670988606968790617951730…, Q_13 = 0.425339311041121042215165091767…, Q_23 = 0.189592079434780803672968390200… |
| runtime | method 1: 54 s; method 2: 4245 s |

Full tables: `certq.tsv` (Arb balls: midpoint to 40 digits and radius) and `certq_x.tsv`.

## P3 (an abandoned computer-assisted route): L0 and the branch-and-bound enclosures

- **L0 cannot be certified by computation.** It is a closed-form identity for every covariance C: the second moment of a Gaussian over a simplicial cone (planning notes), combined with the Van Oosterom–Strackee solid angle. To change its status it needs a written proof. Before this run it had numerical support only (`scripts/mz3.py`: sphere quadrature and Monte Carlo).
- **Checked in this run (sympy proof; RAND second implementation; not cited and not certified):** the algebraic rewriting from the 12-cone form to the Gram (covariance-only) form that `p3lib.cone_term_gram` / `emin_cov` use (rows P3-lag, P3-det, P3-cross, P3-perp, P3-gram of Table 1). The remaining assembly step is short algebra, written out here:
  - tan(Ω/2) = Δ/(R₁R₂R₃ + R₃ r₁₂ + R₁ r₂₃ + R₂ r₃₁);
  - the l = 1 edge term vanishes;
  - the l = 2 and l = 3 edge terms are Δ g₁₂ / (4π R₁ (R₃R₁ + r₃₁)) and Δ g₁₃ / (4π R₁ (R₁R₂ + r₁₂)).

  Every link of this chain was checked by hand against the code.
- **Not done: a second implementation of the box certificates.** The current certificates use second-order Taylor models and Hessian Jets in python-flint, single implementation.
  - *Option:* an independent method, for example a centred (mean-value) form with Arb gradient enclosures from jets, or `mpmath.iv` intervals with rational box corners. This must include an independent check of the fundamental-domain reductions and of ∇G(0) = 0.
  - *Estimated effort:* one or two certificate-writing runs.
  - *Estimated compute* at pure-Python speed:
    - (1,1,1/2): about 5 to 15 min;
    - (3,2,1): about 1 to 3 h (the original took 35 min, and a lower-order method will need more boxes);
    - the three b-slices: about 1 h.
  - *Value:* low while MZ-4 stands. If MZ-4 (the analytic CAP proof) passes review, it covers every N = 3 spectrum, and P3 would only re-check three spectra. P3's status therefore stays "Arb enclosure (conditional on L0), single implementation", not `certified`.

## Notes and deviations from the specification in PROOF.md §10

1. CERT-Q method 2 is not an enclosure: it is an mpmath value with an error estimate (10× the difference between the 48-node and 96-node composite Gauss–Legendre rules, plus 10⁻³⁰ relative). The comparison requires |Q₁ − Q₂| ≤ rad₁ + err₂. The rigorous enclosure (and the sign) comes from method 1 alone; method 2 reproduces the values with a different formula (B2), library, special functions and quadrature, but not as an enclosure. So CERT-Q is not certified in the sense that each implementation establishes the statement: its status is numerical (PROOF.md §10.2 note (c), claim record MZ-CP; corrected 2026-11-29, R3 checker item 2).
2. JET and INT checks in the cross-checks are pointwise. Where the cross-check of an identity is JET or INT only (19 rows: LM-I4, K-der, K2-der, B-dq, B-heat1, B-heat2, B2-chi, B2-chi1, B2-f3, B2-scale, R71-g1, R71-h12, R71-h12i, R71-Q, R71-lim, C1-gpp, C2-third, C3-lp, S2-dpp), the proof of the identity is the sympy computation, and the second implementation confirms it at sample points. For 17 of these rows the confirmation uses rigorous balls. Two are not rigorous even at their points: R71-lim compares floating-point values ("consistency only" in `ids_x.out`), and R71-h12i integrates to 2000(σ₁+σ₂) without putting the tail (< e^{−1000}) into the ball. (Corrected in R1: B2-chi1 and B2-f3 were missing, and the two exceptions were not stated.)
3. For B-comm/B-book the symbolic proof covers N ≤ 5 and the random exact check N ≤ 8; the general-N identity is a two-line hand computation (pair (l,k) with (k,l)).
4. C-2.2, B-step5 and the elementary polynomial facts (S2-cubic, S2-red2, E-82, TC-*) are good candidates for Lean (`omega`/`decide`, `ring`, `nlinarith`, `linarith`).
5. **Findings about earlier checks.**
   - (a) the plan-P4 script `s4_two_active.py` (run 1; not in the public copy) did not reduce (2−v)cos(2ρ₀−β) − [2p√(1−v)+qv] to 0 symbolically: sympy printed an unsimplified radical expression, and only a float spot check (4.4e-16) was done. So the run-1 LAB claim "algebraic proof verified by sympy" overstated that one step. It now has two exact implementations (S2-red1); under PROOF.md §10.2 note (h) the row is class S.
   - (b) Name clash: `proof_section_run2.md` calls the CAP result "Theorem C" and its consequence "Theorem B". In PROOF.md those names already denote block one-spike spectra and the second variation.
   - (c) PROOF.md at 48794b4 still says CAP3 is open and "no step is certified", while claim MZ-4 cites run 2. PROOF.md was being updated at the time.
   - None of these is a failed identity.
6. **Errors in my own cross-check code, fixed before the archived run.** No identity failed. Four checks first failed because of setup errors in ids_x.py / certc_x.py:
   - an absolute tolerance used where values reach about cosh 300;
   - the argument order of `arb.gamma_upper`;
   - g_m(1/3) tested at m > 2/3, outside its domain;
   - a duplicated id.

   The archived run is the corrected code from the fresh clone.

## R1 corrections (2026-11-28; text only, scripts and outputs untouched)

Review round R1 (the R1 checker report, the R1 adversary report, commit `4431ed8`) found the following. The rows above were corrected in place where the text was false.

- **Script hashes.** The `script sha256` lines of `ids.out`, `ids_x.out` and `certc_x.out` are hashes of CRLF working copies. The committed LF blobs hash to `267b8ae401b56f7e08fe57cb3d00bac5df64ba7b422b11a74e060c8a578e069f` (`ids.py`), `835bd1049b505f01944327671014bca47bbff545a88b6379de5a9cf28bffcbc0` (`ids_x.py`) and `5ed0fe293983fe3f639b5837dea24d0456d6d268054877b0d1ce63795e39dcfa` (`certc_x.py`), computed on 2026-11-28 with `git show HEAD:<path> | sha256sum`, when HEAD was before item K10 (these are the blobs at 3e9c7ac and dbdd8d6). Since item K10 the committed blob of `certc_x.py` is the edited script, LF sha256 `d5ec77e17553959b61be1a2548b55aa1304ce78dece96797b5be191d65ce2cb1` (the blob at 8cd0566), which was run as an uncommitted overlay on a `git archive` export of b67b81e; its output is `out/2026-11-28-K10-b67b81e/certc_x.out` (note added 2026-11-29, R3 checker item 6, adversary item 7, arbiter item 3). Both reviewers confirmed that the contents agree after removing carriage returns. The other recorded hashes match the blobs. The full table is in PROOF.md, Section 10, "Provenance".
- **Base commit.** All twelve outputs record `48794b4` ("uncommitted files under cert/: 1"), not a commit that contains the scripts.
- **LC-arc** has one effective implementation (GRID): the sympy row is tautological. **TC-n2a, TC-n3a, TC-n3c** are definitional in both implementations and carry no evidence.
- **C4** has two implementations only on [1/2 + 2⁻³⁰, 2/3]. On (1/2, 1/2 + 2⁻³⁰) only the exact proof of `certc_x.py` covers it; C4-half shows only F(1/2) = 0.
- **Pointwise rows**: note 2 now lists all 19 and the two non-rigorous ones.
- Requested for a later certificate run (not done here): an LF-normalized rerun at a committed state; a non-tautological LC-arc row in `ids.py`; an Arb row closing C4 on [1/2, 1/2 + 2⁻³⁰]; a row for the double-angle step of Lemma 8(i). See the R1 review response.

## R2 certificate run (2026-11-28): items N1–N5

Requested in the R1 review response. Base commit for N1: `dbdd8d6` (the HEAD named in the request). During the run, HEAD moved to `0e477c5`. That commit touches no file of this problem, so the folder of this problem is identical at both commits. The N2–N5 outputs record `0e477c5`, with their scripts uncommitted. To make them verifiable once committed, each output records the script's LF sha256 and its git blob id (`git hash-object`). These must equal the blob ids that `git ls-tree` reports for the committed scripts. Same tool versions as before: python 3.12.10, python-flint 0.7.1, mpmath 1.3.0, sympy 1.14.0, Windows 11. Nothing is used in a decision except exact arithmetic, Arb balls or mpmath.iv intervals.

### N1: LF-normalized rerun of the full suite

**Result: PASS.** The full suite was rerun with `run_cert.sh`, unchanged, in a fresh `git clone` of the repo at `dbdd8d6` (scratch directory, clean tree: 0 porcelain lines; every script `i/lf w/lf`). The run started at 2026-11-28T21:18:25Z and ended at 21:39:08Z. The outputs were copied unchanged to `out/2026-11-28-N1-dbdd8d6/`, together with `VERSIONS.txt`, the runner's stdout (`run_cert.log`) and the run window (`run_window_utc.txt`). The earlier outputs in this folder are untouched. **certq_x.py ran in full (N ≤ 8, 1233 s)**, so no N ≤ 4 fallback was needed.

`n1_check.py` → `out/2026-11-28-N1-dbdd8d6/n1_check.log` checks the request's pass conditions. All of them hold:
- every output records `commit dbdd8d66552e1807db3fc1ea8d7285af0691792c (uncommitted files under cert/: 0)`;
- every `script sha256` equals `git show dbdd8d6:<path> | sha256sum`, including `ids.py` 267b8ae4…, `ids_x.py` 835bd104… and `certc_x.py` 5ed0fe29…, the three that were CRLF before;
- every output ends `FINAL: PASS`;
- every body equals the 48794b4 archive line for line, after removing carriage returns and masking the `elapsed … s` timings of certq/certq_x;
- `certq.tsv` and `certq_x.tsv` are byte-identical to the archive after removing carriage returns.

The outputs contain CRLF in their Python-written bodies, because Python's text-mode stdout on Windows writes CRLF. A `.gitattributes` rule of the development repository (`text eol=lf` for this folder) stores them as LF. The hashes below are of the LF form.

Runtimes:

| Script | Runtime |
| --- | --- |
| certq | 52 s |
| ids | 7 s |
| ids_x | 3 s |
| certc | 3 s |
| certc_x | 1 s |
| certs2 | 3 s |
| certs2_x | 1 s |
| certq_x | 1233 s |
| ids_cmp, certc_cmp, certs2_cmp | 1 s each |
| certq_cmp | 2 s |

certq_cmp: 2771 rows (2619 enclosure comparisons), largest relative difference 3.204e−25, the same value as before.

LF sha256 of the archived N1 files:

| File | sha256 (LF) |
| --- | --- |
| certc.out | 4b4326f624b2785ccdc09beed472d107de8b17a183178f43640be76ba3153558 |
| certc_cmp.out | 8a3aac68b4e5e26e06e1292bf722ff2cc6380417b9d5c2ab9097f88c679f3730 |
| certc_x.out | ba0bfeb9edf62328475acb4da9eb45a153fe9fc3e3e12789af6682cafca82387 |
| certq.out | e7e473b1523abd61c8e1d31680cde430adf8d1d7e94d383f9bbded90cc81c659 |
| certq.tsv | bfe22aea51e6c86717377ebbd0dd095f5c236115b718e8e0e7b0759f9e558936 |
| certq_cmp.out | 56680d3bf6fc75334b760217cbf3ca3a3752f49158d7687c3630a9d67d0c463d |
| certq_x.out | 1a1399c8807ee28bcd6fbb48dc3515b096d108ec7046be7c549bb28a4bbc28d7 |
| certq_x.tsv | 9b28f83b9be38fc3638c6756b9f19d0a762403c114df59f3094725c8c93673b9 |
| certs2.out | fc3aa9f8d7baf6a65aed1dffbdf85ed6e8b59078fb834e4df2321601f8f01535 |
| certs2_cmp.out | 22a7d2bb4ef2dbbd05bf468c7ec15bc6d349ebd06f32371485a1490fe95f433a |
| certs2_x.out | 3dd5d2fa50c1bd7bf2032f8d4f0435021c37aa74a076fc5b1e22a0524a2d9bb4 |
| ids.out | e276f5ece2a85b33e21d680d52cf4bccecc7aaaf95dc988a33414314c815d478 |
| ids_cmp.out | 5e6fe9d68d535246fa44b4f6f7598a9b2fd14dfa45b1cf664c928a7f159b78a9 |
| ids_x.out | ffc72fbb0c54c34c81b9ec8a3ec17e355636894d818752aca457066a6eb0a388 |
| VERSIONS.txt | a9a53c632b957030ee58445b6d0444a17616326dffc77faf84792f688fb199f1 |
| n1_check.log | a90354a3134002cc7e28db9524938057a01bba37a8e7b87ab8d6eea56811eab6 |

(A first `n1_check` output was written into the scanned folder as `.out`. The check then scanned its own half-written file and reported FAIL on that file alone. It was deleted and rewritten as `.log`; no certificate output was affected.)

**Consequence.** The provenance defect of the R1 corrections (base commit 48794b4 without the scripts; three CRLF hashes) is resolved for the N1 archive. The archived values do not change. The top-level outputs in this folder remain the historical 48794b4 run.

### N2–N5: rows

Primary `certn.py` (sympy; python-flint Arb at 128 bits; brute force). Cross-check `certn_x.py`: no sympy and no flint, and no code shared with the primary. Comparison `compare_ids.py`: all 16 primary ids are present in the cross-check and both say PASS. The cross-check also has three extra ids: N3-exact, N3-cons and N5-neg. Archive: `out/2026-11-28-N2N5-r4/`. Line numbers count the header lines.

| Item | Id | Statement | `certn.out` line: primary | `certn_x.out` line: cross-check | Result |
| --- | --- | --- | --- | --- | --- |
| N2 | N2-phi | v = a²+b² > 0 ⇒ (a/√v)² + (b/√v)² = 1, so φ exists | 9: sympy | 10: exact grid in a, b | agree |
| N2 | N2-arc | a cos t + b sin t = √v cos(t−φ) with a = √v cos φ, b = √v sin φ | 10: sympy `expand_trig(sqrt(v)*cos(t-phi)) - (a cos t + b sin t) == 0`; the expression contains cos(t−φ) (asserted) | 9: cos(t−φ) := Re(e^{it}·conj e^{iφ}), exact Gaussian rationals; the residual has degree ≤ 2, 2, 1 in (u, w, r); 13³ GRID, a proof | agree |
| N2 | N2-frame | (t₁)ᵢ² + (t₂)ᵢ² = 1 − nᵢ², n = t₁ × t₂, for every orthonormal pair | 11: sympy on the quaternion chart of SO(3) (onto), with orthonormality checked | 11: exact Cayley chart Q = (I+S)⁻¹(I−S), degree ≤ 12 per parameter, 13³ GRID (a proof on a dense chart, extended by continuity) | agree |
| N2 | N2-spec | a = (t₁)ᵢ, b = (t₂)ᵢ give v = vᵢ = 1 − nᵢ² in (8.2) | 12 | 12 | agree |
| N3 | N3-deriv | the stated F′ is dF/dm on 0 < m < 2/3 | 13: sympy `diff`, each term and the sum (m = x²) | 13: chain rule with the coefficients reduced in ℚ; 16 (N3-cons): consistency gate only (mpmath.diff, 60 digits, 5 points, discrepancy ≤ 1.1e−59), not a decision | agree |
| N3 | N3-F0 | F(1/2) = 0 | 14: sympy exact | 17: exact in ℚ(√3), ℚ(√2): (√3/2 + i/2)³ = i and ((√2/2)(1+i))² = i | agree |
| N3 | N3-arb | the Arb ball (primary) and the mpmath.iv interval (cross-check) of the stated F′ on [1/2, 1/2+2⁻³⁰] lie below 0; the enclosure alone establishes this, and the extra conjuncts of the PASS flags (the two-point tie in the primary, `ok_lin` of N3-exact in the cross-check) can only make the row fail (PROOF.md §10.2 note (h)) | 15: Arb ball containing the interval: F′ ∈ [−3.1961524 ± 3.91e−8]. The Arb formula is tied to the sympy F′ at m = 1/2 and m = 3/5 | 15: mpmath.iv (40 digits): F′ ∈ [−3.196152439087…, −3.196152416004…]; 14 (N3-exact): F′ < 0 ⟺ m(19 − 15m) > 0, exact (true on all of (0, 2/3)) | agree |
| N3 | N3-concl | F < 0 on (1/2, 1/2+2⁻³⁰] (mean value theorem) | 16 | 18 | agree |
| N4 | N4-cos | cos(2 arccos y) = 2y² − 1 | 17: sympy `expand_trig` | 19: GRID, e^{ix} = ((1−s²) + 2is)/(1+s²) = (1+is)²/(1+s²), y = (1−s²)/(1+s²) (that s ∈ [0,1] maps onto y ∈ [0,1] is a comment, not a check) | agree; class S since the R5 revision (implementation 1 applies the double-angle formula as a sympy rewrite rule; PROOF.md §10.2 note (h)) |
| N4 | N4-range | 2 arccos y ∈ [0, π] for y ∈ [0, 1]; 2y² − 1 ∈ [−1, 1] | 18: arccos 0 = π/2, arccos 1 = 0, arccos′ = −1/√(1−y²) | 20: sin 2x = 4s(1−s)(1+s)/(1+s²)² ≥ 0 on [0,1] (exact factorization; own Sturm count 0 on (10⁻⁹, 1−10⁻⁹)) | agree |
| N4 | N4-dbl | arccos(2y² − 1) = 2 arccos y, y ∈ [0, 1] | 19 | 21 | agree |
| N4 | N4-lem8 | y = √(m/v), 0 < m < v ≤ 1: arccos(2m/v − 1) = 2 arccos √(m/v) = h_l | 20 | 22 | agree |
| N4 | N4-hH | 0 < h_l ≤ H = 2 arccos √m | 21: m/v − m = m(1−v)/v ≥ 0 (sympy) | 23: arccos decreasing (x = 2 atan s increasing, y decreasing in s); the same identity, exactly | agree |
| N4 | N4-half | cos 2x = 2cos²x − 1 (the rearrangement cos²x = (1 + cos 2x)/2 and the equivalence cos²(t−φ) ≥ m/v ⟺ cos(2t−2φ) ≥ 2m/v − 1, printed in the outputs, are by hand) | 22: sympy `expand_trig` | 24: GRID | agree; class S since the R5 revision (implementation 1 applies the formula as a sympy rewrite rule; PROOF.md §10.2 note (h)) |
| N5 | N5-ceil | chain minimum = ⌈L/2⌉x₍₁₎² + ⌊L/2⌋x₍₂₎² | 23: brute-force enumeration of all chains, exact integers (common denominator), 480 cases, test vectors from `random.Random(20261128)` | 25: dynamic programming over the last index, Fractions, 560 cases, test vectors from `random.Random(777)` | agree; the two implementations run different test vectors, so class P (numerical) since the R3 revision |
| N5 | N5-psi | chain minimum = (L mod 2)ψ_{N−1} + ⌊L/2⌋ψ_{N−2} (N = 2: ψ₀ = ‖x‖²) | 24: ψ_M by subset enumeration (R1-subset definition) | 26: ψ from a selection of the two smallest squares | agree; different test vectors (as N5-ceil), class P since the R3 revision |
| N5 | N5-neg | negative control: the R1 checker's form ⌈L/2⌉ψ_{N−1} + ⌊L/2⌋ψ_{N−2} equals the chain minimum plus ⌊L/2⌋x₍₁₎², so it fails for every L ≥ 2 when x₍₁₎ ≠ 0; the script counts only odd L ≥ 3 (corrected 2026-11-28, R2 adversary item 1 and checker item 1: this cell said "fails for odd L ≥ 3") | — | 27: fails in 123 odd-L cases (even L is not counted) | as expected |

N5 ranges: N = 2..6 and L = 1..8, tested on random rationals and on vectors with ties, zeros, sign ties and an all-equal vector. This is a finite check only; the hand proof of Prop. 1.1(i) covers all N and L.

**Mutation tests** (run in the scratch directory, not archived). A deliberately wrong statement must turn the relevant rows to FAIL. Results:
- `certn.py`: coefficient −2 in place of −3 in F′; a wrong second term; a wrong Arb formula; an Arb interval stretched to [1/2, 2/3 − 10⁻⁹]; cos(t+φ) in place of cos(t−φ); 2y² + 1 in place of 2y² − 1; ⌊L/2⌋ in place of ⌈L/2⌉. Each failed as expected; the cos(t+φ) mutation was stopped by the assertion that the checked expression contains cos(t−φ).
- `certn_x.py`: a sign error in the arc residual; coefficient −1 or −2 in the iv F′; the DP without the condition i ≠ j; 2y² − y in place of 2y² − 1. Each failed as expected.

**Superseded trial archives (kept, not used).**
- `out/2026-11-28-N2N5/`: its N3-deriv fallback branch compared sympy's derivative with a second hard-coded formula instead of the stated F′, so a wrong F′ could have passed. That PASS came from the first branch, which compares with the stated F′, but the script was fixed and rerun.
- `out/2026-11-28-N2N5-r2/`: written before the N3-cons gate was added.
- `out/2026-11-28-N2N5-r3/`: FINAL: FAIL from a quoting syntax error in `certn_x.py`. No mathematical row failed.

### Classes after N2–N5 (replaces the class lists of the R1 corrections above; itself replaced by "Classes after the R2 revision" below)

| Class | Rows | Change |
| --- | --- | --- |
| C (two implementations, each establishing the statement) | every cited row not listed under P or S; **LC-arc** (N2 + GRID); **C4 on all of (1/2, 2/3]**: implementation A is Arb (C4-arb on [1/2+2⁻³⁰, 2/3], and N3-arb with N3-F0 and N3-deriv on [1/2, 1/2+2⁻³⁰]); implementation B is exact (certc_x C4-trig/fact/range/sturm on (1/2, 2/3], and certn_x N3-exact/N3-arb); **new rows N2-\*, N3-\*, N4-\* (the double-angle step of Lemma 8(i)), N5-\*** (N5 is finite: N ≤ 6, L ≤ 8) | LC-arc moves S → C; C4 is no longer split; N-rows added |
| P (second implementation pointwise only) | the 19 rows of note 2 (unchanged) | none |
| S (at most one effective implementation) | TC-n2a, TC-n3a, TC-n3c (definitional; 3 rows) | LC-arc removed |

**Lean candidates.**
- N4-half and N4-cos: `Real.cos_sq`, `Real.cos_two_mul`.
- N4-dbl: `Real.arccos_cos` with 2 arccos y ∈ [0, π].
- N3-exact: `nlinarith` or `polyrith` for m(19 − 15m) > 0 on [1/2, 1/2 + 2⁻³⁰].
- N5 for fixed small N, L: `decide` is too large over ℚ. The general statement is a short induction (pairs of consecutive positions).
- N2-frame: `ring` / `linear_combination` from the orthonormality relations.

### Classes after the R2 revision (2026-11-28; text only; replaces "Classes after N2–N5"; superseded by "Classes after the R4 revision" below, kept as the record)

Review round R2 (the R2 checker report, the R2 adversary report, the R2 arbiter report, commit `c17c87b`) found class-C rows whose second implementation does not establish the statement. In the R2 revision no script or output was changed; the rows were relabelled. Afterwards item K10 (2026-11-28) corrected rows C4-sturm and C4-fact of `certc_x.py` and reran certc in `cert/out/2026-11-28-K10-b67b81e/` (row K10/K11 above). Details and reasons: PROOF.md §10.2 (class lists and notes (e)–(g)) and the R2 review response.

| Class | Rows | Change |
| --- | --- | --- |
| C (two implementations, each establishing the statement) | every cited row not listed under P or S; the frame part of (8.2) (N2-frame, N2-spec); C4 on all of (1/2, 2/3] (implementation A: Arb, C4-arb with N3-arb, N3-F0 and the sympy N3-deriv; implementation B: exact, C4-arb of certc_x, the conjunction of the class-S sub-rows C4-trig, C4-fact, C4-range, C4-sturm, with the hand step of PROOF.md §10.2 note (h), rule (iii)); N3-F0, N3-arb, N3-concl; N4-cos, N4-range, N4-dbl, N4-hH, N4-half; C-2.2 and B-step5 (finite ranges only) | RAND no longer counts as establishing a statement, and the criterion below is applied to every GRID row; 44 rows moved out in R2; C4-sturm moved back after item K10; 7 more moved out in the R3 revision (N5-ceil, N5-psi to P; C4-trig, C4-fact, C4-range, C4-sturm, K-ab to S): 50 out in all |
| P (second implementation at sample points only, or both implementations on different finite samples; 42 rows; numerical) | the 19 JET/INT/value rows of note 2; the 17 cited rows whose implementation 2 is RAND only: P3-dom, B-comm2..5, B-book2..5, B2-alg, B3-alg, LM-I5a, LM-I5b, LM-I5e, LM-M2, TC-n2b, TC-n3b; C1-sign (100-point grid), S2-act (15 × 10 grid) and S2-sbinc (20-point grid, hand-typed derivative numerator); LM-F0 (its GRID part restates the encoding; its integration check LM-F0i is pointwise); N5-ceil, N5-psi (different test vectors in the two implementations; R3) | 21 rows added in R2, 2 in R3 |
| S (at most one effective implementation; 30 rows; not certified) | TC-n2a, TC-n3a, TC-n3c (definitional); LC-arc and N2-arc (the trigonometric part of (8.2) is the cosine subtraction formula, which every implementation takes as a primitive); N4-lem8 (substitution; both sides of the check are the same expression); C2-zero, C3-m, C4-half (implementation 2 is a hard-coded pass: `certc_x.py`, `report(..., True, ...)`); N3-deriv (implementation 2 applies the chain rule in a comment and decides two coefficient identities); N3-exact (only in `certn_x.out`); N2-phi (v is defined as a² + b²); LM-I5c, LM-I5d, EO, K-sum, K-per, K-even, K-ref, K3-ref, L1b-x (instances of the GRID primitives or of the definitions of cosh and exp; criterion below); C3-l0 (implementation 2 multiplies hand-typed values; F(1/2) = 0 is row N3-F0), S2-q (the double-angle formula, a primitive; both sides are 2*c*s in certs2_x.py), S2-cosb (implementation 1 compares an expression with itself), S2-red1 (the subtraction formula with the values of S2-p, S2-q and S2-cosb substituted); since the R3 revision also C4-trig, C4-fact, C4-range, C4-sturm (only in `certc_x.out`; C4-range also checks hand-typed values) and K-ab (a substitution of the definitions of a, b) | 22 rows added (23 in the R2 revision; C4-sturm, which then coded 27m² − (29/2)m + 1 instead of the stated 27m² − (31/2)m + 1, scripts/out/r2_certc_rows.log, left after its correction in item K10) |

**Criterion of the R2 revision (replaced in the R4 revision by the strict rule below).** An implementation establishes an identity when (1) its check is a proof within its method, computed from the statement as written (symbolic zero; GRID on a grid exceeding the degree bounds; exhaustive; exact algebra; Sturm; rigorous enclosure for an inequality), not a hard-coded pass, a comparison of an expression with itself, or a check of hand-typed values; and (2) the identity is not a definition of its quantities or an instance of a primitive of the method. GRID primitives: cos x = Re e^{ix}, sin x = Im e^{ix}, e^{i(x±y)} = e^{ix}e^{±iy} (complex multiplication and conjugation), e^{iπ} = −1, e^{iπ/2} = i, e^{2πi} = 1, and the encoding ex(−w) = 1/ex(w) with ch, sh defined from ex; sympy's expand_trig uses the same addition formulas. Test for (2): if the residual, expanded with the primitives, vanishes for arbitrary (non-unit) Gaussian rationals with every summand matched by an identical summand of the other side and no cancellation between summands, the row restates the primitives (class S). Vanishing for non-unit inputs after cancellation between summands (LM-I1, LM-I3) meets the criterion; a residual that needs unit modulus meets it too.

Every GRID row of `ids_x.py` and `certn_x.py`, by this criterion: class C: E-tri, L1b-sq, L1b-den, LS-den, LS-jac, N4-cos, N4-half (need unit modulus); E-82, E-sin1, E-sin2, E-sin3, N2-frame (no angle encoding); LM-I1, LM-I3 (cancellation between summands). Class S: LC-arc, N2-arc, LM-I5c, LM-I5d, EO, K-sum, K-per, K-even, K-ref, K3-ref, L1b-x, and K-ab since the R3 revision (it encodes the angle; its residual is a substitution of a = κ sin φ, b = κ cos φ). Class P: LM-F0 (GRID part restates the encoding; integration check pointwise). Not cited: LM-I2 (would be C), LM-M3s4 and FOLD-* (would be S). Applied to every cited row, including every row of `certc_x.py` and `certs2_x.py` and the matching rows of `certc.py` and `certs2.py`: class C: C3-equiv, S2-p (need unit modulus); S2-cos2a, S2-cosb2, S2-red2, S2-q1, S2-sbend, S2-sq (identities with cancellation on grids larger than their degrees); S2-cubic, S2-disc (factorization or discriminant in implementation 1, Sturm in implementation 2; both give the sign used). Class P: C1-gpp, C2-third, C3-lp, S2-dpp (JET); C1-sign, S2-act, S2-sbinc (finite grid). Class S: C2-zero, C3-m, C4-half (hard-coded); C3-l0, S2-q, S2-cosb, S2-red1 (reasons in the table above); C4-trig, C4-fact, C4-range, C4-sturm (one implementation each, rule (iii) of PROOF.md §10.2 note (h); their checks are otherwise sound: C4-trig needs unit modulus, C4-fact has 200 distinct points, C4-sturm counts roots of the stated polynomial with a calibrated endpoint convention and p(2/3) = 8/3 > 0, while C4-range checks hand-typed endpoint values). C4 stayed class C (until the R4 revision) through its two implementations as wholes (rule (iii)).

Not cited by any step and not classed: N3-cons, N5-neg, LM-I2, LM-M3s4, and the P3-* and FOLD-* rows. LM-M3s4b (RAND) belongs to an alternative not used in PROOF.md.

### Classes after the R3 revision (2026-11-29; text only; amends "Classes after the R2 revision" above; superseded by "Classes after the R4 revision" below, kept as the record)

Review round R3 (the R3 checker report, the R3 adversary report, the R3 arbiter report, commit `8cd0566`) found class-C labels that the criterion does not support. No script or output changed. Seven rows were relabelled:
- **N5-ceil, N5-psi → class P** (status numerical). `certn.py` and `certn_x.py` draw different test vectors (seeds 20261128 and 777), and the comparison checks only the PASS flags, so neither implementation reproduces the other.
- **C4-trig, C4-fact, C4-range, C4-sturm → class S.** Each exists only in `certc_x.out`; `out/2026-11-28-K10-b67b81e/certc_cmp.out` lists them as "extra cross-check ids". This is rule (iii) of PROOF.md §10.2 note (h): a cited row in one output only is class S, as N3-exact already was. C4-range is also a check of hand-typed endpoint values, as C3-l0 is. **C4 itself stayed class C** (until the R4 revision, below): implementation A is C4-arb of `certc.out` with N3-deriv, N3-F0, N3-arb, N3-concl of `certn.out`, and implementation B is C4-arb of `certc_x.out`. The steps implementation B takes from its comments (angle ranges and monotonicity of cos; 3a > 1 ⟺ 27m/2 > 1) and the reason they were accepted were stated in PROOF.md §10.2 note (h), rule (iii); that acceptance is withdrawn in the R4 revision.
- **K-ab → class S.** The GRID row encodes the angle, and its residual is a substitution of the definitions a = κ sin φ, b = κ cos φ (ab/a = b), as in N4-lem8 and N2-phi.

C-2.2 stayed class C (until the R4 revision, below), but only on the finite range stated in Table 1. CERT-Q is numerical (note 1). Counts after the R3 revision (superseded below): **class P 42 rows** (the 40 above plus N5-ceil, N5-psi); **class S 30 rows** (the 25 above plus C4-trig, C4-fact, C4-range, C4-sturm, K-ab). Since the version reviewed in R1, 50 rows have left class C (44 in the R2 revision, minus C4-sturm returned after item K10, plus 7 now). The table and the criterion paragraph of "Classes after the R2 revision" above were edited in place to these classes and counts. Claim records: class C is MZ-C (certified); class P and CERT-Q are row MZ-CP (numerical); class S rows are not certified and have no claim record.

### Classes after the R4 revision (2026-11-29; text only; replaces the class lists and the criterion of the two sections above; its class lists are superseded by "Classes after the R5 revision" below, kept as the record)

Review round R4 (the R4 checker report, the R4 adversary report, the R4 arbiter report, commit `5a17ec5`) found class-C labels that rest on steps the scripts take from comments or from hand-typed values (N3-concl, C4, C-2.2, S2-cubic, S2-disc). No script or output changed. The criterion and its exceptions are replaced by **one strict rule, with no exceptions** (PROOF.md §10.2, note (h)): a cited row is class C (certified) only if each of its two implementations executes every step of the stated claim in code, with no hand step, no step left to a comment, no hand-typed intermediate or anchor value and no reliance on a class-S or class-P row; otherwise it is class P (sample points or finite samples only) or class S (at most one effective implementation). The proof principle of each method (the GRID degree bound and angle encoding, complete enumeration for EXH, Sturm's theorem, the enclosure property of Arb and mpmath.iv, sympy's simplifier) is part of the method and not a step of a row's claim; every other inference is.

Twelve rows move from class C to class S, each for the reason given in PROOF.md §10.2 note (h): **C4** (implementation 1: the monotonicity behind the box bound `Fup` and the mean value theorem are comments; implementation 2: the angle ranges and monotonicity of cos, and 3a > 1 ⟺ 27m/2 > 1, are comments), **N3-concl** (mean value theorem a comment; implementation 2 rests on the chain rule of N3-deriv and on N3-exact), **N3-F0** (implementation 2: the angle from z³ = i, z² = i is a comment), **N4-range** (monotonicity of arccos a comment), **N4-dbl** (injectivity of cos on [0, π] a comment), **N4-hH** (monotonicity of arccos a comment, or two sample pairs), **N2-frame** (the passage from the quaternion map or Cayley chart to every orthonormal pair is a comment), **N2-spec** (rests on N2-frame and on the class-S row N2-arc), **C-2.2** (implementation 1: the rewriting in d = K − M is a comment), **B-step5** (implementation 2: point masses suffice by a comment), **S2-cubic** and **S2-disc** (implementation 2: hand-typed sign anchors; implementation 1: factorization or discriminant only).

| Class | Rows | Count |
| --- | --- | --- |
| C (certified until the R5 revision, below; claim record MZ-C) | L1b-sq, L1b-den, LS-den, LS-jac, C3-equiv, N3-arb, N4-cos, N4-half, LM-I1, LM-I3, E-82, E-tri, E-sin1, E-sin2, E-sin3, S2-p, S2-q1, S2-cos2a, S2-cosb2, S2-red2, S2-sbend, S2-sq | 22 |
| P (numerical; claim record MZ-CP) | unchanged: the 42 rows of the R2 and R3 sections above | 42 |
| S (not certified; no claim record) | the 30 rows of the R2 and R3 sections above, and C4, N3-concl, N3-F0, N4-range, N4-dbl, N4-hH, N2-frame, N2-spec, C-2.2, B-step5, S2-cubic, S2-disc | 42 |

Since the version reviewed in R1, 62 rows have left class C (44 in the R2 revision, minus C4-sturm returned after item K10, plus 7 in the R3 revision and 12 now): 23 to class P and 39 to class S (69 rows, 46 to class S, after the R5 revision below). CERT-Q stays numerical (note 1). No theorem status changes: every theorem rests on its hand proof (status proposed).

### Classes after the R5 revision (2026-11-29; text only; replaces the class lists of the section above; its class lists and certified statements are superseded by "Classes after the R6 revision" below, kept as the record)

Review round R5 (the R5 checker report, the R5 adversary report, the R5 arbiter report, commit `ce212df`) found three class-C rows in which an implementation takes a step of the stated claim by hand (LS-jac, S2-cos2a, E-sin1), and that implementation 1 of three class-C rows (N4-cos, N4-half, S2-p) is sympy's `expand_trig`, which applies the claimed formula as a rewrite rule. No script or output changed, and the rule of PROOF.md §10.2 note (h) is unchanged. Seven rows move from class C to class S, each for the reason given in PROOF.md §10.2 note (h): **LS-jac** (implementation 2 types the four partial derivatives by hand and checks only their determinant), **S2-cos2a** (both implementations type 2cos²α − 1 as `2*ca2 - 1`; the double-angle step is in no code), **E-sin1** (both implementations type cos γ from (8.4) and (1 − cos γ)/2; the solution of (8.4) and the half-angle formula are in no code), **N4-cos**, **N4-half**, **S2-p** (implementation 1 applies the double-angle formula as a rewrite rule, as `expand_trig` does for LC-arc and N2-arc, PROOF.md §10.2 note (e)), and **L1b-sq** (its first identity is the double-angle formula rearranged and multiplied by r²/2, which sympy applies as a rewrite rule in the branch that executes, `sp.simplify`; corrected in the R6 revision, R6 checker item 4: this said "can apply only as a rewrite rule", but the exponential rewriting of `zero()`, which does not run, would also reduce the residual to 0). A sweep of the remaining class-C rows against the rule and against note (e) moved no other row (for LM-I1 that sweep was wrong as executed; see the R6 section below).

| Class | Rows | Count |
| --- | --- | --- |
| C (certified until the R6 revision, below; claim record MZ-C) | L1b-den, LS-den, C3-equiv, N3-arb, LM-I1, LM-I3, E-82, E-tri, E-sin2, E-sin3, S2-q1, S2-cosb2, S2-red2, S2-sbend, S2-sq | 15 |
| P (numerical; claim record MZ-CP) | unchanged: the 42 rows of the R2 and R3 sections above | 42 |
| S (not certified; no claim record) | the 42 rows of the section above, and LS-jac, S2-cos2a, E-sin1, N4-cos, N4-half, S2-p, L1b-sq | 49 |

**Certified statement of each class-C row (until the R6 revision; the current list is in the section below).** The claim certified is exactly the statement below (PROOF.md §10.2, note (h)). Wider wording printed in the archived outputs, or given in Table 1 before the R5 revision, is not what is certified; the outputs are archived and are not edited.
- L1b-den: −|r e_φ − ρ e_θ|²/2 = −(r²+ρ²)/2 + rρ cos(φ−θ).
- LS-den: −r²cos²t/(2α²) − r²sin²t/(2β²) = −r²/(2β²) + κ(r)cos²t, with κ(r) = (r²/2)(β⁻² − α⁻²).
- C3-equiv: (27/2)sin²ρ − 4(1 − (3/2)cos²ρ) = (15/2)sin²ρ + 2.
- N3-arb: the Arb ball (`certn.py`, 128 bits) and the mpmath.iv interval (`certn_x.py`, 40 digits) of the stated F′(m) = −3√(3/2)/(2√m √(1 − 3m/2)) + 1/(√m √(1 − m)) over [1/2, 1/2 + 2⁻³⁰] lie below 0. The enclosure alone establishes this; the two-point tie with the sympy F′ in `certn.py` and the conjunct `ok_lin` of N3-exact in `certn_x.py` can only make the row fail.
- LM-I1: cos(c+g/2) − cos(c−g/2) = −2 sin c sin(g/2).
- LM-I3: cos²(H−x) − cos²(H+x) = sin 2H sin 2x.
- E-82: Σ_l c_l² = ‖t₁‖² − ‖t₂‖² + 2i t₁·t₂, with c_l = (t₁)_l + i(t₂)_l.
- E-tri: |v_i e^{iA} + v_j e^{iB}|² = v_i² + v_j² + 2v_iv_j cos(A−B).
- E-sin2: (v²−(v_i−v_j)²)/(4v_iv_j) = (v²−4x²)/(4((1−v/2)²−x²)), with v_i = 1−v/2+x, v_j = 1−v/2−x.
- E-sin3: d/dy [(v²−4y)/(4((1−v/2)²−y))] = −(1−v)/((1−v/2)²−y)², with y = x².
- S2-q1: 1 − (2m−1)² = 4m(1−m).
- S2-cosb2: 1 − sin²β = 4(1−v)/(2−v)², with sin β = v/(2−v).
- S2-red2: (4m−2+v) − [2p√(1−v) + qv] = 2p(1−√(1−v)) + v(1−q), with p = 2m−1, q = 2√(m(1−m)).
- S2-sbend: v/(2−v) = (1−m)/m at v = 2−2m.
- S2-sq: [4m(1−m) − ((1−m)/m)²]m² = (1−m)(4m³+m−1).

Since the version reviewed in R1, 69 rows have left class C (44 in the R2 revision, minus C4-sturm returned after item K10, plus 7 in the R3 revision, 12 in the R4 revision and 7 now): 23 to class P and 46 to class S. CERT-Q stays numerical (note 1). No theorem status changes: every theorem rests on its hand proof (status proposed).

### Classes after the R6 revision (2026-11-29; text only; replaces the class lists and certified statements of the section above)

Review round R6 (the R6 checker report, the R6 adversary report, the R6 arbiter report, commit `7cce3bf`) found class-C rows that, under the rule of PROOF.md §10.2 note (h) as the R5 revision applied it, have one effective implementation. No script or output changed. Five rows move from class C to class S, each for the reason given in PROOF.md §10.2 note (h): **LM-I1** (in the branch of `zero()` that executes, `sp.simplify`, sympy rewrites the left side directly into the right side by its sum-to-product rule, fu's TR9; implementation 2 derives it), **E-82** (the GRID check computes each square with the primitive complex multiplication and compares the regrouped sum: the definition of the complex square), **S2-red2** (the definition p = 2m − 1 and a regrouping of identical summands, as for K-ab), **S2-sbend** (the substitution v = 2 − 2m, with the common factor 2 cancelled) and **S2-sq** (moved by the sweep: with m² cancelled, both sides multiply out to the same summands, one to one). A sweep of the remaining rows against the same two tests (one sympy rewrite rule as the only step; a residual that vanishes by substitution and regrouping, with no cancellation between summands of one side) moved S2-sq and no other row (PROOF.md §10.2 note (h), "Sweep (R6 revision)").

| Class | Rows | Count |
| --- | --- | --- |
| C (certified; claim record MZ-C) | L1b-den, LS-den, C3-equiv, N3-arb, LM-I3, E-tri, E-sin2, E-sin3, S2-q1, S2-cosb2 | 10 |
| P (numerical; claim record MZ-CP) | unchanged: the 42 rows of the R2 and R3 sections above | 42 |
| S (not certified; no claim record) | the 49 rows of the section above, and LM-I1, E-82, S2-red2, S2-sbend, S2-sq | 54 |

**Rows that are not classed.** Besides N3-cons and N5-neg (`certn_x.out`), nine rows exist in `ids_x.out` only (`ids_cmp.out` lists them as "extra cross-check ids"): LM-I5, LM-F0i and LM-M3s4i (Arb integration at sample points) and B-comm6, B-comm7, B-comm8, B-book6, B-book7, B-book8 (RAND, N = 6, 7, 8). No step cites them by id; each has one implementation and checks sample points only. They are unclassed and not certified, are not among the 106 classed rows, and where PROOF.md mentions them they are numerical evidence only (PROOF.md §10.2; added 2026-11-29, R6 adversary item 4, arbiter item 1).

**Certified statement of each class-C row.** The claim certified is exactly the statement below (PROOF.md §10.2, note (h)). Wider wording printed in the archived outputs, or given in Table 1, is not what is certified; the outputs are archived and are not edited.
- L1b-den: −|r e_φ − ρ e_θ|²/2 = −(r²+ρ²)/2 + rρ cos(φ−θ).
- LS-den: −r²cos²t/(2α²) − r²sin²t/(2β²) = −r²/(2β²) + κ(r)cos²t, with κ(r) = (r²/2)(β⁻² − α⁻²).
- C3-equiv: (27/2)sin²ρ − 4(1 − (3/2)cos²ρ) = (15/2)sin²ρ + 2.
- N3-arb: the Arb ball (`certn.py`, 128 bits) and the mpmath.iv interval (`certn_x.py`, 40 digits) of the stated F′(m) = −3√(3/2)/(2√m √(1 − 3m/2)) + 1/(√m √(1 − m)) over [1/2, 1/2 + 2⁻³⁰] lie below 0. The enclosure alone establishes this; the two-point tie with the sympy F′ in `certn.py` and the conjunct `ok_lin` of N3-exact in `certn_x.py` can only make the row fail.
- LM-I3: cos²(H−x) − cos²(H+x) = sin 2H sin 2x.
- E-tri: |v_i e^{iA} + v_j e^{iB}|² = v_i² + v_j² + 2v_iv_j cos(A−B).
- E-sin2: (v²−(v_i−v_j)²)/(4v_iv_j) = (v²−4x²)/(4((1−v/2)²−x²)), with v_i = 1−v/2+x, v_j = 1−v/2−x.
- E-sin3: d/dy [(v²−4y)/(4((1−v/2)²−y))] = −(1−v)/((1−v/2)²−y)², with y = x².
- S2-q1: 1 − (2m−1)² = 4m(1−m).
- S2-cosb2: 1 − sin²β = 4(1−v)/(2−v)², with sin β = v/(2−v).

Since the version reviewed in R1, 74 rows have left class C (44 in the R2 revision, minus C4-sturm returned after item K10, plus 7 in the R3 revision, 12 in the R4 revision, 7 in the R5 revision and 5 now): 23 to class P and 51 to class S. CERT-Q stays numerical (note 1). No theorem status changes: every theorem rests on its hand proof (status proposed).
