# Evidence notes for the Mallat–Zeitouni package

*Public copy: this file has been edited for wording only (notes on the internal working process reworded or removed); no statement, argument, number, status word or hash was changed. The reviewed version is archived privately.*

*Created 2026-11-29 in the R3 revision (R3 checker item 7). The referees worked blind to the review records, so this file copies into the package the evidence that `PROOF.md` relies on but that existed only in those records. The original files stay unchanged in the review records, which are not part of the public copy. Everything here is data copied from those files, with the decoding stated. Nothing here is a new computation, except the rerun of a referee's script stated in Section 6(c) (added 2026-11-29, R7 revision).*

## 1. The printed statement: glyph-level evidence (for `PROOF.md` §1.1)

**Source.** The PDF of [arXiv:1109.0489v2](https://arxiv.org/abs/1109.0489v2), Section 2. Each R1 referee read the PDF independently on 2026-11-28:
- the R1 adversary decompressed the page content streams and printed the font switches and string operands around the minimum and the definition of $\mathcal P$ (script `pdf_glyphs.py` and log `pdf_glyphs.log`, in the R1 adversary work files);
- the R1 checker extracted the text layer and printed each glyph that has no Unicode mapping as its decimal code in braces (`source_v2_text.txt`, in the R1 checker work files).

**Why the glyphs are needed.** The plain text layer drops the Greek letters and the TeX "not" overlay. So a printed $i_1\neq i_2$ comes out as "i1 = i2".

**Decoding.** The decoding uses the standard TeX font encodings. In cmmi (math italic) the codes are 0x12 = θ, 0x1B = σ, 0x11 = η. In cmsy (math symbols) they are 0x00 = minus, 0x14 = ≤, 0x15 = ≥, 0x18 = ∼, 0x32 ('2') = ∈, 0x36 ('6') = the negation slash of `\not`, and 0x50 ('P') = calligraphic $\mathcal P$. In cmr they are 0x0C = the "fi" ligature and 0x0D = the "fl" ligature. The context agrees with this decoding: in the adversary's log, font `R20` sets the math-italic letters $M$, $N$, $T$, $X$, $Y$, and font `R28` sets the relation symbols.

**The index chain under the minimum.** The adversary's log, stream 0, contains this token sequence (font switches in angle brackets):

```text
min <R22> i <R26> 1 <R28> 6 <R16> = <R22> i <R26> 2 <R28> 6 <R16> = <R22> ::: <R28> 6 <R16> = <R22> i <R30> N <R32> \x00 <R30> M
```

Each `<R28> 6` (the cmsy negation slash) is followed by `<R16> =`, so the operators are $\neq$. The subscript reads $i_1\neq i_2\neq\ldots\neq i_{N-M}$, with `\x00` the minus sign. The checker's text layer has the same sequence, independently: "min i 1 6 = i 2 6 = ::: 6 = i N {0} M". Here "6 =" is the slash and the equals sign, and {0} is the minus sign.

**The parameter and the variances.** The parameter θ is `\x12` in the log and {18} in the text layer (decimal 18 = 0x12). The variances σ are `\x1b` and {27}. The ordering symbol is `<R24> \x15` and {21}, that is ≥. So the source reads "$\sigma_i\ge\sigma_{i+1}$".

**The definition of $\mathcal P$ and Conjecture 1.** Stream 0 of the log contains:

```text
Let <R20> T <R14> ( <R20> \x12 <R14> ) <R24> 2P <R14> if <R20> T <R14> ( <R20> \x12 <R14> )iscomposedonlyofzeroesandones,i.e. <R20> T <R14> ( <R20> \x12 <R14> )isapermutationandrerectionmatrix.
```

Here `2P` in the symbol font is $\in\mathcal P$. The word printed as "rerection" is "reflection" with the fl ligature (code 0x0D; the checker's text layer shows "re{13}ection", decimal 13 = 0x0D). The display of Conjecture 1 follows in the same stream:

```text
Conjecture1. <R14> min <R22> \x12 <R24> E <R14> ( <R20> N;M;\x12 <R14> )=min <R22> T <R16> ( <R22> \x12 <R16> ) <R28> 2P <R24> E <R14> ( <R20> N;M;\x12 <R14> )= <R24> E <R14> ( <R20> N;M; <R14> 0)
```

That is, $\min_\theta\mathcal E(N,M,\theta)=\min_{T(\theta)\in\mathcal P}\mathcal E(N,M,\theta)=\mathcal E(N,M,0)$. This is the display quoted in `PROOF.md` §1.1.

**van Handel's numbers (stream 2).**

```text
0 <R20> : <R14> 17 <R24> \x18 <R20> E <R14> min( <R20> X <R16> 2 <R22> i <R14> ) <R20> <E <R14> min(~ <R20> X <R16> 2 <R22> i <R14> ) <R24> \x18 <R14> 0 <R20> : <R14> 19
```

This reads $0.17\sim E\min(X_i^2)<E\min(\tilde X_i^2)\sim0.19$, followed by "(note that Conjecture 1 does hold in this case)". The printed symbol is ∼ (cmsy 0x18). Two internal working notes render it as ≈.

**Limits.** The decoding is by font encoding and context. Neither R1 referee rendered the page as an image. The three later referee rounds compared the quotation in `PROOF.md` §1.1 with the ar5iv HTML rendering of the source and found that it agrees.

## 2. Row-by-row reasons for note (h) (for `PROOF.md` §10.2)

This table is copied from the R2 review response, section "Row by row", which was written 2026-11-28 by reading each residual from the lambdas of `cert/ids_x.py` and `cert/certn_x.py`. One row changed in the R3 revision, 2026-11-29: K-ab (marked). Updated in the R4 revision, 2026-11-29: the criterion is now the strict rule of `PROOF.md` §10.2, note (h), which replaces the earlier criterion and its rules (i)–(iii); the rows marked "R4" changed class. Updated in the R5 revision, 2026-11-29: the rows marked "R5" changed class (reasons in `PROOF.md` §10.2, note (h)). Updated in the R6 revision, 2026-11-29: the rows marked "R6" changed class or wording (reasons in `PROOF.md` §10.2, note (h)).

| Row | Residual with non-unit inputs | Verdict | Class |
| --- | --- | --- | --- |
| LM-I1 | vanishes after the cos·cos terms cancel | GRID derived (sum-to-product); but in implementation 1 the branch that executes (`sp.simplify`) rewrites the left side directly into the right side by sympy's sum-to-product rule, so it restates a primitive of sympy (R6) | S (R6) |
| LM-I2 | $x_d(x^2+y^2-1)$: needs unit modulus | GRID derived; its claim, like that of LM-I1, is a sum-to-product formula, which sympy's fu rule TR9 maps from the left side to the right side in one step (R6) | not cited (would be S, as LM-I1 since R6; this cell said "C (not cited)", R6 adversary item 6) |
| LM-I3 | vanishes after the squares cancel | derived (pairing identity) | C |
| LM-I5c | vanishes term by term: $\mathrm{Re}(-\bar z)=-\mathrm{Re} z$ and `ex(-w) = 1/ex(w)` | restates primitives | S |
| LM-I5d | vanishes: the definition of `ch` | definition | S |
| LM-M3s4 | vanishes: `ex(-w) = 1/ex(w)` | restates primitives | not cited (would be S) |
| LM-F0 | vanishes: $\mathrm{Re} \bar z=\mathrm{Re} z$, with $2\pi$ taken as the identity | the GRID part restates the encoding; the INT part is pointwise | P |
| EO | vanishes: $\mathrm{Re}(-z)=-\mathrm{Re} z$, and the definition of `ch` | restates primitives | S |
| FOLD-00/01/10/11, FOLD-CO | vanish: the definitions of `ch` and `sh` | definitions | not cited (would be S) |
| E-82 | no angle encoding; each $(p_l+\mathrm iq_l)^2$ is computed by the primitive complex multiplication and the sum is compared with the typed sum: the same summands, regrouped (R6; this cell said "derived") | the definition of the complex square, regrouped | S (R6) |
| E-tri | needs unit modulus ($\lvert z\rvert^2$ terms) | derived | C |
| E-sin1 | a rational identity in the typed $c=(v_i^2+v_j^2-v^2)/(2v_iv_j)$; the solution of (8.4) for $\cos\gamma$ and the half-angle formula $\sin^2(\gamma/2)=(1-\cos\gamma)/2$ are typed by hand in both implementations (R5) | hand-typed steps | S (R5) |
| E-sin2, E-sin3 | rational identities, no encoding; each residual vanishes only after cancellation between summands of one side. Grid points where a denominator vanishes are skipped: E-sin2 skips 13 of 169 points (at most 2 on any grid line), E-sin3 skips 2 of 169 (at most 1 on any grid line), so at least 11 of 13 points remain on every line, above the degree bound 6 (R6) | derived | C |
| K-sum | vanishes: multiplication by $\mathrm i^j$, terms regrouped into `ch` | restates primitives | S |
| K-per | vanishes: $z\cdot\mathrm i$ swaps $(x,y)$ up to sign; `ch` is even | restates primitives | S |
| K-even | vanishes: conjugation; `ch` is even | restates primitives | S |
| K-ref | vanishes: $\mathrm i\bar z$ swaps $x$ and $y$ | restates primitives | S |
| K-ab | **changed 2026-11-29 (R3 adversary item 11).** R2 read it as "a rational identity in free sinh values, with cancellation", class C. Read exactly: the row encodes the angle (`z = unit(tp); a, b = kap*sn(z), kap*cs(z)`), and its residual $2\kappa(\cos\varphi S_a-\sin\varphi S_b)-2ab(S_a/a-S_b/b)$ vanishes for non-unit inputs once $ab/a=b$ and $ab/b=a$ are substituted, and then each summand is matched by an identical one | a substitution of the definitions of $a$, $b$ (as in N4-lem8 and N2-phi) | S |
| K3-ref | vanishes: the $\mathrm i\bar z$ swap; terms match in pairs | restates primitives | S |
| L1b-sq | each of the two identities has the residual $R_1=R_2=(r^2/2)(x^2+y^2-1)$, which needs unit modulus; the coded residual is $R_1^2+R_2^2=(r^4/2)(x^2+y^2-1)^2$, of degree 4 in $r$ and 8 in the angle parameter, on a $5\times9$ grid: still a proof, since each square vanishes on the grid (corrected 2026-11-29, R5 adversary item 3: this cell gave $R_1$ as the coded residual) | GRID derived; but implementation 1 applies the double-angle formula, the first identity, as a sympy rewrite rule (R5) | S (R5) |
| L1b-x | vanishes: $\mathrm{Re}(\mathrm iw)=-\mathrm{Im} w$ | restates a primitive | S |
| L1b-den | needs unit modulus | derived | C |
| LS-den | $(r^2/(2\beta^2))(1-x^2-y^2)$: needs unit modulus. Points with $\alpha=0$ or $\beta=0$ are skipped (9 of the 25 pairs), which leaves a $4\times4$ product grid of $(\alpha,\beta)$ for a residual of degree 2 in each after clearing $\alpha^2\beta^2$ (R6) | derived | C |
| LS-jac | the determinant residual needs unit modulus, but the four partial derivatives are typed by hand (`ids_x.py`, line 214); the differentiation is in implementation 1 only (R5; this cell said only "needs unit modulus") | hand-typed intermediate | S (R5) |
| LC-arc | vanishes term by term: the subtraction formula | restates a primitive | S |
| N2-arc | vanishes term by term: the subtraction formula | restates a primitive | S |
| N2-frame | Cayley chart, no angle encoding; uses orthonormality | derived on the chart; the passage from the chart (and, in implementation 1, from the quaternion map) to every orthonormal pair is a comment (R4) | S |
| N4-cos | needs unit modulus: $\mathrm{Re} z^2=2x^2-1$ iff $x^2+y^2=1$ | GRID derived; implementation 1 (`expand_trig`) applies the formula as a rewrite rule (R5) | S (R5) |
| N4-half | needs unit modulus | GRID derived; implementation 1 (`expand_trig`) applies the formula as a rewrite rule (R5) | S (R5) |

Rows that are not GRID rows (from the same section of the R2 review response, updated 2026-11-29):
- **N2-phi:** $v$ is defined as $a^2+b^2$, and the check is $(a^2+b^2)/v=1$. This is definitional, so class S.
- **N4-hH (R4):** class S. Both implementations decide $m/v-m=m(1-v)/v\ge0$, but the monotonicity of $\arccos$ is a comment in implementation 1 and a check at two pairs of sample points in implementation 2; under the strict rule it is a step of the claim. (Until R4 it was called a primitive, class C.)
- **N4-lem8:** `certn_x.py` compares `2*(m/v) - 1` with `2*m/v - 1`, the same expression. Class S.
- **C2-zero, C3-m, C4-half:** implementation 2 is a hard-coded pass. Class S.
- **N3-deriv:** implementation 2 applies the chain rule in a comment and decides only two coefficient identities. Class S.
- **N3-exact:** only in `certn_x.out`. Class S (one output only; strict rule of `PROOF.md` §10.2, note (h); corrected 2026-11-29, R5 adversary item 9: this line cited the withdrawn rule (iii)).
- **C3-equiv:** the residual needs unit modulus. Class C.
- **C4-trig, C4-fact, C4-range, C4-sturm:** only in `certc_x.out`. Class S since 2026-11-29 (one output only; now the strict rule of `PROOF.md` §10.2, note (h)). In R2 C4-trig was class C because its residual needs unit modulus; that is still true of the residual, but the row has one implementation. C4-range is also a check of hand-typed endpoint values, as is C3-l0.
- **C3-l0:** implementation 2 multiplies hand-typed values. Class S.
- **R4 moves (2026-11-29), class S; full reasons in `PROOF.md` §10.2, note (h):** **C4** (implementation 1: the monotonicity behind its box bound and the mean value theorem are comments; implementation 2: steps ($\alpha$) and ($\beta$) are comments); **N3-concl** (mean value theorem a comment; implementation 2 is the chain rule of N3-deriv, N3-exact and N3-F0, without N3-arb); **N3-F0** (implementation 2: the angle from $z^3=\mathrm i$, $z^2=\mathrm i$ is a comment); **N4-range**, **N4-dbl** (monotonicity of $\arccos$, injectivity of $\cos$ on $[0,\pi]$: comments); **N2-spec** (implementation 2 rests on N2-frame and on N2-arc, class S); **C-2.2** (implementation 1: the rewriting in $d=K-M$ is a comment); **B-step5** (implementation 2: point masses suffice by a comment); **S2-cubic**, **S2-disc** (implementation 2: hand-typed sign anchors; implementation 1: factorization, discriminant).
- **R5 moves (2026-11-29), class S; full reasons in `PROOF.md` §10.2, note (h):** **LS-jac**, **L1b-sq**, **N4-cos**, **N4-half**, **E-sin1** (table above); **S2-cos2a** (both implementations type $2\cos^2\alpha-1$ as `2*ca2 - 1`; the double-angle step is in no code); **S2-p** (implementation 1 is `sp.expand_trig(sp.cos(2*r0))`, a rewrite rule). The remaining class-C rows were swept once more; none moved (for LM-I1 that sweep was wrong as executed: R6 below).
- **R6 moves (2026-11-29), class S; full reasons in `PROOF.md` §10.2, note (h):** **LM-I1**, **E-82** (table above); **S2-red2** (with $w=\sqrt{1-v}$ and $q$ free, the summands $v$, $-2pw$, $-qv$ match one to one, and $4m-2$ against $2p$ is the definition $p=2m-1$, as for K-ab); **S2-sbend** (the substitution $v=2-2m$, with the common factor 2 cancelled); **S2-sq** (moved by the R6 sweep: with $m^2$ cancelled against $((1-m)/m)^2$, both sides multiply out to the summands $4m^3$, $-4m^4$, $-1$, $m$, $m$, $-m^2$, matched one to one). The R6 sweep of the remaining eleven class-C rows moved S2-sq only; E-tri, L1b-den, LS-den and C3-equiv need unit modulus, LM-I3 needs cancellation of the squared terms (no single sympy rule maps its left side to its right side), E-sin2, E-sin3, S2-q1 and S2-cosb2 need cancellation between summands of one side, and N3-arb is an enclosure. Class C now has 10 rows.

## 3. The R1 adversary's floating-point check of the chain functional (for `PROOF.md` §1.1, note on the record, and §9)

These lines are copied from `attack_B.log` (R1 adversary work files), part (3). They are numerical (floating-point chamber quadrature) and no proof uses them.

```text
# (3) literal chain reading i1 != i2 != i3 at N = 3, M = 0: f(x) = 2 x_(1)^2 + x_(2)^2 (chamber quadrature)
  sigma=(3.0, 2.0, 1.0): E f(Y) = 1.9320312924 (trace 6); min over T of E f(TY) - E f(Y) = -1.11e-15
  sigma=(2.0, 2.0, 1.0): E f(Y) = 1.7097809270 (trace 5); min over T of E f(TY) - E f(Y) = -8.88e-16
  sigma=(2.0, 1.0, 1.0): E f(Y) = 1.3464006994 (trace 4); min over T of E f(TY) - E f(Y) = +0.00e+00
  sigma=(4.0, 1.0, 0.25): E f(Y) = 0.9635514069 (trace 5.25); min over T of E f(TY) - E f(Y) = -4.44e-16
```

## 4. Items not copied

- The `prover/` logs are now copied in Section 5 (R4 revision, 2026-11-29); the scripts `prover/check_small.py`, `prover/check_n3.py` and `prover/check_sync.py` are not copied.

- The first computation of the Šidák example (`PROOF.md` §8.5) is in the appendix of the R1 review response. It is not needed: the numbers cited are those of `scripts/r2_sidak_example.py` and its log `scripts/out/r2_sidak_example.log`, both outside the review records.
- `PROOF.md` §10 cites the R1 checker report and the R1 adversary report as the record that both R1 referees reran the fast certificates. Those reruns are superseded by the clean rerun N1 (`cert/out/2026-11-28-N1-dbdd8d6/`) and by the three full R3 reruns. No statement depends on them.

## 5. The `prover/` logs (for the "smallest case checked" column and the numerical notes of `PROOF.md`)

*Added 2026-11-29 in the R4 revision (R4 adversary item 9). The referees worked blind to the folder `prover/`, so the three logs that `PROOF.md` cites (Sections 2–8, the table of Section 9, Section 10.4 and Section 13) are copied here in full, unchanged; the originals are in `prover/`. Each heading gives two sha256 values: that of the committed blob at commit 2465a48, and that of the working copy, which has CRLF line ends on Windows (`core.autocrlf=true`); the text below is the same after removing carriage returns. Every line is floating-point evidence (status numerical) for $N\le3$ (and $N\le6$ for line G, $N\le12$ for lines V1–V3); no proof uses it.*

### `prover/check_small.log` (sha256 of the committed blob at commit 2465a48 of the development repository: `0e827aa18c89b8f5b1d05aa5ca89bb1bf693901b26716293739f450d76d6f451`; of the CRLF working copy on Windows: `74f743756a9eb9d654c047cd37839bb8bc61565a52da52781410e80febe02fef`)

```text
[ok] A1 Lemma 1 formula (L1.1), square: max abs diff 5.55e-17
[ok] A2 Lemma 1 monotone on [0,pi/4], square, rho=2: strictly increasing on a 51-point grid
[ok] B layer cake (2.1), N<=5: max abs diff 3.55e-15
[ok] C1 N=2 sigma=(2,1) E(I) closed vs quadrature: diff 1.27e-13
[ok] C2 N=2 sigma=(2,1) Q12: (B.2) vs closed form: diff 4.24e-22
[ok] C3 N=2 sigma=(2,1) Q12: Prop B2 vs closed form: diff 0.0
[ok] C4 N=2 sigma=(2,1) Q12: rotation second difference vs closed form: diff 9.81e-08  (Q12 closed = 0.416417188418)
[ok] C5 N=2 sigma=(2,1) monotone in theta on [0,pi/4]: E(0)=0.491510236  E(pi/4)=0.599683684
[ok] C1 N=2 sigma=(1,0.5) E(I) closed vs quadrature: diff 6.35e-14
[ok] C2 N=2 sigma=(1,0.5) Q12: (B.2) vs closed form: diff 2.12e-22
[ok] C3 N=2 sigma=(1,0.5) Q12: Prop B2 vs closed form: diff 0.0
[ok] C4 N=2 sigma=(1,0.5) Q12: rotation second difference vs closed form: diff 4.90e-08  (Q12 closed = 0.208208594209)
[ok] C5 N=2 sigma=(1,0.5) monotone in theta on [0,pi/4]: E(0)=0.245755118  E(pi/4)=0.299841842
[ok] C1 N=2 sigma=(5,0.3) E(I) closed vs quadrature: diff 1.04e-12
[ok] C2 N=2 sigma=(5,0.3) Q12: (B.2) vs closed form: diff 0.0
[ok] C3 N=2 sigma=(5,0.3) Q12: Prop B2 vs closed form: diff 6.78e-21
[ok] C4 N=2 sigma=(5,0.3) Q12: rotation second difference vs closed form: diff 3.54e-07  (Q12 closed = 4.48878289629)
[ok] C5 N=2 sigma=(5,0.3) monotone in theta on [0,pi/4]: E(0)=0.239065981  E(pi/4)=1.870303199
[ok] D0 N=3 sigma=(3,2,1) M=1 E(I): layer formula vs sphere quadrature: layer 1.606884860042  sphere 1.606882492
[ok] D1 N=3 sigma=(3,2,1) M=1 pair=(1,2) (B.2) vs Prop B2: Q by (B.2) = 0.251731482486  diff 4.24e-22
[ok] D2 N=3 sigma=(3,2,1) M=1 pair=(1,2) rotation second difference (layer formula): Q_rot 0.2517313900  diff 9.25e-08
[ok] D3 N=3 sigma=(3,2,1) M=1 pair=(1,2) layer formula vs sphere quadrature at theta=0.3: diff 5.88e-06
[ok] D1 N=3 sigma=(3,2,1) M=1 pair=(1,3) (B.2) vs Prop B2: Q by (B.2) = 1.16073814423  diff 1.69e-21
[ok] D2 N=3 sigma=(3,2,1) M=1 pair=(1,3) rotation second difference (layer formula): Q_rot 1.1607381156  diff 2.86e-08
[ok] D3 N=3 sigma=(3,2,1) M=1 pair=(1,3) layer formula vs sphere quadrature at theta=0.3: diff 5.24e-08
[ok] D1 N=3 sigma=(3,2,1) M=1 pair=(2,3) (B.2) vs Prop B2: Q by (B.2) = 0.365611831584  diff 0.0
[ok] D2 N=3 sigma=(3,2,1) M=1 pair=(2,3) rotation second difference (layer formula): Q_rot 0.3656117487  diff 8.29e-08
[ok] D3 N=3 sigma=(3,2,1) M=1 pair=(2,3) layer formula vs sphere quadrature at theta=0.3: diff 1.58e-08
[ok] D0 N=3 sigma=(3,2,1) M=2 E(I): layer formula vs sphere quadrature: layer 0.325146432338  sphere 0.325145985
[ok] D1 N=3 sigma=(3,2,1) M=2 pair=(1,2) (B.2) vs Prop B2: Q by (B.2) = 0.0352606670989  diff 5.29e-23
[ok] D2 N=3 sigma=(3,2,1) M=2 pair=(1,2) rotation second difference (layer formula): Q_rot 0.0352606468  diff 2.03e-08
[ok] D3 N=3 sigma=(3,2,1) M=2 pair=(1,2) layer formula vs sphere quadrature at theta=0.3: diff 4.43e-07
[ok] D1 N=3 sigma=(3,2,1) M=2 pair=(1,3) (B.2) vs Prop B2: Q by (B.2) = 0.425339311041  diff 0.0
[ok] D2 N=3 sigma=(3,2,1) M=2 pair=(1,3) rotation second difference (layer formula): Q_rot 0.4253389097  diff 4.01e-07
[ok] D3 N=3 sigma=(3,2,1) M=2 pair=(1,3) layer formula vs sphere quadrature at theta=0.3: diff 6.65e-08
[ok] D1 N=3 sigma=(3,2,1) M=2 pair=(2,3) (B.2) vs Prop B2: Q by (B.2) = 0.189592079435  diff 2.12e-22
[ok] D2 N=3 sigma=(3,2,1) M=2 pair=(2,3) rotation second difference (layer formula): Q_rot 0.1895919826  diff 9.68e-08
[ok] D3 N=3 sigma=(3,2,1) M=2 pair=(2,3) layer formula vs sphere quadrature at theta=0.3: diff 4.80e-08
[ok] E1 sigma=(2,1,0) M=2 plane (1,2): objective identically 0: values [0.0, 0.0, 0.0]
[ok] E2 sigma=(2,1,0) M=1 plane (1,3) (sigma_j=0): second difference vs B3(iii): Q_rot 1.816557  predicted 1.816557
[ok] E2 sigma=(2,1,0) M=1 plane (2,3) (sigma_j=0): second difference vs B3(iii): Q_rot 0.691931  predicted 0.691933
[ok] E2 sigma=(2,1,0) M=2 plane (1,3) (sigma_j=0): second difference vs B3(iii): Q_rot 2.000000  predicted 2.000000
[ok] E2 sigma=(2,1,0) M=2 plane (2,3) (sigma_j=0): second difference vs B3(iii): Q_rot 1.000000  predicted 1.000000
[ok] E3 sigma=(2,1,0) M=1 plane (1,2): equals N=2 value: Q_rot 0.4164167  N=2 closed 0.4164171884
[ok] F1 Theorem C, N=3 one-spike (a,b,b), 96 random T: min E(T)-E(I) = 2.109e-04
[ok] F2 Corollary C1(a), N=3 sigma=(3,2,1), all planes, M=1,2: nondecreasing on an 11-point grid of [0,pi/4]
[ok] G Lemma 4 identity, 4000 random cases, N<=6: max abs diff 1.78e-15
FAILED: none
exit 0
```

### `prover/check_n3.log` (sha256 of the committed blob at commit 2465a48 of the development repository: `cdce46ee93d1ee2eede5bff37d379d99255b4648302032cf0814fb30d1cea2b5`; of the CRLF working copy on Windows: `8d1744477c0d97a90c81012204487f820fe9faa1a2e08c8d2141faa8bf8384b3`)

```text
[ok] T1a Theorem A, repeated variance (a,a,b), N=3, 64 random T: min E(T)-E(I) = 3.116e-06
[ok] T1b Theorem D, distinct variances, N=3, 64 random T: min E(T)-E(I) = 1.001e-02
[ok] T2a Lemma 7 formula vs brute force, 80 circles: max abs diff 2.44e-05
[ok] T2b Lemma 7 inequality, 240 cases: min (reference - competitor) = 1.194e-03
[ok] T3 Lemma 8 arcs vs brute-force uncovered weight, 180 cases: max relative diff 5.28e-04
[ok] T4a Lemma 8(i): h_l <= H: max (h - H) = -5.048e-10
[ok] T4b Lemma 10 (gap lemma), frames with >= 2 active axes (4551 frames): min (gap - g_0) = 1.513e-05
[ok] T6a case n <= 2: image in R/pi Z has measure <= 2H (2963 frames): max (|S bar| - 2H) = -1.010e-09
[ok] T6b case n = 3, 0 covered: d_1 + d_2 <= 2H: max = -8.334e-02
[ok] T6c case n = 3, 0 uncovered: d_r + d_l <= 4H: max = -1.564e+00
[ok] T7 Proposition CAP, n = 0 active axes, kappa/2 in (0.0, 0.25, 1.0, 4.0, 16.0, 64.0, 1024.0): min log(U_tau / U_tau0) = 4.377e-02
[ok] T7 Proposition CAP, n = 1 active axes, kappa/2 in (0.0, 0.25, 1.0, 4.0, 16.0, 64.0, 1024.0): min log(U_tau / U_tau0) = 1.215e-02
[ok] T7 Proposition CAP, n = 2 active axes, kappa/2 in (0.0, 0.25, 1.0, 4.0, 16.0, 64.0, 1024.0): min log(U_tau / U_tau0) = 1.689e-05
[ok] T7 Proposition CAP, n = 3 active axes, kappa/2 in (0.0, 0.25, 1.0, 4.0, 16.0, 64.0, 1024.0): min log(U_tau / U_tau0) = 9.677e-01
[info] frames by number of active axes: {0: 397, 1: 1052, 2: 1514, 3: 3037}
[ok] T5 Lemma 11 (W1), 1500 random cases: min relative slack -6.355e-14
[ok] T5 Lemma 11 (W2), 1500 random cases: min relative slack -5.756e-16
[ok] T5 Lemma 11 (W3), 1500 random cases: min relative slack -8.133e-16
[ok] T5 Lemma 11 (W4), 1500 random cases: min relative slack -7.253e-16
FAILED: none
exit 0
```

### `prover/check_sync.log` (sha256 of the committed blob at commit 2465a48 of the development repository: `e51cad0ca1749e31d4629cef91976fbdb473e733f3245ad81fb79f05acc7d5c6`; of the CRLF working copy on Windows: `f210afac361513b3657a7fcead9bf6cec804bb03233f5867bf037ae00d6d4f1f`)

```text
# check_sync.py; python 3.12.10; numpy 2.5.5
[ok] U1 closure (8.3) and sum v_l = 2, 60000 random frames: max abs residual 2.22e-15
[ok] U2 formula for sin^2(gamma/2) and identity S2-red1, 39915 two-active frames: max abs diff 9.44e-16, 7.77e-16
[ok] U3 steps (1)-(4): max(d_i+d_j-2alpha) = -4.596e-14, max(gamma/2-beta) = -2.595e-10, max(beta-2rho0) = -6.669e-02, max(2alpha+beta-2rho0) = -1.544e-10
[ok] U4 (E.1): max(delta_i+delta_j+gamma/2-2rho0) = -8.722e-09; centre distance mod pi minus gamma: max 1.266e-11; union bound minus 2H: max -1.028e-09
[ok] U5 reference frame tau_0, m = 0.6: (E.1) holds with equality, lhs - 2rho0 = 0.0e+00
[ok] V1 [A,Sigma]_ij = a_ij(sigma_j - sigma_i), N in (2,3,9,12): max abs diff 4.44e-16
[ok] V2 (1/2)[A,[A,Sigma]]_ll = sum_k a_lk^2(sigma_k - sigma_l): max abs diff 1.78e-15
[ok] V3 bookkeeping identity (pair (l,k) with (k,l)): max abs diff 7.11e-15
[ok] V4 operator norm of the remainder R_3 of (4b) / bound (2|A|)^3 |Sigma| / 6: max ratio 0.4787
[ok] V5 P(K>=M) + p_j P(K=M-1) = P(#{l != i} >= M), n = 9, 200 random laws, all M: max abs diff 4.44e-16
FAILED: none
exit 0
```

## 6. The sympy runs of the R6 sweep (for `PROOF.md` §10.2, note (h))

*Added 2026-11-29 in the R7 revision (R7 checker item 2).* `PROOF.md` §10.2, note (h) ("Definitions and primitives" and "Sweep (R6 revision)"), decides the class of several rows partly on sympy runs. Those runs were recorded only in the R6 review response and the R6 checker report. Parts (a) and (b) copy them; the originals stay there unchanged, as the record. Part (c) is a rerun of the R7 adversary's replay script.

**(a) From the R6 review response, section "The sweep of decision 1 (remaining class-C rows)"** (python 3.12.10, sympy 1.14.0; the helper scripts of the R6 revision were not kept and are not part of the package). Copied verbatim:

- **S2-sq: fails test (2), moved to class S.** With m² cancelled against ((1−m)/m)², the left side is 4m³(1−m) − (1−m)² and the right side (1−m)·4m³ − (1−m)(1−m) (`certs2.py` line 46 codes it as `(1 - m)*(4*m**3 - (1 - m))`). Multiplied out, both sides are the summands 4m³, −4m⁴, −1, m, m, −m², one to one; sympy's `expand` of both sides gives −4m⁴ + 4m³ − m² + 2m − 1. No cancellation between summands of one side, so by the K-ab test the check restates.
- **E-tri, L1b-den, LS-den:** the third rewriting of `zero()` (`expand(expand_trig(expand(·)))`, rewrite rules and expansion only) does **not** reach 0; the residual left is the Pythagorean combination (for example v_i² sin²A + v_i² cos²A − v_i² + …). They need cos² + sin² = 1. Stay C. (The branch of `zero()` that executes in `cert/ids.py` for these rows is the first, `simplify`, which returns 0; the third branch is the primitives-only test of the sweep, as `PROOF.md` §10.2, note (h), now says; sentence added 2026-11-29, R8 adversary item 3.)
- **C3-equiv:** the residual is 6(sin²ρ + cos²ρ − 1); unit modulus in both implementations. Stays C.
- **LM-I3:** `simplify`, `trigsimp` and `fu` return its left side unchanged; TR9 and TR10i do not change it; TR8 and TR7 give (cos(2H−2x) − cos(2H+2x))/2, which is not the right side. No single rule maps the left side to the right side. The GRID residual with non-unit z_H = a+ib, z_x = c+id is (ac+bd)² − (ac−bd)² − 4abcd, which vanishes only after the a²c² and b²d² terms cancel. Stays C.
- **E-sin2, E-sin3:** rational; E-sin2 needs the cancellations (1−v/2+x) − (1−v/2−x) = 2x and the cross terms of (1−v/2+x)(1−v/2−x); E-sin3 needs the cancellation of the terms in y in the quotient-rule numerator. Stay C.
- **S2-q1:** 1 − (2m−1)² multiplies out to 1 − 4m² + 2m + 2m − 1: the constants cancel within one side. Stays C.
- **S2-cosb2:** (2−v)² − v² multiplies out with v² − v² cancelling within one side. Stays C.
- **N3-arb:** an enclosure; neither test applies. Stays C.

Supporting sympy facts (sympy 1.14.0): `simplify(cos(c+g/2) − cos(c−g/2))` returns `-2*sin(c)*sin(g/2)` (LM-I1, as the R6 checker found); `simplify(cos(d+g) − cos(d))` returns its input, while `TR9` of it returns `-2*sin(g/2)*sin(d + g/2)` (LM-I2); `simplify` of the LM-I2 residual is 0.

**(b) From the R6 checker report, item 1** (script `sympy_branch2.py` (R6 checker work files), sympy 1.14.0): on the left side `cos(c + g/2) - cos(c - g/2)` of LM-I1, `sympy.simplify.fu.TR9`, `trigsimp`, `futrig` and `simplify` all return `-2*sin(c)*sin(g/2)`.

**(c) Rerun of the R7 replay.** The R7 adversary replayed the sweep claims with `sweep_check.py` (R7 adversary work files) (the R7 adversary report, "Classes against note (h)"), and the R7 checker reproduced two of them (the R7 checker report, item 2). In the R7 revision that script was rerun unchanged on 2026-11-29 (command `python -I sweep_check.py`, in the R7 adversary work files; python 3.12.10, sympy 1.14.0). In each branch list, the four entries are the first four rewritings of `zero()` in `cert/ids.py`, in order (the third is `expand(expand_trig(expand(·)))`), and `True` means that the rewriting reduces the residual to 0. Complete output:

```
sympy 1.14.0
LM-I3 lhs: simplify -> cos(H - x)**2 - cos(H + x)**2 | trigsimp -> cos(H - x)**2 - cos(H + x)**2 | fu -> cos(H - x)**2 - cos(H + x)**2 | futrig -> cos(H - x)**2 - cos(H + x)**2
LM-I3 rhs: simplify -> sin(2*H)*sin(2*x) | fu -> sin(2*H)*sin(2*x)
LM-I3 residual branches [('simplify', True), ('simplify(expand_trig(expand))', True), ('expand(expand_trig(expand))', True), ('rewrite exp', True)]
LM-I1 lhs: simplify -> -2*sin(c)*sin(g/2)
E-tri branches [('simplify', True), ('simplify(expand_trig(expand))', True), ('expand(expand_trig(expand))', False), ('rewrite exp', True)]
E-tri lhs alone simplify -> v_i**2 + 2*v_i*v_j*cos(A_i - A_j) + v_j**2
L1b-den branches [('simplify', True), ('simplify(expand_trig(expand))', True), ('expand(expand_trig(expand))', False), ('rewrite exp', True)]
L1b-den lhs alone simplify -> -r**2/2 + r*rho*cos(phi - theta) - rho**2/2
LS-den branches [('simplify', True), ('simplify(expand_trig(expand))', True), ('expand(expand_trig(expand))', False), ('rewrite exp', True)]
LS-den lhs alone simplify -> -r**2*sin(t)**2/(2*beta**2) - r**2*cos(t)**2/(2*alpha**2) | rhs simplify -> r**2*(-alpha**2 + (alpha**2 - beta**2)*cos(t)**2)/(2*alpha**2*beta**2)
C3-equiv lhs after expand: 27*sin(rho)**2/2 + 6*cos(rho)**2 - 4 | simplify(lhs) -> 15*sin(rho)**2/2 + 2 | simplify(rhs) -> 15*sin(rho)**2/2 + 2 | residual simplify -> 0
E-sin2: lhs as built by subs -> (v**2 - 4*x**2)/((-2*v + 4*x + 4)*(-v/2 - x + 1)) | simplify(lhs) -> (-v**2 + 4*x**2)/((-v + 2*x + 2)*(v + 2*x - 2)) | simplify(rhs) -> (-v**2 + 4*x**2)/(4*x**2 - (v - 2)**2)
E-sin3: diff -> 4*(v**2 - 4*y)/(-4*y + 4*(1 - v/2)**2)**2 - 4/(-4*y + 4*(1 - v/2)**2) | simplify(diff) -> 4*(v**2 - (v - 2)**2)/(4*y - (v - 2)**2)**2 | simplify(rhs) -> 16*(v - 1)/(4*y - (v - 2)**2)**2
S2-q1: simplify(lhs) -> 4*m*(1 - m) | rhs -> 4*m*(1 - m)
S2-cosb2: simplify(1-sb^2) -> -v**2/(v - 2)**2 + 1 | rhs -> 4*(1 - v)/(v - 2)**2
```
