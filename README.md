# The Mallat–Zeitouni conjecture in dimension three, with partial results in all dimensions

> Disclosure: Human researcher assisted by AI systems during search, proof drafting, and verification. Internally audited and computationally verified, externally unrefereed.

**Expert verification required.** Verified so far with:

- **Internal review by AI referees:** eight rounds (2026-11-28 and 2026-11-29) on three Anthropic Claude models. Rounds 1–7 used a line-by-line checker (Opus) and an adversarial referee (Fable), joined from round 2 by a third independent referee (Sonnet). In round 8 all three referees ran on Sonnet. Every review in every round reported at least one issue, so no version received two reviews with zero issues. Round 8 verdicts: revise, revise, revise (2 major and 10 minor items in all; both major items were about which readings of the printed statement are claimed decided, and none was a false step or a gap in a proof). The fixes made after round 8 were checked item by item against the referees' items by an AI system that was not one of the referees, and the review was closed on 2026-11-29 without a further round.
- **Computer checks:** 10 computational steps are certified (two independent implementations, exact or interval arithmetic, outputs archived); 42 steps and a table of 2771 values of the second-variation coefficients are numerical; 54 cited steps are not certified. Every proof is written out by hand, and no proof depends on a computation.
- **Lean 4 / Mathlib:** nothing is formalized. No formalization has been attempted.

## Summary

Let $Y$ be a centred Gaussian vector in $\mathbb{R}^N$ with independent coordinates of variances $\sigma_1,\dots,\sigma_N \ge 0$. For $0 \le M \le N-1$, let $\psi_M(x)$ be the sum of the $N-M$ smallest of the numbers $x_1^2,\dots,x_N^2$. This is the squared error of keeping only the $M$ largest coordinates of $x$. In 2011, S. Mallat and O. Zeitouni ([arXiv:1109.0489](https://arxiv.org/abs/1109.0489), Conjecture 1) conjectured that the Karhunen–Loève basis (the coordinate basis, in which the coordinates of $Y$ are independent) minimizes the expected error over all orthonormal bases. In the form used here: $E \psi_M(TY) \ge E \psi_M(Y)$ for every orthogonal matrix $T$. The main result of the paper, Theorem D, proves the Mallat–Zeitouni conjecture (Conjecture 1 of [arXiv:1109.0489](https://arxiv.org/abs/1109.0489)) in dimension $N = 3$, for every choice of the three variances; every reading of the printed statement listed in the paper is decided at $N = 3$, except three readings of "a permutation and reflection matrix", which are left open. It also proves three partial results that hold in every dimension: a second-order expansion at the Karhunen–Loève basis for every spectrum with positive variances, optimality under block-orthogonal changes of basis when, in every block, all variances are equal except possibly one, which is larger than the others, and monotonicity along plane rotations. Every proof is complete and written out by hand.

A function $f$ on $\mathbb{R}^N$ is called *Schur²-concave* if $f(y) \ge f(x)$ whenever the vector of squares $(y_1^2,\dots,y_N^2)$ is majorized by $(x_1^2,\dots,x_N^2)$: both vectors have the same sum and, for every $k$, the sum of the $k$ largest entries of the first is at most that of the second. The function $\psi_M$ is Schur²-concave.

## Main results

**Theorem D (the conjecture for $N=3$; proved).** Let $N = 3$, let the variances be arbitrary and let $M \in \lbrace 0,1,2\rbrace$. Then for every $T \in O(3)$

```math
E\,\psi_M(TY)\ \ge\ E\,\psi_M(Y).
```

More generally, $E f(TY) \ge E f(Y)$ for every nonnegative Borel function $f$ on $\mathbb{R}^3$ that is Schur²-concave.

The case $M = 1$ was known (Lemma 1 of the source), and $M = 0$ is immediate, so the substantive case is $M = 2$. The proof combines a theorem of Pinelis (2014) on Gaussian smoothing, a reduction to weighted great circles of the sphere, and an elementary inequality for arcs of a circle.

**Theorem A ($N = 3$, a repeated variance; proved).** The same conclusion when two of the three variances are equal. It is a special case of Theorem D with a shorter, independent proof.

**Theorem B (second variation, every $N$; proved).** Let all variances be positive and $1 \le M \le N-1$. For an antisymmetric matrix $A$ with entries $a_{ij}$,

```math
\mathcal{E}(e^{A}) = \mathcal{E}(I) + \sum_{i<j} Q_{ij}\, a_{ij}^2 + O(\lVert A\rVert^3),
```

where $\mathcal{E}(T) = E \psi_M(TY)$ and the coefficients $Q_{ij}$ are explicit. Moreover $Q_{ij} > 0$ exactly when $\sigma_i \ne \sigma_j$. Hence the Karhunen–Loève basis is a strict local minimizer, up to the orthogonal maps that preserve each eigenspace of the covariance matrix.

**Theorem C (block one-spike spectra, every $N$; proved).** Split the coordinates into blocks in which all variances are equal except possibly one, which is the largest of its block. Then $E f(TY) \ge E f(Y)$ for every block-orthogonal $T$ and every nonnegative Borel Schur²-concave $f$; in particular for $f = \psi_M$. This is a short corollary of Pinelis's theorem.

**Corollary C1 (plane rotations, every $N$; proved).** Along a rotation in one coordinate plane by an angle $\theta$, the error is even, has period $\pi/2$ in $\theta$, and is nondecreasing on $[0, \pi/4]$.

**Readings of the printed statement.** The printed statement can be read in several ways (for example, the index condition, the meaning of "a permutation and reflection matrix", the range of $M$). The paper lists the readings it found. At $N = 3$ it decides every listed reading except three readings of "a permutation and reflection matrix", which are left open; readings that are not listed are not decided. Under one listed reading (a conjunction "permutation and reflection" for which no admissible matrix lies in the set), the middle member of the printed chain of equalities is a minimum over the empty set, so the printed chain is undefined, or false as written under the convention that the minimum of the empty set is $+\infty$, for every $N \ge 2$ and every $M$ with $0 \le M \le N-1$.

## Status

Status words: **proved** means a complete argument written out by hand that passed the internal review described above (closed after round 8, as described above); **certified** means a computation that two independent implementations establish with exact or interval arithmetic, with archived output; **numerical** means finite or floating-point evidence; **open** means that nothing above applies.

| Statement | Status | Evidence |
| --- | --- | --- |
| Theorem B with Propositions B2, B3: second variation, positive coefficients, strict local minimum (subset reading of the index condition; chain reading by Proposition 1.1(iv)) | proved | paper, section "Theorem B"; [proof/PROOF.md](proof/PROOF.md), §7, §1.1 |
| Theorem C, Remark 5.2, Corollary C1: block one-spike spectra and plane rotations; short corollaries of Pinelis 2014, Theorem 2.3(I) (square and cube cases: Hall–Kanter–Perlman 1980, title and abstract checked, paper not read); credited, novelty not claimed | proved | paper, sections "Theorem C" and "Plane rotations"; [proof/PROOF.md](proof/PROOF.md), §5–6 |
| Theorem A, Corollary A1: $N=3$ with a repeated variance | proved | paper, section "Dimension three"; [proof/PROOF.md](proof/PROOF.md), §8.3 |
| Theorem D: $N=3$, every spectrum, every $T$ in $O(3)$, $M$ in {0,1,2}, and every Borel Schur²-concave $f \ge 0$; with Proposition 1.1, every reading listed at $N=3$ except the three labelled open | proved | paper, sections "Dimension three" and "The printed statement and its readings"; [proof/PROOF.md](proof/PROOF.md), §1.1, §8 |
| Ten computational steps (identities and inequalities inside the proofs; five of them belong to a supplementary computation that no result uses) | certified | [proof/cert/CERT.md](proof/cert/CERT.md); outputs in [proof/cert/](proof/cert/) |
| 42 computational steps checked at sample points, and the table of $Q_{ij}$ (2771 rows) | numerical | [proof/cert/CERT.md](proof/cert/CERT.md); [proof/PROOF.md](proof/PROOF.md), §10.2–10.3 |
| Three readings of "a permutation and reflection matrix", and every reading not listed | open | paper, section "The printed statement and its readings" |
| The conjecture for $N \ge 4$, $M \ge 2$, beyond Theorems B, C and Corollary C1 | open | paper, section "What remains open" |
| Lean formalization | none | paper, section "Formal verification" |

None of the proofs depends on a computation. The certified and numerical steps are independent checks of computations that are also derived by hand.

## Credit lines

1. **The problem.** S. Mallat and O. Zeitouni, *A conjecture concerning optimality of the Karhunen–Loève basis in nonlinear reconstruction*, [arXiv:1109.0489](https://arxiv.org/abs/1109.0489) (note dated 2000-09-04; v1 2011-09-02; v2 2011-09-16), Conjecture 1. Lemma 1 there proves the case $M = 1$ for every $N$. Version 2 reports an example of R. van Handel with $N = 3$, $M = 2$ (paragraph dated 2011-09-15); it refutes the authors' intermediate inequality (3), not the conjecture. The problem is also Problem 1 on [O. Zeitouni's open-problems page](https://www.ee.technion.ac.il/~zeitouni/openprob.html) and, in the retained-energy form, Open Problem 1.1 of Bandeira's MIT 18.S096 notes (2015).
2. **Results used.** I. Pinelis, *Schur²-concavity properties of Gaussian measures, with applications to hypotheses testing*, [J. Multivariate Anal. 124 (2014) 384–397](https://doi.org/10.1016/j.jmva.2013.11.011) ([arXiv:1006.0502](https://arxiv.org/abs/1006.0502)), Theorem 2.3(I): it is Lemma 2 of the paper, and the $k = 2$ step of its proof is Lemma 1b; Theorem C and Corollary C1 are short corollaries of it, and it is an essential ingredient of Theorems A and D. R. L. Hall, M. Kanter and M. D. Perlman, [Ann. Probab. 8 (1980) 802–813](https://doi.org/10.1214/aop/1176994667): the square and cube case of Pinelis's Corollary 2.4, as reported by Pinelis (only the title and abstract were read). Z. Šidák, [J. Amer. Statist. Assoc. 62 (1967) 626–633](https://doi.org/10.1080/01621459.1967.10482935), and A. W. Marshall and F. Proschan, [J. Math. Anal. Appl. 12 (1965) 87–90](https://doi.org/10.1016/0022-247X(65)90056-9): the two steps of the source's proof of its Lemma 1 ($M = 1$); they are credited for nothing else, and the papers were not read. J. D. Vaaler, [Pacific J. Math. 83 (1979) 543–553](https://doi.org/10.2140/pjm.1979.83.543), and D. Hensley, [Proc. Amer. Math. Soc. 73 (1979) 95–100](https://doi.org/10.1090/S0002-9939-1979-0512066-8): lower bounds for central sections of the cube; the case $n = 3$, $k = 2$ is a special case of inequality (8.1) of the paper (Hensley's paper was not read). Textbook facts: A. W. Marshall, I. Olkin and B. C. Arnold, [*Inequalities: Theory of Majorization and Its Applications*, 2nd ed., Springer 2011](https://doi.org/10.1007/978-0-387-68276-1) (Fact M1, which also has its own proof), the layer-cake representation, Jensen's inequality, and the heat-equation identities for Gaussian densities (Plackett; Price; cited by name only). The record [doi:10.5281/zenodo.23453252](https://doi.org/10.5281/zenodo.23453252) (2026-10-18), on a related problem (Gaussian minima over correlation matrices): credited for the second-variation approach of Theorem B; its credit for a block-conditioning comparison is not confirmed from the record page.
3. **Earlier results on the conjecture** (context; none is used in a proof). A. E. Litvak and K. Tikhomirov, [arXiv:1609.02126](https://arxiv.org/abs/1609.02126) (2016-09-07), [Ann. Appl. Probab. 28 (2018)](https://doi.org/10.1214/17-AAP1321): the conjecture up to a universal multiplicative constant. M. Gao, Z. Ji and C. Liu, [arXiv:2607.15035](https://arxiv.org/abs/2607.15035) (2026-07-16): a retained-energy form up to a factor $1 + O(d^{-1/2})$, where $d$ is the dimension. Related problem: D. Kunisky, [arXiv:2605.02023](https://arxiv.org/abs/2605.02023) (2026-05-03).
4. **This work** (2026-11-27 to 2026-11-29). The proofs in this paper are by the author, with AI assistance as disclosed in item 5. Theorem D proves the Mallat–Zeitouni conjecture at $N = 3$ for every spectrum, with the scope over readings stated in the paper. Theorem A: the case of a repeated variance at $N = 3$, with a shorter proof. Theorem B: the second variation at the Karhunen–Loève basis and strict local optimality, for all $N$. Theorem C and Corollary C1: block one-spike spectra and plane rotations, for all $N$; short corollaries of Pinelis's theorem. Left open: the conjecture for $N \ge 4$ and $M \ge 2$ beyond Theorem C and Corollary C1, and three readings of "a permutation and reflection matrix". The search, the proof drafting, the certificates and the internal reviews were carried out with AI systems (Anthropic Claude models) directed by the author; the verification record is summarized at the top of this README.
5. **Disclosure.** "Disclosure: Human researcher assisted by AI systems during search, proof drafting, and verification. Internally audited and computationally verified, externally unrefereed."

The problem is due to S. Mallat and O. Zeitouni ([arXiv:1109.0489](https://arxiv.org/abs/1109.0489)). The key tool is I. Pinelis, *Schur²-concavity properties of Gaussian measures, with applications to hypotheses testing*, J. Multivariate Anal. 124 (2014) 384–397 ([doi:10.1016/j.jmva.2013.11.011](https://doi.org/10.1016/j.jmva.2013.11.011)). The full bibliography, with links, is at the end of the paper.

## Files

| Path | What it is |
| --- | --- |
| [paper.tex](paper.tex), [paper.pdf](paper.pdf) | the paper (amsart; built with Tectonic, 39 pages, no warnings) |
| [REPRODUCE.md](REPRODUCE.md) | exact commands, versions, runtimes and expected output |
| [proof/PROOF.md](proof/PROOF.md) | the supplementary proof document: every argument, the readings, the certificate classes and the dated record of every correction |
| [proof/EVIDENCE-NOTES.md](proof/EVIDENCE-NOTES.md) | transcribed evidence cited by the proof document (glyph-level reading of the source, numerical logs) |
| [proof/cert/](proof/cert/) | certificate scripts, the historical outputs, and the archived reruns in `proof/cert/out/` |
| [proof/final-gate/2026-11-29T051548Z/cert-rerun/](proof/final-gate/2026-11-29T051548Z/cert-rerun/) | the rerun of all certificates on 2026-11-29 |
| [reruns/2026-11-29-writer-standalone/](reruns/2026-11-29-writer-standalone/) | the standalone rerun made for this write-up (all bodies identical to the archive) |
| [proof/prover/](proof/prover/), [proof/scripts/](proof/scripts/) | floating-point checks of small cases and the convention check against the source |

Every file under `proof/` is a byte-exact copy of the archived file (see [.gitattributes](.gitattributes)), except the three prose files `proof/PROOF.md`, `proof/EVIDENCE-NOTES.md` and `proof/cert/CERT.md`: in this public copy they have been edited for wording only (no mathematical change), and the reviewed versions are archived privately. SHA-256 of the paper files (`paper.tex` with LF line ends, protected by the `.gitattributes` line `paper.tex -text`; `paper.pdf` as shipped, since a rebuild embeds a new timestamp and gives different bytes):

```text
paper.tex  cb122fe7202481cf0fd11acb2e0a4ae826e0257994920c2a1ce311378d346eb1
paper.pdf  377d22571ba7e4b4dee475d588c7930d589e9275a862c65dc2761719e7219816
```
