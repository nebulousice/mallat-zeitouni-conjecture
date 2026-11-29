"""IDS, implementation 1 (primary): exact symbolic verification (sympy) of every exact identity
that a proof step of targets/mallat-zeitouni/PROOF.md or plans/P4/run2/proof_section_run2.md uses.
Written from scratch for the certificate (it does not import or copy plans/P4/run2/v1_sympy_identities.py).
A check passes only if sympy reduces the residual to the exact integer 0 (no numerical testing).
Lemma C calculus facts and the (S2) identities are in certc.py and certs2.py.
Usage: python ids.py
"""
import sympy as sp
from sympy import sin, cos, sinh, cosh, exp, sqrt, pi, Rational as R, Integral, Min

results = []

def zero(e):
    """True iff one of several exact rewritings reduces e to 0."""
    tries = [lambda z: sp.simplify(z),
             lambda z: sp.simplify(sp.expand_trig(sp.expand(z))),
             lambda z: sp.expand(sp.expand_trig(sp.expand(z))),
             lambda z: sp.simplify(sp.expand(z.rewrite(sp.exp))),
             lambda z: sp.trigsimp(sp.expand_trig(z)),
             lambda z: sp.simplify(z.rewrite(sp.erf)),
             lambda z: sp.simplify(sp.expand_func(z))]
    for f in tries:
        try:
            if f(e) == 0:
                return True
        except Exception:
            pass
    return False

def check(cid, where, expr):
    ok = zero(sp.sympify(expr))
    results.append((cid, where, ok))
    print(f'{cid:10s} {"PASS" if ok else "FAIL"}  [{where}]', flush=True)

c, g, d, H, x, k, s, u, t, a, b, r, rho, th, phi_, al, be, kap, W, lam, m, v = sp.symbols(
    'c g d H x k s u t a b r rho theta phi alpha beta kappa W lambda m v', real=True)
D = lambda y: exp(k * cos(y))

# ---- run 2, Lemma M and Theorem C (gap pairing) ----
check('LM-I1', 'run2 Lemma M (M1): sign of D(c+g/2)-D(c-g/2)', cos(c + g/2) - cos(c - g/2) + 2*sin(c)*sin(g/2))
check('LM-I2', 'run2 Lemma M (M2): Phi\'(d) sign', cos(d + g) - cos(d) + 2*sin(d + g/2)*sin(g/2))
check('LM-I3', 'run2 Lemma M (M3) step 3: pairing identity', cos(H - x)**2 - cos(H + x)**2 - sin(2*H)*sin(2*x))
Psi = Integral(2*cosh(k*cos(s)), (s, H - x, pi - H - x))
check('LM-I4', 'run2 (M3) step 2: Psi\'(x)', sp.diff(Psi, x).doit() - (2*cosh(k*cos(H - x)) - 2*cosh(k*cos(H + x))))
# I5: Phi(H-x) + Phi(H+x) = Psi(x), Phi(d) = int_d^{d+pi-2H} e^{k cos s} ds; substitution s = pi - u in Phi(H+x)
g0 = pi - 2*H
PhiHpx = Integral(D(s), (s, H + x, H + x + g0))
tr = PhiHpx.transform(s, pi - u)          # sympy's own change of variables
lim = tr.limits[0]
check('LM-I5a', 'run2 (M3) step 1: s->pi-u maps the midpoint of [H+x,pi-H+x] to that of [H-x,pi-H-x]',
      (lim[1] + lim[2]) - (pi - 2*x))
lo, hi = sorted([lim[1], lim[2]], key=lambda e: sp.simplify(e.subs({H: R(1, 2), x: R(1, 10)})))
sgn = 1 if sp.simplify(lim[1] - lo) == 0 else -1
integrand_u = sp.simplify(tr.function * sgn)
check('LM-I5b', 'run2 (M3) step 1: endpoints after substitution', (lo - (H - x))**2 + (hi - (pi - H - x))**2)
check('LM-I5c', 'run2 (M3) step 1: transformed integrand = e^{-k cos u}', integrand_u.subs(u, s) - exp(-k*cos(s)))
check('LM-I5d', 'run2 (M3) step 1: e^{k cos s}+e^{-k cos s} = 2cosh(k cos s)', exp(k*cos(s)) + exp(-k*cos(s)) - 2*cosh(k*cos(s)))
check('LM-I5e', 'run2 (M3): Phi(H-x) has the same interval [H-x, pi-H-x]', (H - x + g0) - (pi - H - x))
check('LM-M3s4', 'run2 (M3) step 4: sinh(k cos s) odd about pi/2 (Psi(0)=2Phi(H))', sinh(k*cos(pi - s)) + sinh(k*cos(s)))
check('LM-M3s4b', 'run2 (M3) step 4: [H, pi-H] symmetric about pi/2', (H + (pi - H)) / 2 - pi/2)
check('LM-F0', 'run2 (F0): cos(2pi - s) = cos s and H + g0 = pi - H', (cos(2*pi - s) - cos(s))**2 + (H + g0 - (pi - H))**2)
check('LM-M2', 'run2 (M2): centre bound d+g0/2 at d=2H equals pi/2+H', (2*H + g0/2) - (pi/2 + H))
h1, h2, h3, G1, G2, G3, aa, bb, hr, hl, thi, hi_ = sp.symbols('h1 h2 h3 G1 G2 G3 a b h_r h_l theta_i h_i', real=True)
# n = 2: 2h1+2h2+G1+G2 = 2pi, c = h1+G1+h2  =>  c - pi = (G1-G2)/2 ; G1+G2-2g0 = 4H-2h1-2h2
G2s = 2*pi - 2*h1 - 2*h2 - G1
check('TC-n2a', 'run2 Thm C, n=2: c - pi = (G1-G2)/2', (h1 + G1 + h2 - pi) - (G1 - G2s)/2)
check('TC-n2b', 'run2 Thm C, n=2: G1+G2-2g0 = 4H-2h1-2h2', (G1 + G2s - 2*g0) - (4*H - 2*h1 - 2*h2))
# n = 3, 0 uncovered: gap [-a,b], A_r=[b,b+2h_r], A_l=[-a-2h_l,-a], d_r=b+2h_r, d_l=a+2h_l;
# G2 + 2h3 + G3 = (2pi - d_l) - d_r  =>  d_r + d_l = 2pi - G2 - G3 - 2h3 ; and 2pi - 2g0 = 4H
dr, dl = bb + 2*hr, aa + 2*hl
G3s = (2*pi - dl) - dr - G2 - 2*h3
check('TC-n3a', 'run2 Thm C, n=3 uncovered: d_r+d_l = 2pi-G2-G3-2h3', (dr + dl) - (2*pi - G2 - G3s - 2*h3))
check('TC-n3b', 'run2 Thm C, n=3 uncovered: 2pi - 2g0 = 4H', 2*pi - 2*g0 - 4*H)
check('TC-n3c', 'run2 Thm C, n=3 covered: d1 + d2 = 2h_i', (thi + hi_) + (hi_ - thi) - 2*hi_)
check('EO', 'run2 Lemma E/O: D(s)+D(s+pi) = 2cosh(k cos s)', D(s) + D(s + pi) - 2*cosh(k*cos(s)))

# ---- PROOF.md 8.4, Proposition E (folding, (8.2), two-active geometry) ----
C_, O_ = cosh(k*cos(s)), sinh(k*cos(s))
for (x1, x2) in [(0, 0), (1, 0), (0, 1), (1, 1)]:
    check(f'FOLD-{x1}{x2}', 'Prop E folding: D chi + D(.+pi) chi\' = C(chi+chi\') + O(chi-chi\')',
          D(s)*x1 + D(s + pi)*x2 - (C_*(x1 + x2) + O_*(x1 - x2)))
check('FOLD-CO', 'Prop E folding: C^2 - O^2 = 1 (so |O| <= C)', C_**2 - O_**2 - 1)
t1 = sp.symbols('a1:4', real=True); t2 = sp.symbols('b1:4', real=True)
cl2 = sum((t1[l] + sp.I*t2[l])**2 for l in range(3))
check('E-82', 'Prop E (8.2): sum c_l^2 = |t1|^2-|t2|^2+2i t1.t2',
      sp.expand(cl2 - (sum(q**2 for q in t1) - sum(q**2 for q in t2) + 2*sp.I*sum(t1[l]*t2[l] for l in range(3)))))
vi, vj, vk, Ai, Aj = sp.symbols('v_i v_j v_k A_i A_j', real=True)
zz = vi*exp(sp.I*Ai) + vj*exp(sp.I*Aj)
check('E-tri', 'Prop E: |v_i e^{iA}+v_j e^{iB}|^2 = v_i^2+v_j^2+2v_iv_j cos(A-B)',
      sp.expand(sp.expand_complex(zz*sp.conjugate(zz))) - (vi**2 + vj**2 + 2*vi*vj*cos(Ai - Aj)))
cosg = (vi**2 + vj**2 - v**2) / (2*vi*vj)  # cos gamma = -cos(theta_i - theta_j)
check('E-sin1', 'Prop E step (2): (1-cos g)/2 = (v^2-(v_i-v_j)^2)/(4 v_i v_j)', (1 - cosg)/2 - (v**2 - (vi - vj)**2)/(4*vi*vj))
sub = {vi: 1 - v/2 + x, vj: 1 - v/2 - x}
check('E-sin2', 'Prop E step (2): in terms of x', ((v**2 - (vi - vj)**2)/(4*vi*vj)).subs(sub) - (v**2 - 4*x**2)/(4*((1 - v/2)**2 - x**2)))
y = sp.symbols('y', real=True)
fy = (v**2 - 4*y) / (4*((1 - v/2)**2 - y))
check('E-sin3', 'Prop E step (2): d/d(x^2) = -(1-v)/((1-v/2)^2-x^2)^2 (<= 0 for v <= 1)',
      sp.diff(fy, y) + (1 - v) / ((1 - v/2)**2 - y)**2)

# ---- PROOF.md 3 (Lemma 1a/1b), 8.2 (Lemma S), 8.3 (Lemma C formula), 6 (Prop P) ----
K = lambda p: 2*cosh(kap*cos(p)) + 2*cosh(kap*sin(p))
check('K-sum', 'Lemma 1a def: sum_k e^{kap cos(p+k pi/2)} = 2cosh(kap cos)+2cosh(kap sin)',
      sum(exp(kap*cos(phi_ + j*pi/2)) for j in range(4)) - K(phi_))
check('K-per', 'Lemma 1a (K1): pi/2-periodic', K(phi_ + pi/2) - K(phi_))
check('K-even', 'Lemma 1a (K1): even', K(-phi_) - K(phi_))
check('K-ref', 'Lemma 1a (K1): K(pi/4+x) = K(pi/4-x)', K(pi/4 + x) - K(pi/4 - x))
check('K-der', 'Lemma 1a (K1): K\' = 2kap[cos sinh(kap sin) - sin sinh(kap cos)]',
      sp.diff(K(phi_), phi_) - 2*kap*(cos(phi_)*sinh(kap*sin(phi_)) - sin(phi_)*sinh(kap*cos(phi_))))
check('K-ab', 'Lemma 1a (K1): K\' = 2ab(sinh a/a - sinh b/b), a=kap sin, b=kap cos',
      2*kap*(cos(phi_)*sinh(kap*sin(phi_)) - sin(phi_)*sinh(kap*cos(phi_)))
      - 2*(kap*sin(phi_))*(kap*cos(phi_))*(sinh(kap*sin(phi_))/(kap*sin(phi_)) - sinh(kap*cos(phi_))/(kap*cos(phi_))))
Hth = Integral(K(s), (s, pi/4 - al - th, pi/4 + al - th))
check('K2-der', 'Lemma 1a (K2): d/dtheta H = K(delta-alpha)-K(delta+alpha), delta=pi/4-theta',
      sp.diff(Hth, th).doit() - (K(pi/4 - th - al) - K(pi/4 - th + al)))
check('K3-ref', 'Lemma 1a (K3): K\'(pi/4+a) = -K\'(pi/4-a)',
      sp.diff(K(phi_), phi_).subs(phi_, pi/4 + al) + sp.diff(K(phi_), phi_).subs(phi_, pi/4 - al))
check('L1b-sq', 'Lemma 1b: (r cos p)^2 = r^2/2 (1+cos 2p), (r sin p)^2 = r^2/2(1-cos 2p)',
      ((r*cos(phi_))**2 - r**2/2*(1 + cos(2*phi_)))**2 + ((r*sin(phi_))**2 - r**2/2*(1 - cos(2*phi_)))**2)
check('L1b-x', 'Lemma 1b: cos 2(pi/4+x) = -sin 2x', cos(2*(pi/4 + x)) + sin(2*x))
check('L1b-den', 'Lemma 1b: -|r e_p - rho e_t|^2/2 = -(r^2+rho^2)/2 + r rho cos(p-t)',
      -((r*cos(phi_) - rho*cos(th))**2 + (r*sin(phi_) - rho*sin(th))**2)/2 - (-(r**2 + rho**2)/2 + r*rho*cos(phi_ - th)))
kr = r**2/2*(be**-2 - al**-2)
check('LS-den', 'Lemma S: exponent = -r^2/(2beta^2) + kappa(r) cos^2 t',
      -r**2*cos(t)**2/(2*al**2) - r**2*sin(t)**2/(2*be**2) - (-r**2/(2*be**2) + kr*cos(t)**2))
check('LS-jac', 'Lemma S: Jacobian of (r,t) -> (r cos t/alpha, r sin t/beta) is r/(alpha beta)',
      sp.Matrix([r*cos(t)/al, r*sin(t)/be]).jacobian([r, t]).det() - r/(al*be))
A1, B1 = sp.symbols('A B', positive=True)
Rr = sqrt(A1**2 + B1**2)
check('LC-arc', 'Lemma C: A cos t + B sin t = R cos(t - phi), cos phi = A/R, sin phi = B/R',
      A1*cos(t) + B1*sin(t) - Rr*(cos(t)*A1/Rr + sin(t)*B1/Rr))
kk = lam*sp.Abs(W)*r
mm = r/(2*pi)*exp(-(r**2 + lam**2*W**2)/2)
check('P3-dom', 'Prop P (P3): m(r,W) 2kap e^kap = (lam|W| r^2/pi) e^{-(r-lam|W|)^2/2}',
      sp.simplify(sp.powsimp(sp.expand(mm*2*kk*exp(kk) / (lam*sp.Abs(W)*r**2/pi*exp(-(r - lam*sp.Abs(W))**2/2))))) - 1)

# ---- PROOF.md 7: Theorem B, Proposition B2, Remark 7.1 ----
for N in range(2, 6):
    aij = {}
    Amat = sp.zeros(N, N)
    for i in range(N):
        for j in range(i + 1, N):
            aij[(i, j)] = sp.Symbol(f'a{i}{j}', real=True)
            Amat[i, j] = aij[(i, j)]; Amat[j, i] = -aij[(i, j)]
    sg = sp.symbols(f'sg0:{N}', real=True); gg = sp.symbols(f'gg0:{N}', real=True)
    Sg = sp.diag(*sg)
    C1 = Amat*Sg - Sg*Amat
    C2 = (Amat*C1 - C1*Amat)/2
    ok1 = all(sp.expand(C1[i, j] - Amat[i, j]*(sg[j] - sg[i])) == 0 for i in range(N) for j in range(N))
    ok2 = all(sp.expand(C2[l, l] - sum(Amat[l, q]**2*(sg[q] - sg[l]) for q in range(N))) == 0 for l in range(N))
    # second-order expansion of e^A S e^-A: (I + eA + e^2A^2/2) S (I - eA + e^2A^2/2) = S + e[A,S] + e^2/2 [A,[A,S]] + O(e^3)
    ep = sp.Symbol('ep')
    E1 = sp.eye(N) + ep*Amat + ep**2*Amat**2/2; E2 = sp.eye(N) - ep*Amat + ep**2*Amat**2/2
    prod = (E1*Sg*E2).applyfunc(lambda z: sp.expand(z))
    ok3 = all(sp.expand(prod[i, j].coeff(ep, 1) - C1[i, j]) == 0 and sp.expand(prod[i, j].coeff(ep, 2) - C2[i, j]) == 0
              for i in range(N) for j in range(N))
    lhs = sum(gg[l]*sum(Amat[l, q]**2*(sg[q] - sg[l]) for q in range(N)) for l in range(N))
    rhs = sum(aij[(i, j)]**2*(sg[i] - sg[j])*(gg[j] - gg[i]) for (i, j) in aij)
    check(f'B-comm{N}', f'Thm B Step 4: [A,S]_ij, (1/2)[A,[A,S]]_ll, 2nd-order expansion (N={N})', 0 if (ok1 and ok2 and ok3) else 1)
    check(f'B-book{N}', f'Thm B Step 4: sum_l g_l sum_k a_lk^2(s_k-s_l) = sum_(i<j) a_ij^2(s_i-s_j)(g_j-g_i) (N={N})', sp.expand(lhs - rhs))
# Step 5 / (B.2): E(K+b-M)_+ with b = Bern(p_i)+Bern(p_j), K independent with law pi_0..pi_n
pi_, pj_ = sp.symbols('p_i p_j', real=True)
okS = True
for n in range(0, 7):
    law = sp.symbols(f'w0:{n + 1}', real=True)
    for M in range(1, n + 3):
        pos = lambda z: z if z > 0 else 0
        Eb = lambda F: (1 - pi_)*(1 - pj_)*F(0) + (pi_*(1 - pj_) + pj_*(1 - pi_))*F(1) + pi_*pj_*F(2)
        lhs = sum(law[q]*Eb(lambda bb_, q=q: pos(q + bb_ - M)) for q in range(n + 1))
        PgeM = sum(law[q] for q in range(n + 1) if q >= M)
        PeqM1 = sum(law[q] for q in range(n + 1) if q == M - 1)
        rhs = sum(law[q]*pos(q - M) for q in range(n + 1)) + (pi_ + pj_)*PgeM + pi_*pj_*PeqM1
        okS &= sp.expand(lhs - rhs) == 0
        # bracket of g_i: P(K + Bern(p_j) >= M) = P(K>=M) + p_j P(K=M-1)
        lb = sum(law[q]*((1 - pj_)*(1 if q >= M else 0) + pj_*(1 if q + 1 >= M else 0)) for q in range(n + 1))
        okS &= sp.expand(lb - (PgeM + pj_*PeqM1)) == 0
check('B-step5', 'Thm B Step 5: E(B_t-M)_+ expansion; (B.2) bracket = P(#{l!=i}>=M) (n<=6, all M)', 0 if okS else 1)
sgm, tt = sp.symbols('sigma t', positive=True)
pdef = sp.erfc(sqrt(tt/(2*sgm)))
qdef = sqrt(tt)*sgm**R(-3, 2)*exp(-tt/(2*sgm))/sqrt(2*pi)
check('B-dq', 'Thm B: dp_l/dsigma_l = q_l = sqrt(t) s^{-3/2} phi(sqrt(t/s))', sp.diff(pdef, sgm) - qdef)
xx, yy = sp.symbols('x y', positive=True)
f3 = sqrt(yy)*exp(-yy/2)/sqrt(2*pi)            # chi^2_3 density: y^{1/2} e^{-y/2} / (2^{3/2} Gamma(3/2))
check('B2-f3', 'Prop B2: 2^{3/2} Gamma(3/2) = sqrt(2 pi)', 2**R(3, 2)*sp.gamma(R(3, 2)) - sqrt(2*pi))
tail3 = sp.integrate(f3, (yy, xx, sp.oo))
check('B2-chi', 'Prop B2: P(chi2_3>x) - P(chi2_1>x) = 2 sqrt(x) phi(sqrt(x))',
      tail3 - sp.erfc(sqrt(xx/2)) - 2*sqrt(xx)*exp(-xx/2)/sqrt(2*pi))
check('B2-chi1', 'Prop B2: P(chi2_1 > x) = erfc(sqrt(x/2))', sp.integrate(exp(-yy/2)/sqrt(2*pi*yy), (yy, xx, sp.oo)) - sp.erfc(sqrt(xx/2)))
check('B2-scale', 'Prop B2: Qbar_l - p_l = 2 s_l q_l (x = t/s_l)', 2*sqrt(tt/sgm)*exp(-tt/(2*sgm))/sqrt(2*pi) - 2*sgm*qdef)
si, sj, gi, gj, hij = sp.symbols('s_i s_j g_i g_j h_ij', real=True)
check('B2-alg', 'Prop B2: (s_i-s_j)[(g_j+2s_i h)-(g_i+2s_j h)] = Q_ij of (B.1)',
      (si - sj)*((gj + 2*si*hij) - (gi + 2*sj*hij)) - ((si - sj)*(gj - gi) + 2*(si - sj)**2*hij))
s1, s2 = sp.symbols('sigma1 sigma2', positive=True)
Phi2 = 2/pi*(s2*sp.atan(sqrt(s1/s2)) + s1*sp.atan(sqrt(s2/s1)) - sqrt(s1*s2))
g1 = 2/pi*(sp.atan(sqrt(s2/s1)) - sqrt(s1*s2)/(s1 + s2))
h12 = 2/pi*sqrt(s1*s2)/(s1 + s2)**2
check('R71-g1', 'Remark 7.1: g_1 = dPhi/dsigma1', sp.diff(Phi2, s1) - g1)
check('R71-h12', 'Remark 7.1: h_12 = d2Phi/dsigma1 dsigma2', sp.diff(Phi2, s1, s2) - h12)
q1 = sqrt(tt)*s1**R(-3, 2)*exp(-tt/(2*s1))/sqrt(2*pi); q2 = q1.subs(s1, s2)
check('R71-h12i', 'Remark 7.1: h_12 = int q1 q2 dt (K = 0)', sp.integrate(sp.expand(q1*q2), (tt, 0, sp.oo)) - h12)
g2 = g1.subs({s1: s2, s2: s1}, simultaneous=True)
Q12 = (s1 - s2)*(g2 - g1) + 2*(s1 - s2)**2*h12
Q12rem = 2/pi*(s1 - s2)*(sp.atan(sqrt(s1/s2)) - sp.atan(sqrt(s2/s1))) + 4/pi*(s1 - s2)**2*sqrt(s1*s2)/(s1 + s2)**2
check('R71-Q', 'Remark 7.1: displayed Q_12 = (B.1) with g_1, g_2, h_12', Q12 - Q12rem)
check('R71-lim', 'Remark 7.1: Q_12 -> sigma1 as sigma2 -> 0', sp.limit(Q12rem, s2, 0, '+') - s1)
# Step 3 heat equation, N = 2 (classical, Plackett/Price): d phi_C / dC11 = (1/2) d^2 phi/dx1^2, d phi/dc12 = d^2 phi/dx1 dx2
c11, c22, c12, x1, x2 = sp.symbols('c11 c22 c12 x1 x2', real=True)
Cm = sp.Matrix([[c11, c12], [c12, c22]])
dens = exp(-(sp.Matrix([x1, x2]).T*Cm.inv()*sp.Matrix([x1, x2]))[0]/2)/(2*pi*sqrt(Cm.det()))
check('B-heat1', 'Thm B Step 3 (N=2): d phi/dC11 = (1/2) phi_x1x1', sp.simplify((sp.diff(dens, c11) - sp.diff(dens, x1, 2)/2)/dens))
check('B-heat2', 'Thm B Step 3 (N=2): d phi/dc12 = phi_x1x2', sp.simplify((sp.diff(dens, c12) - sp.diff(dens, x1, x2))/dens))
# B3 algebra: with c = a - s: C0+min(c,tM)+min(s,tM)+[min(s,tM1)-min(s,tM)] = C0+min(a-s,tM)+min(s,tM1)
tM, tM1, C0 = sp.symbols('tau_M tau_M1 C0', real=True)
check('B3-alg', 'Prop B3 (iii): simplification of psi_M(X)',
      C0 + Min(a - s, tM) + Min(s, tM) + (Min(s, tM1) - Min(s, tM)) - (C0 + Min(a - s, tM) + Min(s, tM1)))
# (2.2): (K+b-M)_+ = (K-M)_+ + b 1{K>=M} + 1{b=2} 1{K=M-1}; depends only on dd = K-M; exhaustive on dd in [-30,30]
ok22 = all(max(dd + bb_, 0) == max(dd, 0) + bb_*(dd >= 0) + (bb_ == 2)*(dd == -1) for dd in range(-30, 31) for bb_ in (0, 1, 2))
check('C-2.2', '(2.2): exhaustive in d=K-M in [-30,30], b in {0,1,2} (both sides = d+b for d>=0, 0 for d<=-3)', 0 if ok22 else 1)

# ---- plans/P3 (L0, Gram form in p3lib.cone_term_gram): vector identities, r_l = n_m x n_k, (l,m,k) cyclic ----
nv = [sp.Matrix(sp.symbols(f'n{l}_1:4', real=True)) for l in range(3)]
rv = [nv[(l + 1) % 3].cross(nv[(l + 2) % 3]) for l in range(3)]
gm_ = lambda p_, q_: nv[p_].dot(nv[q_])
detN = sp.Matrix.hstack(*nv).det()
okL = all(sp.expand(rv[l].dot(rv[l]) - (gm_((l + 1) % 3, (l + 1) % 3)*gm_((l + 2) % 3, (l + 2) % 3) - gm_((l + 1) % 3, (l + 2) % 3)**2)) == 0 for l in range(3))
okL &= all(sp.expand(rv[l].dot(rv[(l + 1) % 3]) - (gm_((l + 1) % 3, (l + 2) % 3)*gm_((l + 2) % 3, l) - gm_((l + 1) % 3, l)*gm_((l + 2) % 3, (l + 2) % 3))) == 0 for l in range(3))
check('P3-lag', 'P3 Gram form: |r_l|^2 = g_mm g_kk - g_mk^2, r_l.r_m = g_mk g_kl - g_ml g_kk', 0 if okL else 1)
check('P3-det', 'P3 Gram form: det[r1 r2 r3] = det(N)^2 = Delta', sp.expand(sp.Matrix.hstack(*rv).det() - detN**2))
check('P3-cross', 'P3 Gram form: r_m x r_k = det(N) n_l', sum(sp.expand(q_)**2 for l in range(3) for q_ in (rv[(l + 1) % 3].cross(rv[(l + 2) % 3]) - detN*nv[l])))
check('P3-perp', 'P3 Gram form: n_1.r_1 = det N, n_1.r_2 = n_1.r_3 = 0', sp.expand(nv[0].dot(rv[0]) - detN)**2 + sp.expand(nv[0].dot(rv[1]))**2 + sp.expand(nv[0].dot(rv[2]))**2)
av = [sp.Matrix(sp.symbols(f'A{l}_1:4', real=True)) for l in range(3)]
sj_, sk_ = sp.symbols('s_j s_k', real=True)
n1, n2, n3 = av[0], sj_*av[1] - av[0], sk_*av[2] - av[0]
cc = lambda p_, q_: av[p_].dot(av[q_])
gram_claim = {(0, 0): cc(0, 0), (0, 1): sj_*cc(0, 1) - cc(0, 0), (0, 2): sk_*cc(0, 2) - cc(0, 0),
              (1, 1): cc(1, 1)*sj_**2 - 2*sj_*cc(0, 1) + cc(0, 0), (2, 2): cc(2, 2)*sk_**2 - 2*sk_*cc(0, 2) + cc(0, 0),
              (1, 2): sj_*sk_*cc(1, 2) - sj_*cc(0, 1) - sk_*cc(0, 2) + cc(0, 0)}
nn = [n1, n2, n3]
check('P3-gram', 'P3 emin_cov: Gram entries of (a_i, s_j a_j - a_i, s_k a_k - a_i) in terms of C (s^2 = 1 used in code)',
      sum(sp.expand(nn[p_].dot(nn[q_]) - val)**2 for (p_, q_), val in gram_claim.items()))

nf = sum(1 for r_ in results if not r_[2])
print(f'checks: {len(results)}, failed: {nf}')
print('RESULT: PASS' if nf == 0 else 'RESULT: FAIL')
