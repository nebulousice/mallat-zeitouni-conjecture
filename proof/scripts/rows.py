"""rows.py -- reproduce the source's first values and fix the conventions (Lesson 2).

Source: Mallat-Zeitouni, arXiv:1109.0489v2.  The only numbers in the source are van Handel's
(added 2011-09-15): N = 3, M = 2, X_1 = (Z_1-Z_2)/sqrt2, X_2 = (Z_2-Z_3)/sqrt2, X_3 = (Z_3-Z_1)/sqrt2,
    0.17 ~ E min X_i^2  <  E min Xtilde_i^2 ~ 0.19      (Xtilde: independent standard Gaussians).

This script
  1. reproduces both numbers (closed form, sphere quadrature, 1-D integral, Monte Carlo);
  2. computes E(3,2,I) and E(3,2,T) for sigma = (3,2,1) (variances) at a fixed rational T and at a
     seeded random rational T, with the closed form in mpmath (50 digits) and in Arb (rigorous
     ball), and checks them against the independent sphere quadrature and Monte Carlo.

Run:  python targets/mallat-zeitouni/scripts/rows.py
Exit code 0 only if every cross-check agrees within its stated tolerance.
"""
import math
import sys
from fractions import Fraction

import numpy as np
import mpmath
import flint
from flint import arb

sys.path.insert(0, __import__("os").path.dirname(__file__))
import mz3  # noqa: E402

mpmath.mp.dps = 50
flint.ctx.prec = 220
ok = True


def check(label, a, b, tol):
    global ok
    d = abs(float(a) - float(b))
    good = d <= tol
    ok = ok and good
    print(f"    check {label}: |diff| = {d:.3e}  (tol {tol:.0e})  {'OK' if good else 'MISMATCH'}")


def one_dim_independent(sigma, dps=30):
    """E min_i Y_i^2 for independent Y_i ~ N(0, sigma_i): int_0^inf prod erfc(sqrt(t/(2 sigma_i))) dt."""
    old = mpmath.mp.dps
    mpmath.mp.dps = dps + 10
    f = lambda t: mpmath.fprod(mpmath.erfc(mpmath.sqrt(t / (2 * s))) for s in sigma)
    v = mpmath.quad(f, [0, mpmath.mpf(1) / 100, 1, 4, 16, 64, mpmath.inf])
    mpmath.mp.dps = old
    return v


print("versions: python", sys.version.split()[0], "| numpy", np.__version__, "| mpmath", mpmath.__version__,
      "| python-flint", flint.__version__)

# ---------------------------------------------------------------------------------------------
print("\n[1] van Handel's example (source: 0.17 ~ E min X_i^2 < E min Xtilde_i^2 ~ 0.19)")
r = 1 / math.sqrt(2)
A_vh = ((r, -r, 0.0), (0.0, r, -r), (-r, 0.0, r))
exact_vh = 1 - 3 * mpmath.sqrt(3) / (2 * mpmath.pi)  # planar computation: 2 * (1/2 - 3 sqrt3/(4 pi))
q_vh = mz3.emin_quad(A_vh)
mc_vh, se_vh = mz3.emin_mc(A_vh, seed=1)
print("    E min X_i^2      exact 1 - 3 sqrt(3)/(2 pi) =", mpmath.nstr(exact_vh, 30))
print("                     sphere quadrature          =", repr(q_vh))
print(f"                     Monte Carlo                = {mc_vh:.5f} +- {se_vh:.5f}")
check("vH exact vs quadrature", exact_vh, q_vh, 1e-12)
check("vH exact vs Monte Carlo", exact_vh, mc_vh, 5 * se_vh)
ops = mz3.mp_ops()
I3 = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
one = (mpmath.mpf(1),) * 3
ind_closed, mass = mz3.emin_closed(mz3.rows_of(I3, one, ops), ops, return_mass=True)
ind_1d = one_dim_independent([1, 1, 1])
ind_q = mz3.emin_quad(np.eye(3))
print("    E min Xtilde_i^2 closed form (50 digits)    =", mpmath.nstr(ind_closed, 40), " cone mass", mpmath.nstr(mass, 5))
print("                     1-D integral (30 digits)   =", mpmath.nstr(ind_1d, 30))
print("                     sphere quadrature          =", repr(ind_q))
check("independent closed vs 1-D integral", ind_closed, ind_1d, 1e-15)
check("independent closed vs quadrature", ind_closed, ind_q, 1e-12)
src_ok = (round(float(exact_vh), 2) == 0.17) and (round(float(ind_closed), 2) == 0.19) and exact_vh < ind_closed
ok = ok and src_ok
print("    matches the source's two-decimal values 0.17 and 0.19:", "YES" if src_ok else "NO")

# ---------------------------------------------------------------------------------------------
print("\n[2] N = 3, M = 2, sigma = (3, 2, 1) (variances)")
sigma = (3, 2, 1)


def to_arb_matrix(T):
    return tuple(tuple(arb(x.numerator) / arb(x.denominator) for x in row) for row in T)


def to_mp_matrix(T):
    return tuple(tuple(mpmath.mpf(x.numerator) / x.denominator for x in row) for row in T)


def exact_orthogonal(T):
    return all(sum(T[i][k] * T[j][k] for k in range(3)) == (1 if i == j else 0) for i in range(3) for j in range(3))


def report(name, T):
    assert exact_orthogonal(T), "T is not exactly orthogonal"
    mo, ao = mz3.mp_ops(), mz3.arb_ops()
    v_mp, mass = mz3.emin_closed(mz3.rows_of(to_mp_matrix(T), [mpmath.mpf(s) for s in sigma], mo), mo, return_mass=True)
    v_arb = mz3.emin_closed(mz3.rows_of(to_arb_matrix(T), [arb(s) for s in sigma], ao), ao)
    Af = np.array([[float(x) for x in row] for row in T]) @ np.diag(np.sqrt(np.array(sigma, dtype=float)))
    v_q = mz3.emin_quad(Af)
    v_q2 = mz3.emin_quad(Af, n_gl=80)
    v_mc, se = mz3.emin_mc(Af, seed=2)
    print(f"  {name}")
    print("    closed form, mpmath 50 digits =", mpmath.nstr(v_mp, 45), " (cone mass - 1 =", mpmath.nstr(mass - 1, 3) + ")")
    print("    closed form, Arb ball         =", v_arb.str(40))
    print("    sphere quadrature n=48 / n=80 =", repr(v_q), "/", repr(v_q2))
    print(f"    Monte Carlo (4e6)             = {v_mc:.5f} +- {se:.5f}")
    check("closed(mp) inside Arb ball", v_mp, v_arb.mid(), 1e-30)
    check("closed vs quadrature", v_mp, v_q2, 1e-11)
    check("closed vs Monte Carlo", v_mp, v_mc, 5 * se)
    return v_mp, v_arb


T_id = tuple(tuple(Fraction(int(i == j)) for j in range(3)) for i in range(3))
E_I, E_I_arb = report("T = I", T_id)
e1d = one_dim_independent(sigma)
print("    1-D integral (30 digits)      =", mpmath.nstr(e1d, 30))
check("T = I closed vs 1-D integral", E_I, e1d, 1e-15)

T_fix = mz3.cayley(Fraction(1, 3), Fraction(-1, 2), Fraction(2, 5))
E_T, E_T_arb = report("T = Cayley(1/3, -1/2, 2/5) =" + str([[str(x) for x in row] for row in T_fix]), T_fix)
print("    E(3,2,T) - E(3,2,I)           =", mpmath.nstr(E_T - E_I, 30), " Arb:", (E_T_arb - E_I_arb).str(25))

rng = np.random.default_rng(20261127)
abc = [Fraction(int(round(1000 * z)), 1000) for z in rng.standard_normal(3)]
T_rnd = mz3.cayley(*abc)
E_R, E_R_arb = report(f"T = Cayley{tuple(str(x) for x in abc)} (seed 20261127)", T_rnd)
print("    E(3,2,T) - E(3,2,I)           =", mpmath.nstr(E_R - E_I, 30), " Arb:", (E_R_arb - E_I_arb).str(25))

print("\nRESULT:", "ALL CHECKS AGREE" if ok else "MISMATCH -- stop and report")
sys.exit(0 if ok else 1)
