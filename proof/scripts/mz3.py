"""mz3.py -- the N = 3, M = 2 Mallat-Zeitouni functional, three independent ways.

Convention (Mallat-Zeitouni, arXiv:1109.0489v2, section 2): sigma_i are VARIANCES,
Y_i ~ N(0, sigma_i) independent, X = T Y with T orthogonal, and for N = 3, M = 2

    E(3,2,T) = E min_i X_i^2 .

Write X = A g with g ~ N(0, I_3) and A = T diag(sqrt(sigma)); a_i = rows of A.

Method A (closed form).  {|x_i| <= |x_j|, |x_k|} splits into simplicial cones
    C = {n_1.g >= 0, n_2.g >= 0, n_3.g >= 0},  n_1 = a_i, n_2 = s_j a_j - a_i, n_3 = s_k a_k - a_i.
For a simplicial cone with unit inward normals nu_l and unit edges v_l (v_l.n_l > 0, v_l _|_ n_m),
Stein's identity gives
    E[g g^T 1_C] = P(C) I + (1/(4 pi)) sum_l tan(alpha_l/2) nu_l (v_m + v_k)^T ,
alpha_l = angle between the two edges v_m, v_k of facet l, and P(C) = Omega/(4 pi) with
    tan(Omega/2) = |det[v_1 v_2 v_3]| / (1 + v_1.v_2 + v_2.v_3 + v_3.v_1)   (Van Oosterom-Strackee).
So E(3,2,T) is an elementary function (sqrt, atan2) of A.  Needs A invertible.

Method B (independent quadrature).  E min_i (a_i.g)^2 = 3 * average over the unit sphere of
min_i (a_i.u)^2.  The sphere is integrated in (longitude, latitude) with Gauss-Legendre panels
whose breakpoints are the great circles (a_i +- a_j).u = 0; no cone combinatorics is used.

Method C (Monte Carlo), a crude sanity check only.

All three take the matrix A, so singular cases (van Handel's example) work with B and C.
"""
import math
import numpy as np

# ----------------------------------------------------------------------------------------------
# small vector helpers on tuples; they work for float, mpmath.mpf and flint.arb entries
# ----------------------------------------------------------------------------------------------
def dot(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1], u[2] - v[2])


def add(u, v):
    return (u[0] + v[0], u[1] + v[1], u[2] + v[2])


def scal(c, u):
    return (c * u[0], c * u[1], c * u[2])


class FloatOps:
    name = "float"
    sqrt = staticmethod(math.sqrt)
    atan2 = staticmethod(math.atan2)
    pi = math.pi

    @staticmethod
    def positive(x):
        if x > 0:
            return True
        if x < 0:
            return False
        raise ZeroDivisionError("degenerate cone (zero determinant)")


def mp_ops():
    import mpmath

    class MpOps:
        name = "mpmath"
        sqrt = staticmethod(mpmath.sqrt)
        atan2 = staticmethod(mpmath.atan2)
        pi = mpmath.pi

        @staticmethod
        def positive(x):
            if x > 0:
                return True
            if x < 0:
                return False
            raise ZeroDivisionError("degenerate cone (zero determinant)")

    return MpOps


def arb_ops():
    from flint import arb

    class ArbOps:
        name = "arb"
        sqrt = staticmethod(lambda x: x.sqrt())
        atan2 = staticmethod(lambda y, x: arb.atan2(y, x))
        pi = arb.pi()

        @staticmethod
        def positive(x):
            if x > 0:
                return True
            if x < 0:
                return False
            raise ZeroDivisionError("sign of a determinant not decided at this precision")

    return ArbOps


# ----------------------------------------------------------------------------------------------
# Method A: closed form
# ----------------------------------------------------------------------------------------------
def _cone_term(a_i, n, ops):
    """a_i^T E[g g^T 1_C] a_i for C = {n_l.g >= 0}, and P(C).  n = (n1, n2, n3)."""
    n1, n2, n3 = n
    det = dot(n1, cross(n2, n3))
    sgn = 1 if ops.positive(det) else -1
    raw = (cross(n2, n3), cross(n3, n1), cross(n1, n2))
    v = []
    for r in raw:
        nr = ops.sqrt(dot(r, r))
        v.append(scal(sgn / nr, r))
    dv = dot(v[0], cross(v[1], v[2]))
    if not ops.positive(dv):  # v is positively oriented up to the sign of det
        dv = -dv
    omega = 2 * ops.atan2(dv, 1 + dot(v[0], v[1]) + dot(v[1], v[2]) + dot(v[2], v[0]))
    p = omega / (4 * ops.pi)
    val = dot(a_i, a_i) * p
    for l in range(3):
        m, k = (l + 1) % 3, (l + 2) % 3
        nl = n[l]
        nu = scal(1 / ops.sqrt(dot(nl, nl)), nl)
        c = cross(v[m], v[k])
        tan_half = ops.sqrt(dot(c, c)) / (1 + dot(v[m], v[k]))
        val = val + tan_half * dot(a_i, nu) * dot(a_i, add(v[m], v[k])) / (4 * ops.pi)
    return val, p


def emin_closed(A, ops=FloatOps, return_mass=False):
    """E min_i (a_i.g)^2 for an invertible 3x3 matrix A given as a tuple of 3 row tuples."""
    total = 0
    mass = 0
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        for sj in (1, -1):
            for sk in (1, -1):
                n = (A[i], sub(scal(sj, A[j]), A[i]), sub(scal(sk, A[k]), A[i]))
                val, p = _cone_term(A[i], n, ops)
                total = total + val
                mass = mass + p
    total = 2 * total  # the cones with a_i.g <= 0 are the mirror images
    mass = 2 * mass  # must equal 1
    return (total, mass) if return_mass else total


def rows_of(T, sigma, ops=FloatOps):
    """A = T diag(sqrt(sigma)) as a tuple of row tuples."""
    s = [ops.sqrt(x) for x in sigma]
    return tuple(tuple(T[i][j] * s[j] for j in range(3)) for i in range(3))


# ----------------------------------------------------------------------------------------------
# Method B: Gauss-Legendre on the sphere with exact breakpoints (numpy, double precision)
# ----------------------------------------------------------------------------------------------
_GENERIC = None


def _generic_rotation():
    """A fixed rotation with no special structure, so no boundary circle passes through the pole."""
    global _GENERIC
    if _GENERIC is None:
        K = np.array([[0.0, 0.37, -0.81], [-0.37, 0.0, 0.53], [0.81, -0.53, 0.0]])
        _GENERIC = np.linalg.solve(np.eye(3) + K, np.eye(3) - K)  # Cayley transform
    return _GENERIC


def sphere_avg(A, func=None, n_gl=48, which="min", zero_circles=False):
    """Average over the unit sphere of func(min_i (a_i.u)^2); func defaults to the identity.

    func must be a numpy ufunc-like map that is smooth on (0, inf).
    which="max" uses max_i instead of min_i (same breakpoints: |a_i.u| = |a_j.u|).
    zero_circles=True also breaks the panels at the circles a_i.u = 0; use it when func is flat but
    not analytic at 0 (the tail probability), otherwise the quadrature error can reach 1e-5."""
    A = np.asarray(A, dtype=float) @ _generic_rotation()
    x, w = np.polynomial.legendre.leggauss(n_gl)
    normals = []
    for i in range(3):
        for j in range(i + 1, 3):
            normals.append(A[i] - A[j])
            normals.append(A[i] + A[j])
    if zero_circles:
        normals.extend([A[0], A[1], A[2]])
    normals = np.array(normals)  # 6 x 3 (9 x 3 with zero_circles)
    nn = len(normals)
    # longitudes (mod pi) of the arrangement vertices
    brk = [0.0, math.pi]
    for p in range(nn):
        for q in range(p + 1, nn):
            c = np.cross(normals[p], normals[q])
            if np.hypot(c[0], c[1]) > 1e-13 * (np.linalg.norm(normals[p]) * np.linalg.norm(normals[q]) + 1e-300):
                brk.append(math.atan2(c[1], c[0]) % math.pi)
    brk = np.unique(np.round(np.array(brk), 15))
    total = 0.0
    for lo, hi in zip(brk[:-1], brk[1:]):
        if hi - lo < 1e-14:
            continue
        phi = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
        wphi = 0.5 * (hi - lo) * w
        cph, sph = np.cos(phi), np.sin(phi)
        # latitude breakpoints psi with n.u = 0: tan(psi) = -(n1 cos(phi) + n2 sin(phi)) / n3
        P = normals[:, 0][None, :] * cph[:, None] + normals[:, 1][None, :] * sph[:, None]
        Q = normals[:, 2][None, :]
        psi_b = np.arctan(-P / Q)  # n_phi x 6, in (-pi/2, pi/2)
        edges = np.concatenate(
            [np.full((len(phi), 1), -math.pi / 2), np.sort(psi_b, axis=1), np.full((len(phi), 1), math.pi / 2)],
            axis=1,
        )  # n_phi x 8
        a = edges[:, :-1][:, :, None]
        b = edges[:, 1:][:, :, None]
        psi = 0.5 * (b - a) * x[None, None, :] + 0.5 * (b + a)  # n_phi x 7 x n_gl
        wpsi = 0.5 * (b - a) * w[None, None, :]
        cps, sps = np.cos(psi), np.sin(psi)
        m2 = None
        for i in range(3):
            pi_ = (A[i, 0] * cph + A[i, 1] * sph)[:, None, None]
            h = (pi_ * cps + A[i, 2] * sps) ** 2
            if m2 is None:
                m2 = h
            else:
                m2 = np.minimum(m2, h) if which == "min" else np.maximum(m2, h)
        f = m2 if func is None else func(m2)
        inner = np.sum(f * cps * wpsi, axis=(1, 2))
        total += float(np.sum(inner * wphi))
    return total / (2 * math.pi)  # half sphere (phi in [0, pi]) has area 2 pi; integrand is even


def emin_quad(A, n_gl=48):
    return 3.0 * sphere_avg(A, None, n_gl)


def emax_quad(A, n_gl=48):
    """E max_i (a_i.g)^2 (the M = 1 retained energy for N = 3)."""
    return 3.0 * sphere_avg(A, None, n_gl, which="max")


def cube_quad(A, s, n_gl=48):
    """P(max_i |a_i.g| <= s) = E_u P(chi_3 <= s / max_i |a_i.u|)."""
    from scipy.special import erf

    def f(m2):
        x = s / np.sqrt(np.maximum(m2, 1e-300))
        return erf(x / math.sqrt(2)) - math.sqrt(2 / math.pi) * x * np.exp(-0.5 * x * x)

    return sphere_avg(A, f, n_gl, which="max")


def tail_quad(A, s, n_gl=48):
    """P(min_i |a_i.g| > s), by conditioning on the direction: P(chi_3 > s / m(u))."""
    from scipy.special import erfc

    def f(m2):
        x = s / np.sqrt(np.maximum(m2, 1e-300))
        return erfc(x / math.sqrt(2)) + math.sqrt(2 / math.pi) * x * np.exp(-0.5 * x * x)

    return sphere_avg(A, f, n_gl, zero_circles=True)


# ----------------------------------------------------------------------------------------------
# Method C: Monte Carlo
# ----------------------------------------------------------------------------------------------
def emin_mc(A, n=4_000_000, seed=0):
    rng = np.random.default_rng(seed)
    g = rng.standard_normal((n, 3))
    x = g @ np.asarray(A, dtype=float).T
    m = np.min(x * x, axis=1)
    return float(m.mean()), float(m.std(ddof=1) / math.sqrt(n))


# ----------------------------------------------------------------------------------------------
# rotations
# ----------------------------------------------------------------------------------------------
def cayley(a, b, c):
    """Exact rational rotation (I - K)(I + K)^{-1}, K = [[0,a,b],[-a,0,c],[-b,-c,0]].

    Works for Fractions, floats, mpf, arb."""
    d = 1 + a * a + b * b + c * c
    # (I-K)(I+K)^{-1} written out (Rodrigues/Cayley formula)
    return (
        ((1 + c * c - a * a - b * b) / d, (-2 * a - 2 * b * c) / d, (-2 * b + 2 * a * c) / d),
        ((2 * a - 2 * b * c) / d, (1 + b * b - a * a - c * c) / d, (-2 * c - 2 * a * b) / d),
        ((2 * b + 2 * a * c) / d, (2 * c - 2 * a * b) / d, (1 + a * a - b * b - c * c) / d),
    )


def rotvec(r):
    """Rotation matrix exp([r]_x) as numpy array (Rodrigues)."""
    r = np.asarray(r, dtype=float)
    th = np.linalg.norm(r)
    if th < 1e-15:
        return np.eye(3)
    k = r / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * (K @ K)
