"""Unpolarised nucleon and nuclear structure functions.

* ``f2_proton``   ALLM97 fit to world F2^p (Abramowicz & Levy, hep-ph/9712415),
                  valid from photoproduction through DIS, resonance-averaged.
* ``f2n_over_f2p`` simple n/p ratio  F2n/F2p = 1 - 0.8 x  (approximation).
* ``emc_ratio``   SLAC E139 fit sigma_A/sigma_D = C(x) A^alpha(x)
                  (Gomez et al., PRD 49 (1994) 4348), x clamped to [0.089, 0.8].
* ``xqv``         LO valence densities x u_v, x d_v (simple Beta-function shapes
                  normalised to the valence sum rules; Q^2 evolution neglected).
* ``R``           sigma_L/sigma_T, constant (default 0.2) -- user adjustable.
* gamma-Z interference structure functions in the LO quark-parton model.

These are adequate for rate and sensitivity estimates (tens of per cent);
a production study should swap in LHAPDF sets through the same interface.
"""
from __future__ import annotations

import numpy as np
from scipy.special import beta as beta_fn

from .constants import M_P, M_Z, SIN2_THETA_W, M_NUCLEON

# --- ALLM97 -----------------------------------------------------------------
_ALLM97 = dict(
    m02=0.31985, mP2=49.457, mR2=0.15052, Q02=0.52544, L2=0.06527,
    cP=(0.28067, 0.22291, 2.1979), aP=(-0.0808, -0.44812, 1.1709), bP=(0.36292, 1.8917, 1.8439),
    cR=(0.80107, 0.97307, 3.4942), aR=(0.58400, 0.37888, 2.6063), bR=(0.01147, 3.7582, 0.49338),
)


def f2_proton(x, q2):
    """F2 of the proton from the ALLM97 parameterisation."""
    p = _ALLM97
    x = np.asarray(x, float)
    q2 = np.asarray(q2, float)
    w2 = M_P**2 + q2 * (1.0 - x) / x
    t = np.log(np.log((q2 + p["Q02"]) / p["L2"]) / np.log(p["Q02"] / p["L2"]))

    def fall(c):   # g1 + (g1 - g2) (1/(1+t^g3) - 1)
        return c[0] + (c[0] - c[1]) * (1.0 / (1.0 + t ** c[2]) - 1.0)

    def rise(c):   # f1 + f2 t^f3
        return c[0] + c[1] * t ** c[2]

    cP, aP, bP = fall(p["cP"]), fall(p["aP"]), rise(p["bP"])
    cR, aR, bR = rise(p["cR"]), rise(p["aR"]), rise(p["bR"])
    xP = (q2 + p["mP2"]) / (q2 + p["mP2"] + w2 - M_P**2)
    xR = (q2 + p["mR2"]) / (q2 + p["mR2"] + w2 - M_P**2)
    f2p = cP * xP**aP * (1.0 - x) ** bP
    f2r = cR * xR**aR * (1.0 - x) ** bR
    return q2 / (q2 + p["m02"]) * (f2p + f2r)


def f2n_over_f2p(x):
    return np.clip(1.0 - 0.8 * np.asarray(x, float), 0.25, 1.0)


def emc_ratio(x, A: int):
    """sigma_A / sigma_D per nucleon (SLAC E139 fit). Returns 1 for A <= 2."""
    if A <= 2:
        return np.ones_like(np.asarray(x, float))
    xc = np.clip(np.asarray(x, float), 0.089, 0.8)
    alpha = (-0.070 + 2.189 * xc - 24.667 * xc**2 + 145.291 * xc**3 - 497.237 * xc**4
             + 1013.129 * xc**5 - 1208.393 * xc**6 + 775.767 * xc**7 - 205.872 * xc**8)
    lx = np.log(xc)
    c = np.exp(0.017 + 0.018 * lx + 0.005 * lx**2)
    return c * float(A) ** alpha


def f2_nucleus_per_nucleon(x, q2, Z: int, A: int):
    """F2^A / A  =  [(Z F2p + N F2n)/A] * (sigma_A/sigma_D)."""
    f2p = f2_proton(x, q2)
    f2n = f2p * f2n_over_f2p(x)
    return (Z * f2p + (A - Z) * f2n) / A * emc_ratio(x, A)


def R_ratio(x, q2, R0: float = 0.2):
    return np.full(np.broadcast(np.asarray(x), np.asarray(q2)).shape, R0, dtype=float)


def fl_from_f2(f2, x, q2, R0: float = 0.2, M=M_NUCLEON):
    """F_L = F2 (1 + 4 M^2 x^2/Q^2) R/(1+R)."""
    gamma2 = 1.0 + 4.0 * M**2 * np.asarray(x) ** 2 / np.asarray(q2)
    return f2 * gamma2 * R0 / (1.0 + R0)


# --- LO valence quarks -------------------------------------------------------
_A_V = 0.7          # small-x power of x q_v
_B_U, _B_D = 3.0, 4.0
_N_U = 2.0 / beta_fn(_A_V, _B_U + 1.0)
_N_D = 1.0 / beta_fn(_A_V, _B_D + 1.0)


def xqv(x):
    """(x u_v, x d_v) of the proton; normalised to 2 and 1 valence quarks."""
    x = np.asarray(x, float)
    xu = _N_U * x**_A_V * (1.0 - x) ** _B_U
    xd = _N_D * x**_A_V * (1.0 - x) ** _B_D
    return xu, xd


def xqv_nucleus_per_nucleon(x, Z: int, A: int, emc: bool = True):
    """Per-nucleon valence densities of a nucleus (isospin symmetry, optional EMC scaling)."""
    xu_p, xd_p = xqv(x)
    N = A - Z
    xu = (Z * xu_p + N * xd_p) / A
    xd = (Z * xd_p + N * xu_p) / A
    if emc:
        r = emc_ratio(x, A)
        xu, xd = xu * r, xd * r
    return xu, xd


# --- electroweak couplings -----------------------------------------------------
def ew_couplings(s2w: float = SIN2_THETA_W):
    """Vector / axial couplings (v, a) of e, u, d with the HERA normalisation."""
    return {
        "e": (-0.5 + 2.0 * s2w, -0.5),
        "u": (0.5 - 4.0 / 3.0 * s2w, 0.5),
        "d": (-0.5 + 2.0 / 3.0 * s2w, -0.5),
    }


def C3q_sm(s2w: float = SIN2_THETA_W):
    """Tree-level C3q = -2 g_A^e g_A^q in the convention where 2C3u - C3d = +3/2."""
    c = ew_couplings(s2w)
    return -2.0 * c["e"][1] * c["u"][1], -2.0 * c["e"][1] * c["d"][1]


def kappa_z(q2, s2w: float = SIN2_THETA_W):
    """Z/gamma propagator ratio  kappa = Q^2/(Q^2+M_Z^2) / (4 s_W^2 c_W^2)."""
    q2 = np.asarray(q2, float)
    return q2 / (q2 + M_Z**2) / (4.0 * s2w * (1.0 - s2w))


def xF3_tilde_gz(x, q2, Z: int, A: int, C3u: float | None = None, C3d: float | None = None,
                 s2w: float = SIN2_THETA_W):
    """Generalised xF3 (gamma-Z interference only) per nucleon.

    xF3~ = -a_e kappa xF3^{gZ} = kappa * x * sum_q e_q C3q (q - qbar)
    so that the unpolarised e-/e+ difference measures C3u and C3d directly.
    """
    cu0, cd0 = C3q_sm(s2w)
    C3u = cu0 if C3u is None else C3u
    C3d = cd0 if C3d is None else C3d
    xu, xd = xqv_nucleus_per_nucleon(x, Z, A)
    return kappa_z(q2, s2w) * ((2.0 / 3.0) * C3u * xu - (1.0 / 3.0) * C3d * xd)


def f2_gz_over_f2(x, Z: int, A: int, s2w: float = SIN2_THETA_W):
    """F2^{gZ}/F2^{gamma} in the valence-dominated quark-parton model (charge-even, tiny)."""
    c = ew_couplings(s2w)
    xu, xd = xqv_nucleus_per_nucleon(x, Z, A, emc=False)
    num = 2.0 * (2.0 / 3.0) * c["u"][0] * xu + 2.0 * (-1.0 / 3.0) * c["d"][0] * xd
    den = (4.0 / 9.0) * xu + (1.0 / 9.0) * xd
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, num / np.where(den > 0, den, 1.0), 0.0)
