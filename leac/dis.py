"""Neutral-current e+/e- DIS cross sections on nucleons and nuclei.

    d2sigma(e^{+-})/dx dQ2 = 2 pi alpha^2 / (x Q^4)
         [ Y+ F2~ - y^2 F_L  -/+  Y- xF3~ ]          (per nucleon)

with Y+- = 1 +- (1-y)^2 and the exact target-mass form of the F2 term,
    Y+ F2 - y^2 F_L  ->  2 [x y^2 F1 + (1 - y - x^2 y^2 M^2/Q^2) F2].
Only photon exchange and the gamma-Z interference are kept (Z^2 terms are
O(kappa^2) ~ 1e-4 at these Q^2).  The interference gives the leading
lepton-charge asymmetry

    A_{-+} = (sigma^- - sigma^+)/(sigma^- + sigma^+)  ~  (Y-/Y+) xF3~ / F2,

directly proportional to the electron-quark couplings C3q.
QED radiative corrections are not applied (they are charge-odd at O(alpha)
and are treated as a systematic in :mod:`leac.fits`).
"""
from __future__ import annotations

import numpy as np

from .constants import ALPHA, HBARC2_NB, M_NUCLEON, HBARC_GEV_FM
from . import structure as sf


def _f2_tilde(x, q2, Z, A, charge_even_ew=True):
    f2 = sf.f2_nucleus_per_nucleon(x, q2, Z, A)
    if charge_even_ew:
        ve = sf.ew_couplings()["e"][0]
        f2 = f2 * (1.0 - ve * sf.kappa_z(q2) * sf.f2_gz_over_f2(x, Z, A))
    return f2


def d2sigma_dxdq2(x, q2, s, Z: int = 1, A: int = 1, charge: int = -1,
                  C3u: float | None = None, C3d: float | None = None,
                  R0: float = 0.2, M: float = M_NUCLEON):
    """Per-nucleon NC cross section [nb/GeV^2] for a lepton of charge ``charge`` (+1/-1)."""
    x = np.asarray(x, float)
    q2 = np.asarray(q2, float)
    y = q2 / (x * (s - M**2))
    f2 = _f2_tilde(x, q2, Z, A)
    gamma2 = 1.0 + 4.0 * M**2 * x**2 / q2
    two_xf1 = f2 * gamma2 / (1.0 + R0)
    xf3 = sf.xF3_tilde_gz(x, q2, Z, A, C3u, C3d)
    ym = 1.0 - (1.0 - y) ** 2
    # 2 [x y^2 F1 + (1 - y - x^2 y^2 M^2/Q^2) F2]  with  2 x F1 = F2 gamma^2/(1+R)
    bracket = y**2 * two_xf1 + 2.0 * (1.0 - y - x**2 * y**2 * M**2 / q2) * f2
    sign = -float(charge)        # e- : +Y- xF3,  e+ : -Y- xF3
    sig = 2.0 * np.pi * ALPHA**2 / (x * q2**2) * (bracket + sign * ym * xf3) * HBARC2_NB
    phys = (y > 0) & (y <= 1) & (sig > 0)
    return np.where(phys, sig, 0.0)


def charge_asymmetry(x, q2, s, Z: int = 1, A: int = 1, **kw):
    """A = (sigma(e-) - sigma(e+)) / (sigma(e-) + sigma(e+))."""
    sm = d2sigma_dxdq2(x, q2, s, Z, A, -1, **kw)
    sp = d2sigma_dxdq2(x, q2, s, Z, A, +1, **kw)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(sm + sp > 0, (sm - sp) / (sm + sp), np.nan)


def asymmetry_derivatives(x, q2, s, Z: int, A: int, eps: float = 0.05):
    """dA/dC3u and dA/dC3d (A is linear in C3q to excellent approximation)."""
    cu, cd = sf.C3q_sm()
    a0 = charge_asymmetry(x, q2, s, Z, A, C3u=cu, C3d=cd)
    du = (charge_asymmetry(x, q2, s, Z, A, C3u=cu + eps, C3d=cd) - a0) / eps
    dd = (charge_asymmetry(x, q2, s, Z, A, C3u=cu, C3d=cd + eps) - a0) / eps
    return du, dd


# --- lab-frame (E', theta) form and Coulomb distortion -------------------------
def d2sigma_domega_deprime(e_beam, e_prime, theta, Z=1, A=1, charge=-1, M=M_NUCLEON, **kw):
    """Per-nucleon cross section d2sigma/dOmega dE' [nb/(sr GeV)], target at rest.

    Jacobian: d2sigma/dOmega dE' = (E E' x / (pi nu)) d2sigma/dx dQ2.
    """
    e_prime = np.asarray(e_prime, float)
    nu_ = e_beam - e_prime
    q2 = 4.0 * e_beam * e_prime * np.sin(np.asarray(theta) / 2.0) ** 2
    x = q2 / (2.0 * M * nu_)
    s = M**2 + 2.0 * M * e_beam
    return e_beam * e_prime * x / (np.pi * nu_) * d2sigma_dxdq2(x, q2, s, Z, A, charge, M=M, **kw)


def coulomb_potential_gev(Z: int, A: int) -> float:
    """Effective Coulomb potential at the nuclear centre-ish, V0 = 3 alpha Z /(2 R), R = 1.2 A^(1/3) fm.

    (The effective-momentum approximation commonly uses ~0.75-0.8 of this.)
    """
    if Z <= 1:
        return 0.0
    r_fm = 1.2 * A ** (1.0 / 3.0)
    return 1.5 * ALPHA * Z / r_fm * HBARC_GEV_FM


def coulomb_ema_ratio(e_beam, e_prime, theta, Z, A, charge, v_scale: float = 0.775, **kw):
    """sigma_EMA / sigma_Born for a lepton of given charge in the effective momentum approximation.

    E -> E + q_l V, E' -> E' + q_l V with q_l V > 0 for electrons (attractive),
    plus the focusing factor (E_eff/E)^2; Aste & Trautmann / Gaskell et al. prescription.
    """
    V = -charge * v_scale * coulomb_potential_gev(Z, A)   # e- (charge -1) gains energy
    e_eff = e_beam + V
    ep_eff = np.asarray(e_prime) + V
    born = d2sigma_domega_deprime(e_beam, e_prime, theta, Z, A, charge, **kw)
    ema = d2sigma_domega_deprime(e_eff, ep_eff, theta, Z, A, charge, **kw) * (e_eff / e_beam) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(born > 0, ema / born, np.nan)


def coulomb_charge_asymmetry(e_beam, x, q2, Z, A, **kw):
    """Charge asymmetry induced by Coulomb distortion alone (EMA), at fixed (x, Q2)."""
    from .kinematics import fixed_target_lepton
    ep, th = fixed_target_lepton(x, q2, e_beam)
    rm = coulomb_ema_ratio(e_beam, ep, th, Z, A, -1, **kw)
    rp = coulomb_ema_ratio(e_beam, ep, th, Z, A, +1, **kw)
    return (rm - rp) / (rm + rp)


def integrated_cross_section_nb(s, Z=1, A=1, charge=-1, q2_min=1.0, w2_min=4.0, y_min=0.01,
                                y_max=0.95, n=240, M=M_NUCLEON, accept=None):
    """Total DIS cross section [nb] in the cut region (optionally weighted by ``accept(x,q2)``)."""
    lq = np.linspace(np.log(q2_min), np.log(s - M**2), n)
    lx = np.linspace(np.log(1e-6), 0.0, n)
    LX, LQ = np.meshgrid(lx, lq, indexing="ij")
    X, Q2 = np.exp(LX), np.exp(LQ)
    Y = Q2 / (X * (s - M**2))
    W2 = M**2 + Q2 * (1 - X) / X
    mask = (Y >= y_min) & (Y <= y_max) & (W2 >= w2_min) & (X < 1)
    sig = np.where(mask, d2sigma_dxdq2(X, Q2, s, Z, A, charge), 0.0) * X * Q2
    if accept is not None:
        sig = sig * np.where(mask, accept(X, Q2), 0.0)
    return float(np.trapezoid(np.trapezoid(sig, lq, axis=1), lx))
