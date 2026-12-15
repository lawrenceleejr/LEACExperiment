"""Fisher-matrix sensitivity of the e-/e+ charge asymmetry to the C3q couplings.

Model per bin i of dataset k:   A_i = A_i(C3u, C3d) + delta_k
* delta_k is a charge-independent offset per dataset (e.g. the relative e-/e+
  luminosity, beam-current calibration or charge-dependent efficiency).  It is
  a free nuisance (or Gaussian-constrained with ``offset_prior``).  Because the
  electroweak asymmetry grows like Q^2 while delta is flat, the Q^2 lever arm
  separates the two.
* Each bin has statistical error 1/sqrt(N- + N+) and an uncorrelated
  systematic floor ``sys_floor`` (e.g. residual charge-odd QED radiative
  corrections or Coulomb-distortion uncertainties).
* Optional ``arm_tilt``: with a forward spectrometer, e- and e+ are measured in
  *different* arms (one along each outgoing beam).  A smooth arm-to-arm
  relative-efficiency difference is modelled as two further nuisances per
  dataset, linear in ln(theta_e) and in E'/E, free or with a Gaussian prior
  ``tilt_prior`` (size of the induced asymmetry per unit of the shape).
  Note: an *arbitrary* efficiency map eps(theta, E') is fully degenerate with
  A(x, Q2), so only smoothness or independent calibration breaks it.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .yields import BinnedYields


@dataclass
class AsymDataset:
    dA_du: np.ndarray
    dA_dd: np.ndarray
    sigma_stat: np.ndarray
    name: str = ""
    ln_theta: np.ndarray | None = None      # ln(lepton angle) at bin centre
    eprime_frac: np.ndarray | None = None   # E'/E at bin centre

    @classmethod
    def from_yields(cls, y: BinnedYields, name: str = "", min_counts: float = 100.0, scale: float = 1.0,
                    e_beam: float | None = None):
        """Flatten populated bins; ``scale`` multiplies the counts (e.g. number of years).

        Give ``e_beam`` to attach lepton-angle/energy information (needed for ``arm_tilt``).
        """
        n = (y.n_minus + y.n_plus).ravel() * scale
        sel = n >= min_counts
        lt = ef = None
        if e_beam is not None:
            from .kinematics import fixed_target_lepton
            X, Q = np.meshgrid(y.x_centers, y.q2_centers, indexing="ij")
            ep, th = fixed_target_lepton(X, Q, e_beam)
            lt = np.log(np.where(np.isfinite(th) & (th > 0), th, 1e-3)).ravel()[sel]
            ef = np.nan_to_num(ep / e_beam, nan=0.0).ravel()[sel]
        return cls(y.dA_dC3u.ravel()[sel], y.dA_dC3d.ravel()[sel], 1.0 / np.sqrt(n[sel]), name, lt, ef)


def fisher(datasets: list[AsymDataset], sys_floor: float = 0.0, offset_prior: float | None = None,
           free_offset: bool = True, arm_tilt: bool = False, tilt_prior: float | None = None) -> np.ndarray:
    """Fisher matrix for (C3u, C3d, [delta_k], [tilt_theta_k, tilt_E_k])."""
    k = len(datasets)
    n_off = k if free_offset else 0
    n_tilt = 2 * k if arm_tilt else 0
    npar = 2 + n_off + n_tilt
    F = np.zeros((npar, npar))
    for j, d in enumerate(datasets):
        w = 1.0 / (d.sigma_stat**2 + sys_floor**2)
        D = np.zeros((len(w), npar))
        D[:, 0], D[:, 1] = d.dA_du, d.dA_dd
        if free_offset:
            D[:, 2 + j] = 1.0
        if arm_tilt:
            if d.ln_theta is None:
                raise ValueError("arm_tilt needs datasets built with from_yields(..., e_beam=...)")
            i0 = 2 + n_off + 2 * j
            D[:, i0] = d.ln_theta - np.average(d.ln_theta, weights=w)
            D[:, i0 + 1] = d.eprime_frac - np.average(d.eprime_frac, weights=w)
        F += D.T @ (D * w[:, None])
        if free_offset and offset_prior is not None:
            F[2 + j, 2 + j] += 1.0 / offset_prior**2
        if arm_tilt and tilt_prior is not None:
            i0 = 2 + n_off + 2 * j
            F[i0, i0] += 1.0 / tilt_prior**2
            F[i0 + 1, i0 + 1] += 1.0 / tilt_prior**2
    return F


def combo_sigma(F: np.ndarray, g) -> float:
    """1-sigma error on the linear combination g . (C3u, C3d)."""
    g_full = np.zeros(F.shape[0])
    g_full[: len(g)] = g
    cov = np.linalg.pinv(F, rcond=1e-12)
    return float(np.sqrt(max(g_full @ cov @ g_full, 0.0)))


def sigma_2C3u_minus_C3d(datasets, **kw) -> float:
    return combo_sigma(fisher(datasets, **kw), (2.0, -1.0))
