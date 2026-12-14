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

    @classmethod
    def from_yields(cls, y: BinnedYields, name: str = "", min_counts: float = 100.0, scale: float = 1.0):
        """Flatten populated bins; ``scale`` multiplies the counts (e.g. number of years)."""
        n = (y.n_minus + y.n_plus).ravel() * scale
        sel = n >= min_counts
        return cls(y.dA_dC3u.ravel()[sel], y.dA_dC3d.ravel()[sel], 1.0 / np.sqrt(n[sel]), name)


def fisher(datasets: list[AsymDataset], sys_floor: float = 0.0, offset_prior: float | None = None,
           free_offset: bool = True) -> np.ndarray:
    """Fisher matrix for (C3u, C3d, delta_1, ..., delta_K)."""
    k = len(datasets)
    npar = 2 + (k if free_offset else 0)
    F = np.zeros((npar, npar))
    for j, d in enumerate(datasets):
        w = 1.0 / (d.sigma_stat**2 + sys_floor**2)
        D = np.zeros((len(w), npar))
        D[:, 0], D[:, 1] = d.dA_du, d.dA_dd
        if free_offset:
            D[:, 2 + j] = 1.0
        F += D.T @ (D * w[:, None])
        if free_offset and offset_prior is not None:
            F[2 + j, 2 + j] += 1.0 / offset_prior**2
    return F


def combo_sigma(F: np.ndarray, g) -> float:
    """1-sigma error on the linear combination g . (C3u, C3d)."""
    g_full = np.zeros(F.shape[0])
    g_full[: len(g)] = g
    cov = np.linalg.pinv(F, rcond=1e-12)
    return float(np.sqrt(max(g_full @ cov @ g_full, 0.0)))


def sigma_2C3u_minus_C3d(datasets, **kw) -> float:
    return combo_sigma(fisher(datasets, **kw), (2.0, -1.0))
