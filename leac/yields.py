"""Binned event yields in the (x, Q^2) plane for e- and e+ beams on a gas target."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import M_NUCLEON, NB_TO_CM2
from .dis import d2sigma_dxdq2
from .structure import C3q_sm


@dataclass
class Cuts:
    q2_min: float = 1.0
    w2_min: float = 4.0
    y_min: float = 0.01
    y_max: float = 0.95


@dataclass
class BinnedYields:
    x_edges: np.ndarray
    q2_edges: np.ndarray
    sigma_minus: np.ndarray      # accepted cross section per bin [nb]  (e-)
    sigma_plus: np.ndarray       # (e+)
    n_minus: np.ndarray          # expected counts
    n_plus: np.ndarray
    dsig_du: np.ndarray          # d(sigma- - sigma+)/dC3u per bin [nb]
    dsig_dd: np.ndarray

    @property
    def asym(self):
        s = self.sigma_minus + self.sigma_plus
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(s > 0, (self.sigma_minus - self.sigma_plus) / s, np.nan)

    @property
    def dA_dC3u(self):
        s = self.sigma_minus + self.sigma_plus
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(s > 0, self.dsig_du / s, 0.0)

    @property
    def dA_dC3d(self):
        s = self.sigma_minus + self.sigma_plus
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(s > 0, self.dsig_dd / s, 0.0)

    @property
    def stat_err_asym(self):
        n = self.n_minus + self.n_plus
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(n > 0, 1.0 / np.sqrt(n), np.inf)

    @property
    def x_centers(self):
        return np.sqrt(self.x_edges[1:] * self.x_edges[:-1])

    @property
    def q2_centers(self):
        return np.sqrt(self.q2_edges[1:] * self.q2_edges[:-1])


def log_edges(lo, hi, per_decade):
    n = max(1, int(round(np.log10(hi / lo) * per_decade)))
    return np.geomspace(lo, hi, n + 1)


def binned_yields(e_beam: float, Z: int, A: int, lumi_int_minus_nb: float, lumi_int_plus_nb: float | None = None,
                  detector=None, cuts: Cuts | None = None, x_edges=None, q2_edges=None,
                  nsub: int = 8, M: float = M_NUCLEON, C3_step: float = 0.05) -> BinnedYields:
    """Integrate d2sigma/dxdQ2 x acceptance over (x, Q2) bins.

    ``lumi_int_*_nb`` are integrated per-nucleon luminosities in nb^-1 for the e- and e+ beam.
    """
    cuts = cuts or Cuts()
    lumi_int_plus_nb = lumi_int_minus_nb if lumi_int_plus_nb is None else lumi_int_plus_nb
    s = M**2 + 2.0 * M * e_beam
    x_edges = log_edges(1e-4, 1.0, 5) if x_edges is None else np.asarray(x_edges)
    q2_edges = log_edges(1.0, 1e3, 5) if q2_edges is None else np.asarray(q2_edges)
    nx, nq = len(x_edges) - 1, len(q2_edges) - 1
    cu, cd = C3q_sm()
    out = {k: np.zeros((nx, nq)) for k in ("sm", "sp", "du", "dd")}
    # Gauss-Legendre-free: midpoint rule in log space inside each bin
    u = (np.arange(nsub) + 0.5) / nsub
    for i in range(nx):
        lx = np.log(x_edges[i]) + u * np.log(x_edges[i + 1] / x_edges[i])
        for j in range(nq):
            lq = np.log(q2_edges[j]) + u * np.log(q2_edges[j + 1] / q2_edges[j])
            LX, LQ = np.meshgrid(lx, lq, indexing="ij")
            X, Q2 = np.exp(LX), np.exp(LQ)
            Y = Q2 / (X * (s - M**2))
            W2 = M**2 + Q2 * (1 - X) / X
            mask = (Y >= cuts.y_min) & (Y <= cuts.y_max) & (W2 >= cuts.w2_min) & (Q2 >= cuts.q2_min) & (X < 1)
            if not mask.any():
                continue
            jac = X * Q2 * np.log(x_edges[i + 1] / x_edges[i]) * np.log(q2_edges[j + 1] / q2_edges[j]) / nsub**2
            acc = mask.astype(float)
            if detector is not None:
                acc = acc * detector.accept_xq2(X, Q2, e_beam)
            w = jac * acc
            sm = d2sigma_dxdq2(X, Q2, s, Z, A, -1, cu, cd)
            sp = d2sigma_dxdq2(X, Q2, s, Z, A, +1, cu, cd)
            dm_u = d2sigma_dxdq2(X, Q2, s, Z, A, -1, cu + C3_step, cd) - sm
            dp_u = d2sigma_dxdq2(X, Q2, s, Z, A, +1, cu + C3_step, cd) - sp
            dm_d = d2sigma_dxdq2(X, Q2, s, Z, A, -1, cu, cd + C3_step) - sm
            dp_d = d2sigma_dxdq2(X, Q2, s, Z, A, +1, cu, cd + C3_step) - sp
            out["sm"][i, j] = np.sum(sm * w)
            out["sp"][i, j] = np.sum(sp * w)
            out["du"][i, j] = np.sum((dm_u - dp_u) * w) / C3_step
            out["dd"][i, j] = np.sum((dm_d - dp_d) * w) / C3_step
    return BinnedYields(x_edges, q2_edges, out["sm"], out["sp"],
                        out["sm"] * lumi_int_minus_nb, out["sp"] * lumi_int_plus_nb,
                        out["du"], out["dd"])


def integrated_lumi_nb(lumi_cm2s: float, seconds: float) -> float:
    """Convert luminosity [cm^-2 s^-1] x time [s] to nb^-1."""
    return lumi_cm2s * seconds * NB_TO_CM2
