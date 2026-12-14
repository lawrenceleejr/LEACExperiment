"""Elastic e p scattering: Kelly (2004) form factors, Rosenbluth cross section,
and the virtual-photon polarisation epsilon that controls two-photon exchange.

TPE corrections to the e+p/e-p ratio scale like (1 - epsilon) (they vanish at
epsilon -> 1).  A multi-GeV fixed target sees only very forward elastic
scattering, i.e. epsilon close to 1 -- see :func:`epsilon`.
"""
from __future__ import annotations

import numpy as np

from .constants import ALPHA, HBARC2_NB, M_P

MU_P = 2.79284734

# Kelly, PRC 70 (2004) 068202: G = sum_{k=0..1} a_k tau^k / (1 + sum_{k=1..3} b_k tau^k)
_KELLY_GEP = ((1.0, -0.24), (10.98, 12.82, 21.97))
_KELLY_GMP = ((1.0, 0.12), (10.97, 18.86, 6.55))


def _kelly(q2, par):
    tau = np.asarray(q2, float) / (4.0 * M_P**2)
    (a0, a1), (b1, b2, b3) = par
    return (a0 + a1 * tau) / (1.0 + b1 * tau + b2 * tau**2 + b3 * tau**3)


def gep(q2):
    return _kelly(q2, _KELLY_GEP)


def gmp(q2):
    return MU_P * _kelly(q2, _KELLY_GMP)


def dipole(q2, lam2=0.71):
    return (1.0 + np.asarray(q2, float) / lam2) ** -2


def eprime_elastic(e_beam, theta):
    return e_beam / (1.0 + 2.0 * e_beam / M_P * np.sin(np.asarray(theta) / 2.0) ** 2)


def theta_elastic(e_beam, q2):
    """Electron scattering angle [rad] for elastic scattering at Q^2."""
    q2 = np.asarray(q2, float)
    ep = e_beam - q2 / (2.0 * M_P)
    return 2.0 * np.arcsin(np.sqrt(np.clip(q2 / (4.0 * e_beam * ep), 0.0, 1.0)))


def q2_max_elastic(e_beam):
    return 4.0 * e_beam**2 / (1.0 + 2.0 * e_beam / M_P)


def epsilon(e_beam, q2):
    tau = np.asarray(q2, float) / (4.0 * M_P**2)
    th = theta_elastic(e_beam, q2)
    return 1.0 / (1.0 + 2.0 * (1.0 + tau) * np.tan(th / 2.0) ** 2)


def dsigma_dq2(e_beam, q2):
    """Born elastic e p cross section dsigma/dQ^2 [nb/GeV^2] (one-photon exchange)."""
    q2 = np.asarray(q2, float)
    tau = q2 / (4.0 * M_P**2)
    th = theta_elastic(e_beam, q2)
    ep = eprime_elastic(e_beam, th)
    s2 = np.sin(th / 2.0) ** 2
    mott = ALPHA**2 * (1.0 - s2) / (4.0 * e_beam**2 * s2**2) * ep / e_beam
    ge, gm = gep(q2), gmp(q2)
    dsdo = mott * ((ge**2 + tau * gm**2) / (1.0 + tau) + 2.0 * tau * gm**2 * np.tan(th / 2.0) ** 2)
    # dQ^2 = (E E'/pi) dOmega  (azimuth integrated)
    return dsdo * np.pi / (e_beam * ep) * HBARC2_NB


def counts_above_q2(e_beam, q2_grid, lumi_int_nb):
    """Expected elastic counts with Q^2 > q2 (for each q2 in ``q2_grid``) for luminosity in nb^-1."""
    q2max = q2_max_elastic(e_beam)
    out = []
    for q in np.atleast_1d(q2_grid):
        g = np.geomspace(q, q2max * 0.999, 400)
        out.append(np.trapezoid(dsigma_dq2(e_beam, g), g) * lumi_int_nb if q < q2max else 0.0)
    return np.array(out)
