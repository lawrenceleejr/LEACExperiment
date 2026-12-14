"""DIS kinematics for fixed-target and head-on collider geometries.

Conventions
-----------
* Fixed target: lepton of energy ``E`` along +z hits a nucleon at rest.
  Scattering angle ``theta`` is measured from the incoming lepton direction.
* Collider: lepton along -z, hadron (per-nucleon energy ``Eh``) along +z;
  ``theta`` is measured from the hadron (+z) direction (HERA/EIC convention).
* Inclusive variables: Q^2 = x y (s - M^2) (lepton mass neglected),
  W^2 = M^2 + Q^2 (1-x)/x,  nu = Q^2 / (2 M x).
"""
from __future__ import annotations

import numpy as np

from .constants import M_NUCLEON


# --- invariant relations -----------------------------------------------------
def q2_from_xy(x, y, s, M=M_NUCLEON):
    return np.asarray(x) * np.asarray(y) * (s - M**2)


def y_from_xq2(x, q2, s, M=M_NUCLEON):
    return np.asarray(q2) / (np.asarray(x) * (s - M**2))


def x_from_yq2(y, q2, s, M=M_NUCLEON):
    return np.asarray(q2) / (np.asarray(y) * (s - M**2))


def w2(x, q2, M=M_NUCLEON):
    x = np.asarray(x)
    return M**2 + np.asarray(q2) * (1.0 - x) / x


def nu(x, q2, M=M_NUCLEON):
    return np.asarray(q2) / (2.0 * M * np.asarray(x))


def x_at_w2(w2_val, q2, M=M_NUCLEON):
    """Bjorken x at which W^2 equals ``w2_val`` for a given Q^2."""
    q2 = np.asarray(q2)
    return q2 / (q2 + w2_val - M**2)


def rapidity_cm_fixed_target(e_beam: float, M=M_NUCLEON) -> float:
    """Rapidity of the lepton-nucleon CM system in the lab (target at rest)."""
    return 0.5 * np.log((e_beam + M + e_beam) / (e_beam + M - e_beam))


# --- fixed target lab frame --------------------------------------------------
def fixed_target_lepton(x, q2, e_beam, M=M_NUCLEON):
    """Scattered lepton energy and polar angle [rad] in the target rest frame."""
    x, q2 = np.broadcast_arrays(np.asarray(x, float), np.asarray(q2, float))
    nu_ = q2 / (2.0 * M * x)
    ep = e_beam - nu_
    with np.errstate(invalid="ignore", divide="ignore"):
        s2 = q2 / (4.0 * e_beam * ep)
        theta = np.where((ep > 0) & (s2 <= 1), 2.0 * np.arcsin(np.sqrt(np.clip(s2, 0, 1))), np.nan)
    return ep, theta


def fixed_target_xq2(e_prime, theta, e_beam, M=M_NUCLEON):
    """Inverse of :func:`fixed_target_lepton`."""
    e_prime = np.asarray(e_prime, float)
    q2 = 4.0 * e_beam * e_prime * np.sin(np.asarray(theta) / 2.0) ** 2
    x = q2 / (2.0 * M * (e_beam - e_prime))
    return x, q2


def fixed_target_current_jet_angle(x, q2, e_beam, M=M_NUCLEON):
    """Polar angle of the virtual-photon (struck-quark) direction in the lab."""
    ep, th = fixed_target_lepton(x, q2, e_beam, M)
    qz = e_beam - ep * np.cos(th)
    qt = ep * np.sin(th)
    return np.arctan2(qt, qz)


def fixed_target_q2_at_angle(theta, e_beam, y=None, x=None, M=M_NUCLEON):
    """Q^2 at fixed lepton angle along a line of constant y (or of constant x)."""
    st = np.sin(np.asarray(theta) / 2.0) ** 2
    if y is not None:
        return 4.0 * e_beam**2 * (1.0 - np.asarray(y)) * st
    if x is not None:
        # Q^2 = 4E E' s,  E' = E - Q^2/(2Mx)  ->  Q^2 = 4E^2 s / (1 + 2 E s/(M x))
        return 4.0 * e_beam**2 * st / (1.0 + 2.0 * e_beam * st / (M * np.asarray(x)))
    raise ValueError("give y or x")


# --- head-on collider --------------------------------------------------------
def collider_lepton(x, q2, e_lepton, e_hadron, M=M_NUCLEON):
    """Scattered lepton energy and polar angle (w.r.t. hadron direction) for a collider."""
    s = 4.0 * e_lepton * e_hadron + M**2
    y = y_from_xq2(x, q2, s, M)
    ep = e_lepton * (1.0 - y) + q2 / (4.0 * e_lepton)
    cos_t = np.clip(q2 / (2.0 * e_lepton * ep) - 1.0, -1.0, 1.0)
    return ep, np.arccos(cos_t)


def pseudorapidity(theta):
    return -np.log(np.tan(np.asarray(theta) / 2.0))


# --- kinematic-plane boundaries ----------------------------------------------
def boundary_y(s, y, x, M=M_NUCLEON):
    """Q^2 along a line of constant inelasticity y."""
    return q2_from_xy(x, y, s, M)


def nu_range(s, y_min=0.01, y_max=0.95, M=M_NUCLEON):
    """Range of nu (nucleus rest frame) spanned for y in [y_min, y_max]."""
    nmax = (s - M**2) / (2.0 * M)
    return y_min * nmax, y_max * nmax
