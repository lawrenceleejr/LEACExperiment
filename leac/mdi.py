"""Machine-detector-interface estimates for a forward spectrometer on an e+/e- ring.

The decisive difference from LHCb: a spectrometer dipole whose field the
circulating beams cross bends 45-180 GeV *electrons*, which then radiate
synchrotron light.  LHCb's 4 Tm dipole deflects 7 TeV protons by 0.17 mrad;
here it would deflect the beam by tens of mrad and radiate MW-level power.
"""
from __future__ import annotations

import numpy as np

C_GAMMA = 8.846e-5     # m / GeV^3, synchrotron-radiation constant for electrons
C_BRHO = 0.299792458   # GeV / (T m)


def deflection_rad(e_beam: float, bdl_tm: float) -> float:
    """Bending angle [rad] of a beam of energy ``e_beam`` [GeV] in a field integral [T m]."""
    return C_BRHO * bdl_tm / e_beam


def sr_energy_loss_gev(e_beam: float, b_t: float, length_m: float) -> float:
    """Energy radiated per particle [GeV] crossing a uniform field B over length L.

    U = C_gamma E^4 L / (2 pi rho^2),  rho = E / (0.2998 B).
    """
    rho = e_beam / (C_BRHO * b_t)
    return C_GAMMA * e_beam**4 * length_m / (2.0 * np.pi * rho**2)


def sr_power_w(e_beam: float, current_a: float, b_t: float, length_m: float) -> float:
    """Synchrotron-radiation power [W] emitted by one beam in the magnet."""
    return sr_energy_loss_gev(e_beam, b_t, length_m) * 1e9 * current_a


def critical_energy_kev(e_beam: float, b_t: float) -> float:
    """Critical photon energy [keV]: E_c = 0.665 E^2[GeV] B[T]."""
    return 0.665 * e_beam**2 * b_t


def pt_kick_gev(bdl_tm: float) -> float:
    """Transverse-momentum kick [GeV] of a dipole: 0.3 * integral B dl."""
    return C_BRHO * bdl_tm


def momentum_resolution(p_gev, bdl_tm: float, sigma_pos_m: float = 50e-6, lever_m: float = 5.0,
                        ms_term: float = 0.004):
    """Rough dp/p for a dipole spectrometer: sagitta-like term (p/pt_kick)(sigma/lever) (+) multiple scattering."""
    p = np.asarray(p_gev, float)
    meas = p / pt_kick_gev(bdl_tm) * np.sqrt(2.0) * sigma_pos_m / lever_m
    return np.hypot(meas, ms_term)
