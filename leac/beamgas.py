"""Beam-gas luminosity and the machine constraints on the gas density.

The FCC-ee beams circulate at f_rev ~ 3.3 kHz and pass the gas once per turn.
Every beam particle that loses more than the ring's energy acceptance
(bremsstrahlung) or is scattered beyond the angular acceptance (Coulomb) is
lost.  These single-gas-scattering losses add to the luminosity burn-off and
set an upper limit on the target thickness.  A second, independent limit is
the beam-gas interaction pile-up in the detector.
"""
from __future__ import annotations

import numpy as np

from .constants import ALPHA, M_E, R_E_CM, N_AVOGADRO, M_NUCLEON, NB_TO_CM2
from .facilities import FCCEE_F_REV, FCCeeStage
from .targets import GasSpecies


# --- luminosity ---------------------------------------------------------------
def luminosity(stage: FCCeeStage, areal_density: float, gas: GasSpecies | None = None,
               per_nucleon: bool = True) -> float:
    """Luminosity [cm^-2 s^-1] of ONE beam (e- or e+) on the gas.

    ``areal_density`` in atoms/cm^2.  If ``per_nucleon`` the result is
    multiplied by the mass number A (for per-nucleon cross sections).
    """
    a = gas.A if (gas is not None and per_nucleon) else 1
    return stage.particles_per_second * areal_density * a


# --- radiation length / bremsstrahlung -----------------------------------------
def _coulomb_correction(Z: int) -> float:
    a2 = (ALPHA * Z) ** 2
    return a2 * (1.0 / (1.0 + a2) + 0.20206 - 0.0369 * a2 + 0.0083 * a2**2 - 0.002 * a2**3)


def _lrad(Z: int) -> tuple[float, float]:
    table = {1: (5.31, 6.144), 2: (4.79, 5.621), 3: (4.74, 5.805), 4: (4.71, 5.924)}
    if Z in table:
        return table[Z]
    return np.log(184.15 * Z ** (-1.0 / 3.0)), np.log(1194.0 * Z ** (-2.0 / 3.0))


def brems_sigma0(Z: int) -> float:
    """A/(N_A X0) per atom [cm^2], Tsai's complete-screening radiation length (PDG 34.4.1)."""
    lrad, lprad = _lrad(Z)
    return 4.0 * ALPHA * R_E_CM**2 * (Z**2 * (lrad - _coulomb_correction(Z)) + Z * lprad)


def radiation_length_g_cm2(gas: GasSpecies) -> float:
    return gas.mass_amu / (N_AVOGADRO * brems_sigma0(gas.Z))


def brems_loss_cross_section(gas: GasSpecies, delta: float) -> float:
    """Cross section [cm^2/atom] for radiating a photon with k/E > delta.

    Integrates the complete-screening spectrum
    dsigma/dk = sigma0/k (4/3 - 4/3 v + v^2), v = k/E, from delta to 1.
    """
    integral = (4.0 / 3.0) * np.log(1.0 / delta) - (4.0 / 3.0) * (1.0 - delta) + 0.5 * (1.0 - delta**2)
    return brems_sigma0(gas.Z) * integral


def coulomb_loss_cross_section(gas: GasSpecies, gamma: float, theta_min: float) -> float:
    """Rutherford cross section [cm^2/atom] for scattering beyond ``theta_min`` [rad].

    sigma = 4 pi Z^2 r_e^2 / (gamma^2 theta_min^2) (small angle, ultra-relativistic,
    azimuthally averaged, unscreened since theta_min >> screening angle).
    """
    return 4.0 * np.pi * gas.Z**2 * R_E_CM**2 / (gamma**2 * theta_min**2)


def loss_cross_section(stage: FCCeeStage, gas: GasSpecies, theta_min: float = 3e-4) -> float:
    return (brems_loss_cross_section(gas, stage.energy_acceptance)
            + coulomb_loss_cross_section(gas, stage.gamma, theta_min))


def gas_lifetime_s(stage: FCCeeStage, gas: GasSpecies, areal_density: float,
                   theta_min: float = 3e-4) -> float:
    """Beam lifetime [s] from single beam-gas scattering at one IP."""
    rate = loss_cross_section(stage, gas, theta_min) * areal_density * FCCEE_F_REV
    return np.inf if rate == 0 else 1.0 / rate


def max_density_lifetime(stage: FCCeeStage, gas: GasSpecies, budget: float = 0.1,
                         theta_min: float = 3e-4) -> float:
    """Max areal density [atoms/cm^2] such that the gas loss rate is at most
    ``budget`` times the luminosity burn-off rate (1/tau_lumi)."""
    tau_lumi = stage.lumi_lifetime_min * 60.0
    return budget / (tau_lumi * loss_cross_section(stage, gas, theta_min) * FCCEE_F_REV)


def brems_power_w(stage: FCCeeStage, gas: GasSpecies, areal_density: float) -> float:
    """Total bremsstrahlung power [W] radiated forward by one beam in the gas."""
    t_over_x0 = areal_density * gas.mass_amu / N_AVOGADRO / radiation_length_g_cm2(gas)
    return stage.current * stage.energy * 1e9 * t_over_x0


# --- interaction rates and pile-up ----------------------------------------------
def sigma_gamma_p_mb(w):
    """Total real-photon proton cross section [mb], Donnachie-Landshoff (1992)."""
    s = np.asarray(w) ** 2
    return 0.0677 * s**0.0808 + 0.129 * s**-0.4525


def photoproduction_cross_section_nb(e_beam: float, q2_max: float = 1.0, w_min: float = 2.0,
                                     M: float = M_NUCLEON, n: int = 4000) -> float:
    """Electroproduction cross section with Q^2 < q2_max, W > w_min, per nucleon [nb].

    Equivalent-photon approximation with the Weizsaecker-Williams flux
    including the m_e^2 term; sigma_gamma_p from Donnachie-Landshoff.
    """
    s = M**2 + 2.0 * M * e_beam
    y_min = (w_min**2 - M**2) / (s - M**2)
    y = np.geomspace(y_min, 0.999, n)
    q2min = M_E**2 * y**2 / (1.0 - y)
    flux = ALPHA / (2.0 * np.pi) * ((1.0 + (1.0 - y) ** 2) / y * np.log(q2_max / q2min)
                                    - 2.0 * M_E**2 * y * (1.0 / q2min - 1.0 / q2_max))
    w = np.sqrt(M**2 + y * (s - M**2))
    integrand = flux * sigma_gamma_p_mb(w) * 1e6       # nb
    return float(np.trapezoid(integrand, y))


def interaction_rate_hz(stage: FCCeeStage, gas: GasSpecies, areal_density: float,
                        sigma_per_nucleon_nb: float, both_beams: bool = True) -> float:
    lum = luminosity(stage, areal_density, gas)
    return lum * sigma_per_nucleon_nb * NB_TO_CM2 * (2.0 if both_beams else 1.0)


def max_density_pileup(stage: FCCeeStage, gas: GasSpecies, sigma_per_nucleon_nb: float,
                       mu_max: float = 1e-2) -> float:
    """Max areal density such that the mean number of beam-gas interactions
    (both beams, sigma_per_nucleon) per bunch crossing is at most ``mu_max``."""
    rate_per_density = interaction_rate_hz(stage, gas, 1.0, sigma_per_nucleon_nb)
    return mu_max * stage.bunch_crossing_rate / rate_per_density

