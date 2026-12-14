"""Facility definitions: FCC-ee operating stages, the EIC, and reference DIS experiments.

All numbers are design/nominal values quoted for orientation; each carries a
``source`` string so it can be traced and updated.  Energies in GeV, currents in A.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .constants import C_LIGHT, M_E, M_NUCLEON

# ---------------------------------------------------------------------------
# FCC-ee
# ---------------------------------------------------------------------------
FCCEE_CIRCUMFERENCE_M = 90_658.7          # FCC Feasibility Study Report (2025)
FCCEE_F_REV = C_LIGHT / FCCEE_CIRCUMFERENCE_M   # revolution frequency [Hz] ~ 3.3 kHz
FCCEE_CROSSING_ANGLE = 0.030              # full horizontal crossing angle [rad]
SECONDS_PER_YEAR = 1.2e7                  # FCC-ee physics time: ~185 d x 75 % efficiency


@dataclass(frozen=True)
class FCCeeStage:
    """One FCC-ee operating point, seen as a lepton beam for a fixed target.

    Both the e- and the e+ beam pass the IP, each with ``current`` amperes, so
    a gas target at the IP is illuminated by *both* charges at once.
    """

    name: str
    label: str
    energy: float                 # beam energy [GeV]
    current: float                # current per beam [A]
    n_bunches: int
    lumi_lifetime_min: float      # luminosity (burn-off) lifetime of the beam [min]
    energy_acceptance: float      # momentum acceptance (fraction; smaller side)
    beta_y_star: float            # vertical beta* [m]
    years: float                  # run-plan duration [yr]
    ee_lumi_per_ip: float         # e+e- luminosity per IP [cm^-2 s^-1]
    source: str = ""

    @property
    def gamma(self) -> float:
        return self.energy / M_E

    @property
    def particles_per_second(self) -> float:
        """Beam particles crossing the IP per second (= I/e)."""
        from .constants import E_CHARGE
        return self.current / E_CHARGE

    @property
    def particles_in_ring(self) -> float:
        return self.particles_per_second / FCCEE_F_REV

    @property
    def bunch_crossing_rate(self) -> float:
        return self.n_bunches * FCCEE_F_REV

    def sqrt_s(self, target_mass: float = M_NUCLEON) -> float:
        return float(np.sqrt(fixed_target_s(self.energy, target_mass)))


_SRC = ("Currents/bunches: FCC FSR 2025 (accelerator overview, FCC Week 2025); "
        "lifetimes and energy acceptance: FCC-ee CDR (2019) Table 2.1")

FCCEE_STAGES: dict[str, FCCeeStage] = {
    "Z": FCCeeStage("Z", r"FCC-ee $Z$", 45.6, 1.294, 11200, 70.0, 0.013, 0.0007, 4.0, 1.4e36, _SRC),
    "WW": FCCeeStage("WW", r"FCC-ee $WW$", 80.0, 0.135, 1780, 50.0, 0.013, 0.001, 2.0, 2.0e35, _SRC),
    "ZH": FCCeeStage("ZH", r"FCC-ee $ZH$", 120.0, 0.0268, 440, 42.0, 0.017, 0.0007, 3.0, 7.5e34, _SRC),
    "tt": FCCeeStage("tt", r"FCC-ee $t\bar t$", 182.5, 0.0051, 60, 39.0, 0.025, 0.0016, 5.0, 1.4e34, _SRC),
}


# ---------------------------------------------------------------------------
# Generic beam configurations for the comparison plots
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Facility:
    """A DIS facility described by its lepton and (per-nucleon) hadron energies.

    ``hadron_energy == 0`` denotes a fixed target at rest.
    """

    name: str
    label: str
    lepton_energy: float
    hadron_energy: float = 0.0
    lepton: str = "e"
    positrons: bool = False
    lumi: float | None = None      # typical luminosity per nucleon [cm^-2 s^-1]
    kind: str = "reference"        # "fccee", "eic", "reference"
    notes: str = ""
    extra: dict = field(default_factory=dict)

    @property
    def fixed_target(self) -> bool:
        return self.hadron_energy == 0.0

    @property
    def s(self) -> float:
        if self.fixed_target:
            return fixed_target_s(self.lepton_energy, M_NUCLEON)
        return collider_s(self.lepton_energy, self.hadron_energy)

    @property
    def sqrt_s(self) -> float:
        return float(np.sqrt(self.s))

    @property
    def nu_max(self) -> float:
        """Maximum energy transfer in the nucleus rest frame (y=1)."""
        return (self.s - M_NUCLEON**2) / (2.0 * M_NUCLEON)


def fixed_target_s(e_beam: float, target_mass: float = M_NUCLEON, m_lepton: float = M_E) -> float:
    """s = m_l^2 + M^2 + 2 M E_beam for a lepton on a target at rest."""
    return m_lepton**2 + target_mass**2 + 2.0 * target_mass * e_beam


def collider_s(e_lepton: float, e_hadron: float, m_hadron: float = M_NUCLEON, m_lepton: float = M_E) -> float:
    pl = np.sqrt(e_lepton**2 - m_lepton**2)
    ph = np.sqrt(e_hadron**2 - m_hadron**2)
    return m_lepton**2 + m_hadron**2 + 2.0 * (e_lepton * e_hadron + pl * ph)


def fccee_facility(stage: str) -> Facility:
    st = FCCEE_STAGES[stage]
    return Facility(f"FCCee-{stage}", st.label, st.energy, 0.0, "e", True, None, "fccee",
                    "beam-gas fixed target at an FCC-ee IP; e- and e+ simultaneously")


EIC = {
    # EIC CDR (2021) Table 1.1 / Yellow Report: ep and eA (per nucleon) configurations
    "EIC-18x275": Facility("EIC-18x275", r"EIC $18\times275$", 18.0, 275.0, "e", False, 1.5e33, "eic"),
    "EIC-10x275": Facility("EIC-10x275", r"EIC $10\times275$", 10.0, 275.0, "e", False, 1.0e34, "eic"),
    "EIC-10x100": Facility("EIC-10x100", r"EIC $10\times100$", 10.0, 100.0, "e", False, 4.4e33, "eic"),
    "EIC-5x41": Facility("EIC-5x41", r"EIC $5\times41$", 5.0, 41.0, "e", False, 4.4e32, "eic"),
    "EIC-18x110A": Facility("EIC-18x110A", r"EIC $eA$ $18\times110$", 18.0, 110.0, "e", False, 1e33, "eic"),
}

REFERENCE = {
    "HERA": Facility("HERA", "HERA", 27.5, 920.0, "e", True, 5e31, notes="e+p and e-p, 1992-2007"),
    "HERMES": Facility("HERMES", "HERMES", 27.6, 0.0, "e", True, 5e31,
                       notes="HERA e+/e- ring on internal gas storage cell, 1995-2007"),
    "COMPASS": Facility("COMPASS", "COMPASS", 160.0, 0.0, "mu", True, 5e32, notes="mu+ (mu-) on solid targets"),
    "NMC": Facility("NMC", "NMC/EMC", 280.0, 0.0, "mu", True, None, notes="mu+ on nuclear targets"),
    "SLAC": Facility("SLAC", "SLAC E139", 24.5, 0.0, "e", False, None, notes="e- on nuclear targets"),
    "JLab12": Facility("JLab12", "JLab 12 GeV", 11.0, 0.0, "e", False, 1e35, notes="CEBAF e- (positron source proposed)"),
}


def all_facilities() -> dict[str, Facility]:
    out = {f"FCCee-{k}": fccee_facility(k) for k in FCCEE_STAGES}
    out.update(EIC)
    out.update(REFERENCE)
    return out
