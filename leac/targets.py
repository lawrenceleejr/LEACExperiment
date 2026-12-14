"""Gas species and gas-target technologies for a beam-gas target at an FCC-ee IP."""
from __future__ import annotations

from dataclasses import dataclass

from .constants import K_BOLTZMANN


@dataclass(frozen=True)
class GasSpecies:
    symbol: str
    name: str
    Z: int                 # nuclear charge
    A: int                 # mass number (nucleons per nucleus)
    mass_amu: float        # atomic mass [u]
    polarizable: bool = False   # polarised target demonstrated (ABS / MEOP)

    @property
    def N(self) -> int:
        return self.A - self.Z

    @property
    def isoscalar(self) -> bool:
        return self.Z == self.N


GASES: dict[str, GasSpecies] = {g.symbol: g for g in [
    GasSpecies("H", "hydrogen", 1, 1, 1.008, True),
    GasSpecies("D", "deuterium", 1, 2, 2.014, True),
    GasSpecies("He3", "helium-3", 2, 3, 3.016, True),
    GasSpecies("He", "helium-4", 2, 4, 4.0026),
    GasSpecies("N", "nitrogen", 7, 14, 14.007),
    GasSpecies("Ne", "neon", 10, 20, 20.180),
    GasSpecies("Ar", "argon", 18, 40, 39.948),
    GasSpecies("Kr", "krypton", 36, 84, 83.798),
    GasSpecies("Xe", "xenon", 54, 131, 131.29),
]}


def areal_density_from_pressure(p_mbar: float, length_cm: float, temperature_k: float = 293.0,
                                 profile: str = "triangular", atoms_per_molecule: int = 1) -> float:
    """Areal density [atoms/cm^2] of a gas column of peak pressure ``p_mbar``.

    ``profile='triangular'`` models a localised leak whose pressure falls
    linearly to zero at both ends of ``length_cm`` (pumped by the adjacent
    vacuum system); ``'flat'`` models a uniform column (storage cell).
    """
    n_m3 = p_mbar * 100.0 / (K_BOLTZMANN * temperature_k)     # molecules / m^3
    n_cm3 = n_m3 * 1e-6
    shape = {"triangular": 0.5, "flat": 1.0}[profile]
    return n_cm3 * length_cm * shape * atoms_per_molecule


@dataclass(frozen=True)
class TargetConcept:
    name: str
    label: str
    areal_density: float      # atoms / cm^2 (for the reference gas, usually H or D)
    polarized: bool
    reference: str


TARGET_CONCEPTS: dict[str, TargetConcept] = {t.name: t for t in [
    TargetConcept("leak", "controlled leak (1e-6 mbar, 2 m)",
                  areal_density_from_pressure(1e-6, 200.0, atoms_per_molecule=2), False,
                  "pressure bump from a gas leak into the IP beam pipe"),
    TargetConcept("smog2", "SMOG2-type cell", 1e13, False,
                  "LHCb SMOG2 storage cell, H2 at ~1e13 atoms/cm^2"),
    TargetConcept("polcell", "polarised storage cell (ABS)", 7e13, True,
                  "HERMES polarised H internal target, ~7e13 atoms/cm^2"),
    TargetConcept("cell", "unpolarised storage cell", 1e15, False,
                  "HERMES high-density unpolarised running, 1e15-1e16 atoms/cm^2"),
    TargetConcept("jet", "cluster-jet target", 1e15, False,
                  "PANDA / ANKE cluster-jet design, ~1e15 atoms/cm^2"),
]}
