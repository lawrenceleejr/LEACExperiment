"""Scattered-lepton acceptance models for a gas target at an FCC-ee IP.

The FCC-ee beams cross at 30 mrad; the detector solenoid axis bisects them,
so each beam travels at alpha = 15 mrad to the detector axis.  A lepton
scattered at polar angle theta (w.r.t. its beam) and azimuth phi has a
detector polar angle that depends on phi; acceptances are averaged over phi.

Angular windows are given either in the detector frame ("det", symmetric in
forward/backward, e.g. the central tracker/calorimeter), in the frame of the
outgoing beam ("beam", e.g. the luminosity calorimeter centred on the outgoing
beam pipe), or as a rectangular forward spectrometer aligned with the outgoing
beam ("spectrometer": theta > theta_min and projected angles |theta_x| <
tx_max, |theta_y| < ty_max, as for LHCb's 10-300 x 10-250 mrad).

``holes`` are dead cones, e.g. the beam pipe of the *other* beam, which enters
an arm aligned with the outgoing beam at the full crossing angle (30 mrad,
horizontal plane).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .facilities import FCCEE_CROSSING_ANGLE
from .kinematics import fixed_target_lepton

_PHI = np.linspace(0.0, 2.0 * np.pi, 72, endpoint=False)


@dataclass(frozen=True)
class Window:
    theta_min: float
    theta_max: float
    frame: str = "det"          # "det", "beam" or "spectrometer"
    tx_max: float = np.inf      # spectrometer: max horizontal projected angle [rad]
    ty_max: float = np.inf      # spectrometer: max vertical projected angle [rad]


@dataclass(frozen=True)
class Hole:
    """Dead cone of half-angle ``half_angle`` around direction (theta0, phi0) in the beam frame."""
    theta0: float
    phi0: float
    half_angle: float


@dataclass(frozen=True)
class DetectorModel:
    name: str
    label: str
    windows: tuple[Window, ...] = field(default_factory=tuple)
    e_min: float = 1.0           # minimum scattered-lepton energy [GeV]
    holes: tuple[Hole, ...] = field(default_factory=tuple)
    half_crossing: float = FCCEE_CROSSING_ANGLE / 2.0

    def theta_det(self, theta, phi):
        """Detector polar angle (folded to the forward hemisphere)."""
        a = self.half_crossing
        cz = np.cos(theta) * np.cos(a) - np.sin(theta) * np.cos(phi) * np.sin(a)
        t = np.arccos(np.clip(cz, -1.0, 1.0))
        return np.minimum(t, np.pi - t)

    def mask(self, th, ph):
        """Boolean acceptance for beam-frame directions (theta, phi) (broadcastable)."""
        th, ph = np.broadcast_arrays(np.asarray(th, float), np.asarray(ph, float))
        ok = np.zeros(th.shape, bool)
        td = None
        tb = np.minimum(th, np.pi - th)          # either arm (each beam has its own forward arm)
        for w in self.windows:
            if w.frame == "det":
                if td is None:
                    td = self.theta_det(th, ph)
                ok |= (td >= w.theta_min) & (td <= w.theta_max)
            elif w.frame == "beam":
                ok |= (tb >= w.theta_min) & (tb <= w.theta_max)
            elif w.frame == "spectrometer":
                tt = np.tan(np.clip(tb, 0.0, 1.5))
                tx = np.abs(np.arctan(tt * np.cos(ph)))
                ty = np.abs(np.arctan(tt * np.sin(ph)))
                ok |= (tb >= w.theta_min) & (tb <= w.theta_max) & (tx <= w.tx_max) & (ty <= w.ty_max)
            else:
                raise ValueError(f"unknown frame {w.frame!r}")
        for h in self.holes:
            cosd = (np.sin(tb) * np.sin(h.theta0) * np.cos(ph - h.phi0) + np.cos(tb) * np.cos(h.theta0))
            ok &= np.arccos(np.clip(cosd, -1.0, 1.0)) > h.half_angle
        return ok

    def accept(self, theta, e_prime):
        """Phi-averaged acceptance for lepton angle ``theta`` [rad] and energy ``e_prime`` [GeV]."""
        theta = np.asarray(theta, float)
        e_prime = np.asarray(e_prime, float)
        frac = self.mask(theta[..., None], _PHI).mean(axis=-1)
        return np.where(np.isfinite(theta) & (theta >= 0) & (e_prime >= self.e_min), frac, 0.0)

    def accept_direction(self, theta):
        """Phi-averaged geometric acceptance of a direction (no energy threshold), e.g. a hadron or jet."""
        theta = np.asarray(theta, float)
        frac = self.mask(np.nan_to_num(theta, nan=-1.0)[..., None], _PHI).mean(axis=-1)
        return np.where(np.isfinite(theta) & (theta >= 0), frac, 0.0)

    def accept_xq2(self, x, q2, e_beam):
        ep, th = fixed_target_lepton(x, q2, e_beam)
        return self.accept(np.nan_to_num(th, nan=-1.0), np.nan_to_num(ep, nan=-1.0))


HALF_PI = np.pi / 2.0

DETECTORS: dict[str, DetectorModel] = {d.name: d for d in [
    DetectorModel("ideal", r"ideal ($E'>1$ GeV)", (Window(0.0, HALF_PI, "beam"),)),
    DetectorModel("central", "central detector (>150 mrad)", (Window(0.150, HALF_PI, "det"),)),
    DetectorModel("central+lumical", "central + LumiCal (62-88 mrad)",
                  (Window(0.150, HALF_PI, "det"), Window(0.062, 0.088, "beam"))),
    DetectorModel("forward", "central + forward tagger (>10 mrad)",
                  (Window(0.150, HALF_PI, "det"), Window(0.010, 0.150, "beam"))),
]}


# --- LHCb-like forward spectrometer ------------------------------------------------
LHCB_TX, LHCB_TY = 0.300, 0.250          # LHCb: 10-300 mrad (bending) x 10-250 mrad (non-bending)
OTHER_BEAM_PIPE = Hole(FCCEE_CROSSING_ANGLE, np.pi, 0.005)   # incoming opposite beam, ~2.5 cm at 5 m


def lhcb_like(theta_min: float = 0.010, with_central: bool = False, hole: bool = True,
              e_min: float = 1.0, name: str | None = None) -> DetectorModel:
    """An LHCb-like spectrometer arm along each outgoing beam (both arms identical).

    ``theta_min`` is set by the outgoing beam pipe and its synchrotron-radiation
    masking; ``hole`` removes a 5 mrad cone around the other beam's pipe.
    """
    wins = [Window(theta_min, HALF_PI, "spectrometer", LHCB_TX, LHCB_TY)]
    if with_central:
        wins.append(Window(0.150, HALF_PI, "det"))
    tag = f"{1e3 * theta_min:g}"
    return DetectorModel(name or (f"lhcb{tag}" + ("+central" if with_central else "")),
                         f"LHCb-like arms ({tag}-300 mrad)" + (" + central" if with_central else ""),
                         tuple(wins), e_min, (OTHER_BEAM_PIPE,) if hole else ())


for _d in (lhcb_like(0.010, name="lhcb"), lhcb_like(0.010, with_central=True, name="lhcb+central")):
    DETECTORS[_d.name] = _d
