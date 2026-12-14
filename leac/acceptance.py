"""Scattered-lepton acceptance models for a gas target at an FCC-ee IP.

The FCC-ee beams cross at 30 mrad; the detector solenoid axis bisects them,
so each beam travels at alpha = 15 mrad to the detector axis.  A lepton
scattered at polar angle theta (w.r.t. its beam) and azimuth phi has a
detector polar angle that depends on phi; acceptances are averaged over phi.

Angular windows are given either in the detector frame ("det", symmetric in
forward/backward, e.g. the central tracker/calorimeter) or in the frame of the
outgoing beam ("beam", e.g. the luminosity calorimeter centred on the outgoing
beam pipe).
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
    frame: str = "det"          # "det" or "beam"


@dataclass(frozen=True)
class DetectorModel:
    name: str
    label: str
    windows: tuple[Window, ...] = field(default_factory=tuple)
    e_min: float = 1.0           # minimum scattered-lepton energy [GeV]
    half_crossing: float = FCCEE_CROSSING_ANGLE / 2.0

    def theta_det(self, theta, phi):
        """Detector polar angle (folded to the forward hemisphere)."""
        a = self.half_crossing
        cz = np.cos(theta) * np.cos(a) - np.sin(theta) * np.cos(phi) * np.sin(a)
        t = np.arccos(np.clip(cz, -1.0, 1.0))
        return np.minimum(t, np.pi - t)

    def accept(self, theta, e_prime):
        """Phi-averaged acceptance for lepton angle ``theta`` [rad] and energy ``e_prime`` [GeV]."""
        theta = np.asarray(theta, float)
        e_prime = np.asarray(e_prime, float)
        th = theta[..., None]
        ph = _PHI
        ok = np.zeros(np.broadcast_shapes(th.shape, ph.shape), bool)
        td = None
        for w in self.windows:
            if w.frame == "det":
                if td is None:
                    td = self.theta_det(th, ph)
                ok |= (td >= w.theta_min) & (td <= w.theta_max)
            else:
                tb = np.minimum(th, np.pi - th) * np.ones_like(ph)
                ok |= (tb >= w.theta_min) & (tb <= w.theta_max)
        frac = ok.mean(axis=-1)
        frac = np.where(np.isfinite(theta) & (e_prime >= self.e_min), frac, 0.0)
        return frac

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
