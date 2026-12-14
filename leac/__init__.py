"""LEAC: a framework to study a beam-gas fixed-target programme at an FCC-ee IP.

Modules
-------
constants    physical constants
facilities   FCC-ee operating stages, EIC and reference DIS experiments
targets      gas species and target technologies (leak, storage cell, jet)
kinematics   DIS kinematics for fixed-target and collider geometries
beamgas      luminosity, beam lifetime and pile-up constraints
structure    unpolarised structure functions (ALLM97, EMC ratio, LO valence, gamma-Z)
dis          e+/e- neutral-current cross sections, charge asymmetry, Coulomb distortion
elastic      elastic e p scattering (Kelly form factors), epsilon reach
acceptance   detector acceptance models including the FCC-ee crossing angle
yields       binned event yields and statistical precision
fits         Fisher-matrix sensitivity to the C3q electroweak couplings
plotting     Tufte-style single-panel PDF helpers
"""

__version__ = "0.1.0"
