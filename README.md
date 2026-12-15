# LEAC: beam–gas fixed-target physics at an FCC-ee IP

LEAC is a lightweight Python framework for studying the physics reach of
admitting gas at an FCC-ee interaction point and using the beam–gas
collisions as a fixed-target lepton–nucleus experiment. The e⁻ and e⁺ beams
cross the gas simultaneously. The framework compares this option with the EIC
and with past DIS experiments.

**Start with the write-up: [`docs/physics_case.md`](docs/physics_case.md).**
The auto-generated tables are in [`results/summary.md`](results/summary.md), and
the figures (Tufte-style, one panel per PDF) are in [`figures/`](figures).

## Quick start

```sh
pip install -r requirements.txt
./run.sh test                    # unit tests (Docker if available, else host)
./run.sh studies                 # regenerate figures/ and results/
./run.sh studies lumi asymmetry  # a subset
FORCE_HOST=1 ./run.sh all        # force running on the host
```

```python
from leac import facilities, targets, beamgas, dis, acceptance, yields, fits

st = facilities.FCCEE_STAGES["Z"]                     # 45.6 GeV, 1.29 A per beam
D = targets.GASES["D"]
L = beamgas.luminosity(st, 1e14, D)                    # per nucleon, per beam [cm^-2 s^-1]
s = facilities.fixed_target_s(st.energy)
A = dis.charge_asymmetry(0.3, 20.0, s, D.Z, D.A)       # (sigma_e- - sigma_e+)/(sum)
y = yields.binned_yields(st.energy, D.Z, D.A, yields.integrated_lumi_nb(L, 4 * 1.2e7),
                         detector=acceptance.DETECTORS["central+lumical"])
print(fits.sigma_2C3u_minus_C3d([fits.AsymDataset.from_yields(y)]))
```

## Package layout

| module | contents |
|---|---|
| `leac/facilities.py` | FCC-ee stages (energy, current, bunches, lifetime, acceptance, run plan), EIC configurations, HERMES/COMPASS/JLab/HERA |
| `leac/targets.py` | gas species; target concepts (leak, SMOG2 cell, polarised cell, unpolarised cell, cluster jet); pressure → areal density |
| `leac/kinematics.py` | fixed-target and collider DIS kinematics; lepton and current-jet angles; plane boundaries |
| `leac/beamgas.py` | luminosity; Tsai radiation length; bremsstrahlung and Coulomb beam-loss cross sections; lifetime and pile-up limits on density; photoproduction cross section |
| `leac/structure.py` | ALLM97 F₂ᵖ, F₂ⁿ/F₂ᵖ, SLAC E139 EMC ratio, LO valence quarks, γZ couplings, κ_Z, xF̃₃ in terms of C₃q |
| `leac/dis.py` | e± NC cross sections with γZ interference; charge asymmetry; Coulomb distortion (effective-momentum approximation) |
| `leac/elastic.py` | Kelly form factors; Rosenbluth cross section; ε; elastic count reach |
| `leac/acceptance.py` | detector models (ideal, central >150 mrad, + LumiCal, + forward tagger, LHCb-like two-arm spectrometer `lhcb_like(theta_min)` with the other beam's pipe as a dead cone), 30 mrad crossing angle |
| `leac/mdi.py` | machine–detector interface: dipole beam deflection, synchrotron-radiation power, critical energy, rough spectrometer resolution |
| `leac/yields.py` | binned e⁻ and e⁺ yields and dA/dC₃q in (x, Q²) |
| `leac/fits.py` | Fisher matrix for C₃u, C₃d with a free e⁺/e⁻ normalisation offset, a systematic floor, and optional arm-to-arm efficiency tilts |
| `leac/plotting.py` | Tufte style (range frames, direct labels, single-panel PDFs) |
| `scripts/run_studies.py` | all studies → `figures/*.pdf`, `results/summary.md`, `results/summary.json` |

## Main assumptions (edit them in one place)

* Machine parameters: FCC Feasibility Study (2025) currents and bunch numbers;
  FCC-ee CDR luminosity lifetimes and energy acceptances; 1.2×10⁷ s per year.
* Baseline target: D at 10¹⁴ atoms/cm². The density limits use a lifetime
  budget of 10 % of burn-off and a pile-up budget of μ ≤ 10⁻³ (10⁻²) per
  crossing. See `BASE_*` in `scripts/run_studies.py`.
* Detector: the FCC-ee central detector starts at 150 mrad from the solenoid
  axis; the LumiCal covers 62–88 mrad around the outgoing beam.
* Physics models give approximate rates and sensitivities, roughly at the
  tens-of-percent level; see the module docstrings. Radiative corrections are
  not applied.
