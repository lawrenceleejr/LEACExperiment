# A beam–gas fixed-target programme at an FCC-ee interaction point

*First-look study made with the LEAC framework. Every number below comes from
`scripts/run_studies.py`. The full tables are in
[`results/summary.md`](../results/summary.md) and the figures are in
[`figures/`](../figures).*

## 1. The idea

At the Z pole each FCC-ee beam carries about 1.3 A. That is 8×10¹⁸ leptons per
second through every interaction point (IP). If a small amount of gas is
admitted at one IP, the gas becomes a fixed target. This could be a controlled
leak, a HERMES- or SMOG2-style storage cell, or a cluster jet. Two features
stand out:

* **Both beams pass the target at the same time.** The e⁻ beam crosses the gas
  in one direction and the e⁺ beam in the other. Both charges see the same
  target, in the same detector and at the same moment. Detector forward and
  backward hemispheres simply swap between the two charges.
* **The beam is almost free.** The FCC-ee ring is a storage ring with top-up
  injection. A target thin enough not to disturb the beam lifetime still gives
  luminosities comparable to the EIC's.

## 2. Kinematics: where it sits in the (x, Q²) plane

The incoming lepton (energy E) hits a nucleon at rest, so √s = √(M² + 2ME):

| stage | E [GeV] | √s [GeV] | Q²_max (y=0.95) [GeV²] | x_min at Q²=1 | ν_max [GeV] |
|---|---|---|---|---|---|
| Z | 45.6 | 9.3 | 81 | 0.012 | 43 |
| WW | 80 | 12.3 | 143 | 0.007 | 76 |
| ZH | 120 | 15.0 | 214 | 0.005 | 114 |
| tt̄ | 182.5 | 18.5 | 326 | 0.003 | 173 |
| *HERMES* | 27.6 | 7.3 | 49 | 0.020 | 26 |
| *COMPASS (μ)* | 160 | 17.4 | 285 | 0.0035 | 152 |
| *EIC 5×41* | 5×41 | 28.6 | 779 | 0.0013 | 415 |
| *EIC 18×275* | 18×275 | 141 | 18 800 | 5×10⁻⁵ | 10 000 |

Figure: [kinematic plane](../figures/kinematic_plane.pdf)

**The (x, Q²) coverage is a subset of the EIC's.** The Z stage sits between
HERMES and COMPASS, and the tt̄ stage roughly matches COMPASS. A beam–gas
target at FCC-ee therefore does not compete with the EIC on x or Q² reach. Its
case has to rest on luminosity, lepton charge, target choice and the ν range
(Sections 4–7).

## 3. The crux: the scattered lepton is very forward

The centre-of-mass system moves with rapidity 2.3 (Z) to 3.0 (tt̄) along the
lepton beam. As a result, DIS electrons stay close to the beam:

| stage | median θ_e | fraction above 150 mrad | median θ of the current jet | fraction above 150 mrad |
|---|---|---|---|---|
| Z | 34 mrad | 1 % | 127 mrad | 44 % |
| tt̄ | 8 mrad | 0 % | 73 mrad | 29 % |

Figure: [angles](../figures/angles_cumulative.pdf)
Figure: [acceptance Z](../figures/acceptance_Z.pdf)

The FCC-ee detector concepts (CLD, IDEA, ALLEGRO) start at about 150 mrad,
measured from a solenoid axis that sits 15 mrad off each beam. The LumiCal
covers 62–88 mrad around the outgoing beam. With these detectors:

| e⁻D DIS cross section (Q²>1, W²>4) per nucleon | Z | tt̄ |
|---|---|---|
| all | 145 nb | 257 nb |
| central detector (>150 mrad) | 1.5 nb (1 %) | 0.03 nb |
| + LumiCal | 12.4 nb (9 %) | 0.5 nb |
| + forward lepton tagger 10–150 mrad | 145 nb (100 %) | 87 nb (34 %) |

The existing detectors see only the high-y, high-Q² corner (shaded in the
acceptance figure). That corner is where the e⁺/e⁻ asymmetry is largest, so
the electroweak programme survives (Section 5). Inclusive or semi-inclusive
coverage at low Q² needs a **dedicated forward lepton tagger at 10–150 mrad**,
and the space for one is already taken by the final-focus quadrupoles
(L* = 2.2 m), the compensating solenoid and the LumiCal. This is the main
machine–detector-interface (MDI) question for the idea. A partial way out is
to place the gas cell upstream of the IP along one beam. That lowers the
minimum angle for that beam and raises it for the other.

## 4. Luminosity and what limits the gas density

L (per nucleon, per beam) = (I/e) · n_atoms · A. Two limits apply:

1. **Beam lifetime.** A particle is lost when it radiates more than the
   energy acceptance (bremsstrahlung, ∝ Z²) or scatters beyond the angular
   acceptance (Coulomb). We require the gas loss rate to stay below 10 % of
   the luminosity burn-off. This does *not* limit H or D (allowed up to
   ~5×10¹⁶ cm⁻²), but it does limit heavy gases (Xe ≤ 5×10¹³ cm⁻²).
2. **Pile-up.** Each beam–gas inelastic interaction is mostly
   quasi-real photoproduction (σ ≈ 13 µb per nucleon at the Z stage). We
   require fewer than μ interactions per bunch crossing, counting both
   beams. This is the binding limit. Because the interaction rate is also
   ∝ A·n, it caps the *per-nucleon luminosity at the same value for every
   gas*: about 1.4×10³³ cm⁻²s⁻¹ for μ = 10⁻³ and 1.4×10³⁴ for μ = 10⁻² at
   the Z stage. For comparison, the ee→Z→hadrons rate is 5.6×10⁴ Hz. At the
   baseline of 10¹⁴ D atoms/cm², the beam–gas inelastic rate is 4.4×10⁴ Hz,
   which corresponds to μ = 1.2×10⁻³.

Figure: [luminosity](../figures/lumi_vs_density_Z.pdf)

The bunch population is roughly the same at every stage, so the density
limit hardly changes between stages. The luminosity scales with the beam
current: relative to the Z stage it is ×1/10 at WW, ×1/50 at ZH and ×1/250 at
tt̄. **The Z run (4 years) dominates any beam–gas programme.** At the baseline
it delivers 19 fb⁻¹ per year per nucleon and per lepton charge. The EIC plans
about 10 fb⁻¹ per year and per energy setting.

Forward bremsstrahlung power is only a few watts, negligible next to the
beamstrahlung. Losses from the gas also happen at the IP, just as
radiative-Bhabha losses do, so the existing collimation and MDI design
already handles their topology.

## 5. Electron vs positron: the electroweak C₃q couplings

The unpolarised charge asymmetry
A = (σ_e⁻ − σ_e⁺)/(σ_e⁻ + σ_e⁺) ≈ (Y₋/Y₊) · κ_Z · x Σ e_q C₃q (q − q̄) / F₂
comes from γZ interference. It is directly proportional to the axial–axial
electron–quark couplings C₃q = −2 g_A^e g_A^q. On deuterium it measures
**2C₃u − C₃d**, which is known today only to ±0.38, from CERN μ±C in 1983.
The proposed JLab SoLID positron measurement aims at ±0.06.

Figure: [asymmetry](../figures/charge_asymmetry_Q2.pdf)
Figure: [C3q](../figures/C3q_sensitivity.pdf)

| D target, central + LumiCal | σ(2C₃u−C₃d), stat. | with 10⁻⁴ per-bin syst. | with 10⁻³ per-bin syst. |
|---|---|---|---|
| Z, 4 yr, 10¹⁴ cm⁻² (μ≈10⁻³) | 0.048 | 0.052 | 0.12 |
| Z, 4 yr, 10¹⁵ cm⁻² (μ≈10⁻²) | 0.015 | 0.022 | 0.07 |

The e⁺/e⁻ relative normalisation is left free in the fit. That costs little,
because the electroweak asymmetry grows like Q² while a normalisation offset
does not. Measuring both charges on the same target and at the same time is
what makes a per-bin systematic of 10⁻⁴ credible. Even so, charge-odd QED
radiative corrections (lepton–hadron box and interference terms) of
O(α/π) ~ 10⁻³ must be computed to about 10 %. **This is the standout physics
case.** Under the assumptions above it would improve 2C₃u−C₃d by about an
order of magnitude.

## 6. Electron vs positron on nuclei: Coulomb distortion

In heavy nuclei the lepton is accelerated (e⁻) or decelerated (e⁺) by the
nuclear Coulomb field. In the effective-momentum approximation this gives a
charge asymmetry of about −2V/E′. At x=0.3 and Q²=20 GeV² it ranges from
−3×10⁻⁴ (He) to −3×10⁻³ (Xe), the same size as the electroweak signal and of
opposite sign.

Figure: [coulomb](../figures/coulomb_vs_Z.pdf)

This cuts both ways. Electroweak measurements should use H and D. On the
other hand, a noble-gas scan (He, N, Ne, Ar, Kr, Xe) with both charges
directly measures the Coulomb corrections that limit JLab extractions of the
EMC effect and R = σ_L/σ_T in heavy nuclei. No other facility can do this
with both charges, identical acceptance and simultaneous running.

## 7. Elastic e±p and two-photon exchange: a null test, not a probe

Two-photon exchange (TPE) effects in e⁺p/e⁻p scale as (1 − ε). At these beam
energies the elastically scattered electron goes forward, so ε > 0.96
everywhere with usable statistics (Q² ≲ 18 GeV² at the Z stage, 100 events per
year above that). **The FCC-ee target cannot resolve the proton form-factor
discrepancy.** Instead, elastic e±p at ε → 1 gives a nearly TPE-free
calibration of the e⁺/e⁻ relative luminosity.

Figure: [elastic](../figures/elastic_epsilon.pdf)

## 8. Comparison with the EIC

| | FCC-ee gas target (Z stage) | EIC |
|---|---|---|
| √s per nucleon | 9.3 GeV (18.5 GeV at tt̄) | 29–141 GeV |
| x reach at Q²=1 | ≥ 0.012 | ≥ 5×10⁻⁵ |
| luminosity per nucleon | 1.4×10³³ (μ=10⁻³) to 1.4×10³⁴ (μ=10⁻²) per charge | up to 10³⁴ |
| lepton charge | **e⁻ and e⁺ simultaneously** | e⁻ only (e⁺ an upgrade option) |
| lepton polarisation | none for colliding bunches (only transverse self-polarisation of pilot bunches) | 70 % longitudinal |
| targets | any gas: H, D, ³He, ⁴He, N, Ne, Ar, Kr, Xe; polarised H/D/³He in a storage cell | p, d, ³He polarised; ions up to U |
| ν range in nuclei | 2–43 GeV (Z) to 9–173 GeV (tt̄) | 20–4000 GeV |
| detector | built for e⁺e⁻; DIS lepton at 10–150 mrad mostly lost | built for DIS, 4π plus far forward |
| cost | parasitic to the FCC-ee programme | dedicated facility |

Figure: [nu coverage](../figures/nu_coverage.pdf)

**Complementary topics, where the gas target adds something:**

* electroweak C₃q from the e⁺/e⁻ asymmetry (Section 5);
* Coulomb distortion with both lepton charges on a noble-gas scan (Section 6);
* hadronisation in nuclei: ν from 2 to 170 GeV covers the region where the
  prehadron formation length matches nuclear size. This bridges HERMES/CLAS12
  and the EIC, provided a forward hadron acceptance exists;
* transverse-target single-spin asymmetries (Sivers, Collins) with a polarised
  H/D storage cell. The luminosity would be about 5.7×10³² per beam at
  7×10¹³ cm⁻², about 30× HERMES, at higher √s. Double-spin asymmetries are not
  possible because the colliding beams are unpolarised;
* high-x EMC and SRC-type studies on light nuclei such as ³He and ⁴He, with
  both charges.

**Where the EIC is unambiguously better:** small x, saturation, high Q²,
polarised-lepton and double-spin physics, and full final-state acceptance.

## 9. Open issues (what this framework does not yet decide)

1. **MDI and impedance.** A storage cell inside a 1.3 A beam with millimetre
   bunches raises wakefields, heating and synchrotron-radiation masking
   issues. Space for a 10–150 mrad lepton tagger has to coexist with
   QC1/LumiCal.
2. **Impact on the e⁺e⁻ programme.** Pile-up at μ ~ 10⁻³ is small, but its
   effect on precision measurements (LumiCal Bhabha coincidences, Z
   line-shape backgrounds) must be shown to be negligible. Single-arm DIS
   electrons in the LumiCal amount to about 20 Hz per beam at the
   baseline, compared with O(10⁴) Hz of Bhabhas.
3. **Physics modelling.** Structure functions are ALLM97 plus an LO valence
   model, the EMC ratio is a fit, and R is held constant. Radiative
   corrections are not applied. A production study should use LHAPDF/nPDF
   sets and a Monte Carlo generator with γZ and QED corrections for e±, such
   as DJANGOH or HERACLES.
4. **Polarised-target operation** with 27 ns bunch spacing at the Z stage
   risks depolarisation from bunch-field resonances, as seen at HERMES.

## 10. What if the detector were a forward spectrometer, like LHCb?

LHCb is the natural template. It is already a fixed-target experiment at a
collider (SMOG and SMOG2), and its 10–300 mrad acceptance (pseudorapidity 2–5)
is close to where the boosted DIS final state goes. The framework models
**an LHCb-like arm along each outgoing beam**:
`acceptance.lhcb_like(theta_min)`, covering |θ_x| < 300 mrad and
|θ_y| < 250 mrad above θ_min. The model includes a 5 mrad dead cone where the
other beam's pipe crosses the arm at the 30 mrad crossing angle, and keeps the
central detector above 150 mrad. Each arm sees only the forward-scattered
leptons of its own beam, so one arm measures e⁻ and the other e⁺.

**Acceptance is recovered.** Accepted fraction of the e⁻D DIS cross section
(Q² > 1 GeV², W² > 4 GeV²):

| stage | central + LumiCal | arms, θ_min = 2 mrad | 5 mrad | 10 mrad | 20 mrad | current jet: central | current jet: arms (10 mrad) |
|---|---|---|---|---|---|---|---|
| Z | 9 % | 98 % | 98 % | 98 % | 98 % | 44 % | 99 % |
| WW | 2 % | 99 % | 99 % | 99 % | 45 % | 37 % | 96 % |
| ZH | 1 % | 100 % | 100 % | 79 % | 18 % | 33 % | 94 % |
| tt̄ | 0 % | 100 % | 100 % | 34 % | 7 % | 30 % | 90 % |

Figures: [accepted fraction vs θ_min](../figures/forward_theta_min.pdf),
[Z acceptance map](../figures/acceptance_Z_lhcb.pdf),
[tt̄ acceptance map](../figures/acceptance_tt_lhcb.pdf),
[Z yields](../figures/yields_Z_D_lhcb.pdf).

* At the Z stage the arms collect essentially the full Q² > 1 plane with an
  inner edge anywhere up to 20 mrad, because no electron with Q² > 1 and W > 2 GeV is
  scattered below about 22 mrad. LHCb's 10 mrad edge is therefore comfortably enough.
  The higher-energy stages need 5 mrad or less.
  - Yield at the Z stage (10¹⁴ D cm⁻²): about 3×10⁹ DIS events per year per charge.
  - A spectrometer with RICH particle identification sees 90–99 % of current
    jets, compared with 30–44 % in the central detector. This opens HERMES-style
    semi-inclusive DIS (SIDIS) with identified π/K/p and hadronisation in
    nuclei over ν = 2–170 GeV. That programme is not possible with the
    central detector alone.
* **The electroweak measurement barely changes.** σ(2C₃u−C₃d) goes from 0.048 to
  0.037 at 10¹⁴ D cm⁻², because the asymmetry grows like Q² and the high-Q²,
  high-y events already reach the central detector. The arms make the
  inclusive, SIDIS and nuclear programme possible; they are not what the
  C₃q measurement needs.

**The magnet cannot be LHCb's.** A dipole whose field the beams cross bends
45.6 GeV electrons, not 7 TeV protons:

| per beam, 4 Tm dipole | Z | WW | ZH | tt̄ | (LHC p, for scale) |
|---|---|---|---|---|---|
| beam deflection | 26 mrad | 15 mrad | 10 mrad | 6.6 mrad | 0.17 mrad |
| synchrotron radiation (1 T × 4 m) | 13.6 MW | 4.4 MW | 2.0 MW | 0.9 MW | ~0 |

The ring's synchrotron-radiation budget is 50 MW per beam in total. Both beams
must therefore stay in a **field-free channel**. Two ways to do that:

* a toroidal magnet, which has zero field on its axis (as in the ATLAS
  forward toroids or a muon-spectrometer geometry), with a magnetically
  shielded tube for the other beam's pipe at 30 mrad;
* no magnet for the lepton arm at all. The scattered lepton's charge is known
  from which arm it enters, so its kinematics need only tracking for the angle
  and an electromagnetic calorimeter for E′, as at HERA.

The cost of calorimetric E′ is resolution at low y. With δE′/E′ of about 2 %,
a cut at y > 0.1 keeps 80 % of the Z-stage cross section (27 % at tt̄). That
cut costs nothing for C₃q, which lives at high y. Hadron momenta for SIDIS
still need a field, from a toroid or a dipole with a shielded beam channel.

**Where it would go: a dedicated, non-colliding fixed-target IP.** The space
an LHCb-like spectrometer needs (about 20 m along each outgoing beam) is
occupied at a collider IP by the final-focus quadrupoles (L* ≈ 2.2 m). But
beam–gas luminosity does not depend on β*. An IP converted to fixed-target
use could therefore run relaxed optics, with large β* and quadrupoles moved
outside the spectrometers, and would have no e⁺e⁻ collisions. Consequences:

* the pile-up limit becomes the experiment's own. An LHCb-style triggerless
  readout makes μ ≈ 0.1 beam–gas interactions per crossing reasonable. That
  means 8.5×10¹⁵ D cm⁻², about 1.4×10³⁵ cm⁻²s⁻¹ per nucleon per beam at the
  Z stage, still a factor of 6 below the beam-lifetime limit (5.4×10¹⁶);
* the e⁺/e⁻ measurement then becomes systematics-limited. The statistical
  error is 0.004; with a 10⁻⁴ per-bin systematic it is 0.011; with 10⁻³ it is
  0.053. Free, smooth arm-to-arm efficiency differences (linear in ln θ and
  E′, fitted as nuisances) cost little, about 0.011 → 0.013, because they do
  not mimic the Q² growth of the signal. An *arbitrary* efficiency map,
  however, is fully degenerate with the physics. Inter-arm calibration
  therefore becomes the central experimental problem. Useful handles:
  - a low rate of deliberate e⁺e⁻ collisions at this IP, whose Bhabha events
    put an e⁻ in one arm and an e⁺ in the other at the same angle and energy;
  - elastic e±p at ε ≈ 1;
  - the low-Q² DIS region, where the asymmetry vanishes;
* the e⁺e⁻ programme loses that IP's luminosity, roughly a quarter of the
  4-IP total. The exact figure depends on beam–beam limits not modelled here.
  This is the real price of the option.

Figure: [C₃q sensitivity vs density](../figures/C3q_sensitivity_forward.pdf).

**Verdict.** At a dedicated IP, a two-arm forward spectrometer with LHCb's
acceptance turns the gas target from a niche electroweak measurement into a
full **fixed-target eA programme**:
* inclusive structure functions over the whole Q² > 1 plane;
* SIDIS with identified hadrons;
* hadronisation in nuclei across the formation-length region;
* both lepton charges on any gas, polarised H/D/³He included.

It would run at 10³⁴–10³⁵ cm⁻²s⁻¹ per nucleon, up to about 10× the EIC peak
luminosity, at √s ≈ 9 GeV. The design has to start from the electron-ring constraints LHCb
never faced: synchrotron radiation from any field on the beam line, the other
beam's pipe inside the acceptance, and the loss of one e⁺e⁻ IP.

## 11. Bottom line

A gas target at an FCC-ee IP gives about 10³³–10³⁴ cm⁻²s⁻¹ per nucleon *for
each lepton charge simultaneously*, during the Z run. Its strongest, unique
case is the **e⁺/e⁻ charge asymmetry**: σ(2C₃u−C₃d) ≈ 0.02–0.05, against
today's ±0.38. A second strong case is a **two-charge Coulomb-distortion and
nuclear programme on noble gases**. It does not compete with the EIC on (x, Q²)
reach or spin physics. With the existing FCC-ee detectors only about 9 % of
DIS events are seen. An LHCb-like two-arm forward spectrometer at a dedicated,
non-colliding IP recovers about 98 % of the DIS cross section and about 99 % of
the current jets at the Z stage, and allows about 10³⁵ cm⁻²s⁻¹ per nucleon. That
makes a full fixed-target eA programme possible (Section 10), provided the
beams cross it in a field-free channel and one e⁺e⁻ IP is given up.
