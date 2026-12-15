import numpy as np
import pytest

from leac import acceptance, beamgas, dis, elastic, facilities, fits, kinematics, structure, targets, yields
from leac.constants import M_NUCLEON

Z = facilities.FCCEE_STAGES["Z"]
S_Z = facilities.fixed_target_s(Z.energy)


# --- kinematics -----------------------------------------------------------------
def test_sqrt_s_fixed_target():
    assert np.sqrt(S_Z) == pytest.approx(9.30, abs=0.01)
    assert facilities.FCCEE_STAGES["tt"].sqrt_s() == pytest.approx(18.54, abs=0.01)
    assert facilities.EIC["EIC-18x275"].sqrt_s == pytest.approx(140.7, abs=0.2)


def test_fixed_target_roundtrip():
    x = np.array([0.05, 0.1, 0.5])
    q2 = np.array([2.0, 5.0, 30.0])
    ep, th = kinematics.fixed_target_lepton(x, q2, Z.energy)
    x2, q22 = kinematics.fixed_target_xq2(ep, th, Z.energy)
    assert np.allclose(x, x2) and np.allclose(q2, q22)
    assert np.allclose(ep, Z.energy * (1 - kinematics.y_from_xq2(x, q2, S_Z)), rtol=1e-6)


def test_q2_at_angle_consistent():
    x, theta = 0.2, 0.15
    q2 = kinematics.fixed_target_q2_at_angle(theta, Z.energy, x=x)
    _, th = kinematics.fixed_target_lepton(x, q2, Z.energy)
    assert th == pytest.approx(theta, rel=1e-9)


def test_collider_lepton_q2():
    e, h = 10.0, 100.0
    ep, th = kinematics.collider_lepton(0.01, 10.0, e, h)
    assert 2 * e * ep * (1 + np.cos(th)) == pytest.approx(10.0, rel=1e-9)


# --- beam-gas ---------------------------------------------------------------------
@pytest.mark.parametrize("sym,x0", [("H", 63.04), ("D", 125.97), ("He", 94.32), ("Ar", 19.55), ("Xe", 8.48)])
def test_radiation_length_matches_pdg(sym, x0):
    assert beamgas.radiation_length_g_cm2(targets.GASES[sym]) == pytest.approx(x0, rel=5e-3)


def test_luminosity_and_lifetime_scaling():
    H, D = targets.GASES["H"], targets.GASES["D"]
    assert beamgas.luminosity(Z, 1e14, D) == pytest.approx(2 * beamgas.luminosity(Z, 1e14, H))
    assert beamgas.luminosity(Z, 1e14, H) == pytest.approx(8.08e32, rel=1e-2)
    t1 = beamgas.gas_lifetime_s(Z, H, 1e14)
    assert beamgas.gas_lifetime_s(Z, H, 1e15) == pytest.approx(t1 / 10)
    nmax = beamgas.max_density_lifetime(Z, H, budget=0.1)
    assert beamgas.gas_lifetime_s(Z, H, nmax) == pytest.approx(10 * Z.lumi_lifetime_min * 60, rel=1e-9)


def test_pressure_areal_density():
    # 1e-6 mbar, 1 m flat column of atoms at 293 K: n = 2.47e10 /cm^3 -> 2.47e12 /cm^2
    assert targets.areal_density_from_pressure(1e-6, 100.0, profile="flat") == pytest.approx(2.47e12, rel=1e-2)


def test_photoproduction_magnitude():
    s = beamgas.photoproduction_cross_section_nb(Z.energy)
    assert 5e3 < s < 3e4      # ~ 10 microbarn per nucleon


# --- structure functions -------------------------------------------------------
def test_allm97_against_data():
    # NMC/BCDMS: F2p(x=0.1, Q2=10) ~ 0.39 ; HERA: F2p(1e-3, 10) ~ 1.0
    assert structure.f2_proton(0.1, 10.0) == pytest.approx(0.39, abs=0.03)
    assert structure.f2_proton(1e-3, 10.0) == pytest.approx(1.0, abs=0.15)


def test_emc_ratio():
    assert structure.emc_ratio(0.6, 56) == pytest.approx(0.88, abs=0.03)
    assert np.all(structure.emc_ratio(np.array([0.3, 0.6]), 2) == 1)


def test_valence_sum_rules():
    from scipy.integrate import quad
    u = quad(lambda x: structure.xqv(x)[0] / x, 0, 1)[0]
    d = quad(lambda x: structure.xqv(x)[1] / x, 0, 1)[0]
    assert u == pytest.approx(2.0, rel=1e-6) and d == pytest.approx(1.0, rel=1e-6)


def test_c3q_sm():
    cu, cd = structure.C3q_sm()
    assert 2 * cu - cd == pytest.approx(1.5)


# --- cross sections --------------------------------------------------------------
def test_charge_asymmetry_sign_and_scaling():
    s = facilities.fixed_target_s(182.5)
    a1 = dis.charge_asymmetry(0.3, 20.0, s, 1, 2)
    a2 = dis.charge_asymmetry(0.3, 80.0, s, 1, 2)
    assert a1 > 0 and a2 > a1          # sigma(e-) > sigma(e+), grows with Q2 and y
    assert dis.charge_asymmetry(0.3, 20.0, s, 1, 2, C3u=0.0, C3d=0.0) == pytest.approx(0.0, abs=1e-12)


def test_asymmetry_linear_in_c3q_deuteron_combination():
    s = facilities.fixed_target_s(182.5)
    du, dd = dis.asymmetry_derivatives(0.3, 60.0, s, 1, 2)
    assert du / dd == pytest.approx(-2.0, rel=1e-6)       # D measures 2C3u - C3d


def test_cross_section_photon_limit():
    # at low Q2 the e- and e+ cross sections coincide; compare to the textbook formula
    x, q2 = 0.1, 2.0
    sm = dis.d2sigma_dxdq2(x, q2, S_Z, 1, 1, -1)
    sp = dis.d2sigma_dxdq2(x, q2, S_Z, 1, 1, +1)
    assert sm == pytest.approx(sp, rel=1e-3)
    from leac.constants import ALPHA, HBARC2_NB
    y = q2 / (x * (S_Z - M_NUCLEON**2))
    f2 = structure.f2_proton(x, q2)
    approx = 2 * np.pi * ALPHA**2 / (x * q2**2) * (1 + (1 - y) ** 2) * f2 * HBARC2_NB
    assert sm == pytest.approx(approx, rel=0.1)


def test_coulomb_vanishes_for_hydrogen():
    assert dis.coulomb_charge_asymmetry(Z.energy, 0.3, 20.0, 1, 1) == pytest.approx(0.0, abs=1e-12)
    assert abs(dis.coulomb_charge_asymmetry(Z.energy, 0.3, 20.0, 79, 197)) > 1e-3


# --- elastic ---------------------------------------------------------------------
def test_form_factors_normalisation():
    assert elastic.gep(0.0) == pytest.approx(1.0)
    assert elastic.gmp(0.0) == pytest.approx(elastic.MU_P)
    # polarisation-transfer ratio mu GE/GM ~ 0.4 at Q2 = 5
    assert elastic.MU_P * elastic.gep(5.0) / elastic.gmp(5.0) == pytest.approx(0.4, abs=0.07)


def test_epsilon_forward():
    assert elastic.epsilon(45.6, 5.0) > 0.99
    assert elastic.theta_elastic(45.6, 10.0) == pytest.approx(0.074, abs=0.002)


# --- acceptance / yields / fits -----------------------------------------------------
def test_crossing_angle_smears_acceptance_edge():
    det = acceptance.DETECTORS["central"]
    f = det.accept(np.array([0.150]), np.array([10.0]))[0]
    assert 0.3 < f < 0.7
    assert det.accept(np.array([0.2]), np.array([10.0]))[0] == 1.0
    assert det.accept(np.array([0.1]), np.array([10.0]))[0] == 0.0
    assert acceptance.DETECTORS["central+lumical"].accept(np.array([0.075]), np.array([10.0]))[0] == 1.0


def test_yields_and_fisher():
    lum = yields.integrated_lumi_nb(1e33, 1.2e7)
    y = yields.binned_yields(Z.energy, 1, 2, lum, detector=acceptance.DETECTORS["ideal"])
    assert np.nansum(y.n_minus) > 1e7
    tot = dis.integrated_cross_section_nb(S_Z, 1, 2, -1)
    assert np.sum(y.sigma_minus) == pytest.approx(tot, rel=0.05)
    ds = fits.AsymDataset.from_yields(y)
    s_free = fits.sigma_2C3u_minus_C3d([ds], sys_floor=0.0)
    s_fixed = fits.sigma_2C3u_minus_C3d([ds], sys_floor=0.0, free_offset=False)
    assert 0 < s_fixed < s_free < np.inf


def test_fisher_matches_toy_experiments():
    D = targets.GASES["D"]
    lum = yields.integrated_lumi_nb(beamgas.luminosity(Z, 1e14, D), 4 * 1.2e7)
    y = yields.binned_yields(Z.energy, 1, 2, lum, detector=acceptance.DETECTORS["central+lumical"],
                             x_edges=yields.log_edges(1e-3, 1, 5), q2_edges=yields.log_edges(1, 1e3, 8))
    ds = fits.AsymDataset.from_yields(y)
    sig = fits.sigma_2C3u_minus_C3d([ds])
    s = ds.dA_du / 2.0                    # D: A = s (2C3u - C3d) + offset
    M = np.vstack([s, np.ones_like(s)]).T
    W = 1.0 / ds.sigma_stat**2
    rng = np.random.default_rng(7)
    est = []
    for _ in range(400):
        a = 1.5 * s + 1e-3 + rng.normal(0.0, ds.sigma_stat)
        est.append(np.linalg.solve(M.T @ (M * W[:, None]), M.T @ (W * a))[0])
    assert np.std(est) == pytest.approx(sig, rel=0.15)
    assert np.mean(est) == pytest.approx(1.5, abs=3 * sig / np.sqrt(400) + 1e-3)


# --- forward spectrometer / MDI -------------------------------------------------------
def test_lhcb_like_acceptance_shape():
    from leac import acceptance as acc
    det = acc.lhcb_like(0.010)
    th = np.array([0.005, 0.020, 0.030, 0.100, 0.290, 0.350])
    f = det.accept(th, np.full(th.shape, 10.0))
    assert f[0] == 0.0 and f[1] == 1.0 and f[3] == 1.0
    assert 0.9 < f[2] < 1.0                     # other beam's pipe at 30 mrad
    assert 0.0 < f[4] < 1.0 and f[5] < f[4]     # rectangular 300 x 250 mrad edge
    nohole = acc.lhcb_like(0.010, hole=False)
    assert nohole.accept(np.array([0.030]), np.array([10.0]))[0] == 1.0
    assert det.accept_direction(np.array([0.1]))[0] == 1.0


def test_forward_arms_recover_z_pole_dis():
    from leac import acceptance as acc
    s = facilities.fixed_target_s(Z.energy)
    det = acc.DETECTORS["lhcb+central"]
    tot = dis.integrated_cross_section_nb(s, 1, 2, -1)
    a = dis.integrated_cross_section_nb(s, 1, 2, -1, accept=lambda X, Q: det.accept_xq2(X, Q, Z.energy))
    assert a / tot > 0.95


def test_dipole_synchrotron_radiation():
    from leac import mdi
    assert mdi.deflection_rad(7000.0, 4.0) == pytest.approx(1.71e-4, rel=1e-2)   # LHCb on LHC protons
    assert mdi.deflection_rad(45.6, 4.0) == pytest.approx(0.0263, rel=1e-2)
    # U = C_gamma E^4 theta / (2 pi rho) for a bend of angle theta
    e, b, l = 45.6, 1.0, 4.0
    rho = e / (0.299792458 * b)
    assert mdi.sr_energy_loss_gev(e, b, l) == pytest.approx(8.846e-5 * e**4 * (l / rho) / (2 * np.pi * rho), rel=1e-9)
    assert mdi.sr_power_w(e, Z.current, b, l) > 1e7


def test_arm_tilt_nuisance_only_inflates():
    D = targets.GASES["D"]
    lum = yields.integrated_lumi_nb(beamgas.luminosity(Z, 1e14, D), 4 * 1.2e7)
    y = yields.binned_yields(Z.energy, 1, 2, lum, detector=acceptance.DETECTORS["lhcb+central"],
                             x_edges=yields.log_edges(1e-3, 1, 5), q2_edges=yields.log_edges(1, 1e3, 8))
    ds = fits.AsymDataset.from_yields(y, e_beam=Z.energy)
    s0 = fits.sigma_2C3u_minus_C3d([ds])
    s1 = fits.sigma_2C3u_minus_C3d([ds], arm_tilt=True)
    s2 = fits.sigma_2C3u_minus_C3d([ds], arm_tilt=True, tilt_prior=1e-4)
    assert s0 <= s2 <= s1 and np.isfinite(s1)
