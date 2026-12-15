#!/usr/bin/env python3
"""Run the LEAC physics studies: figures (one Tufte-style PDF per panel) and summary tables.

    python scripts/run_studies.py            # everything
    python scripts/run_studies.py plane lumi # selected studies

Outputs: figures/*.pdf and results/summary.md (+ results/*.json).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from leac import acceptance, beamgas, dis, elastic, facilities, fits, kinematics, mdi, targets, yields  # noqa: E402
from leac.constants import M_NUCLEON  # noqa: E402
from leac import plotting as P  # noqa: E402

FIG = ROOT / "figures"
RES = ROOT / "results"
STAGES = facilities.FCCEE_STAGES
T_YEAR = facilities.SECONDS_PER_YEAR

# Baseline gas-target assumptions (see docs/physics_case.md)
BASE_GAS = "D"
BASE_DENSITY = 1e14          # atoms/cm^2  (HERMES-like; pile-up mu ~ 1e-3 per crossing)
HIGH_DENSITY = 1e15          # atoms/cm^2  (unpolarised cell / cluster jet)
MU_BUDGETS = (1e-3, 1e-2)    # beam-gas interactions per bunch crossing
LIFETIME_BUDGET = 0.1        # gas loss rate / burn-off rate
DETECTOR = "central+lumical"

SUMMARY: list[str] = []
DATA: dict = {}


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def sci(v, d=1):
    if v == 0 or not np.isfinite(v):
        return str(v)
    e = int(np.floor(np.log10(abs(v))))
    return f"{v / 10**e:.{d}f}e{e}"


# =============================================================================
# 1. Kinematic reach in the (x, Q2) plane
# =============================================================================
def study_plane():
    log("kinematic plane")
    F = facilities.all_facilities()
    show = [  # key, colour, lw, label position ("hi": at x=1, "lo": at Q2=1)
        ("JLab12", P.MUTED, 0.8, "lo"), ("HERMES", P.MUTED, 0.8, "lo"), ("COMPASS", P.MUTED, 0.8, "lo"),
        ("HERA", P.MUTED, 0.8, "lo"),
        ("FCCee-Z", P.ACCENT, 1.6, "hi"), ("FCCee-WW", P.ACCENT, 0.7, None), ("FCCee-ZH", P.ACCENT, 0.7, None),
        ("FCCee-tt", P.ACCENT, 1.6, "hi"),
        ("EIC-5x41", P.SECOND, 1.2, "hi"), ("EIC-18x275", P.SECOND, 1.2, "hi"),
    ]
    fig, ax = P.figure(4.6, 3.6)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e-5, 1.0); ax.set_ylim(1.0, 1e5)
    x = np.geomspace(1e-5, 1.0, 400)
    along = {"JLab12": 0.12, "HERMES": 0.035, "COMPASS": 4.5e-3, "HERA": 2e-5}
    for key, col, lw, pos in show:
        f = F[key]
        q2 = kinematics.boundary_y(f.s, 0.95, x)
        m = q2 >= 1.0
        ax.plot(x[m], q2[m], color=col, lw=lw, solid_capstyle="butt")
        name = f.label.replace("FCC-ee ", "")
        if pos == "hi":
            P.label_end(ax, 1.0, q2[-1], name, color=col)
        elif pos == "lo":
            P.label_on_line(ax, x[m][0], 1.0, 1.0, q2[-1], along[key], name, color=col, size=7,
                            above=key != "HERMES")
    # W = 2 GeV
    q2w = np.geomspace(1.0, 1e5, 200)
    xw = kinematics.x_at_w2(4.0, q2w)
    ax.plot(xw, q2w, color=P.MUTED, lw=0.6, ls=(0, (3, 2)))
    ax.text(0.75, 1.3, r"$W=2$ GeV", fontsize=6.5, color=P.MUTED, ha="right", rotation=90)
    ax.text(2e-5, 3e3, r"lines: kinematic limit $y=0.95$", fontsize=7, color=P.MUTED)
    ax.text(2e-5, 1.2e3, r"FCC-ee fixed target: $Z$, $WW$, $ZH$, $t\bar t$ (red)", fontsize=7, color=P.ACCENT)
    ax.text(2e-5, 5e2, "EIC (blue), past experiments (grey)", fontsize=7, color=P.MUTED)
    P.log_ticks(ax, "x", [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1])
    P.log_ticks(ax, "y", [1, 10, 100, 1e3, 1e4, 1e5])
    ax.set_xlabel(r"Bjorken $x$"); ax.set_ylabel(r"$Q^2$ [GeV$^2$]")
    P.range_frame(ax, (1e-5, 1), (1, 1e5))
    P.save(fig, FIG / "kinematic_plane")

    rows = []
    for key in ["FCCee-Z", "FCCee-WW", "FCCee-ZH", "FCCee-tt", "HERMES", "COMPASS", "JLab12",
                "EIC-5x41", "EIC-10x100", "EIC-18x275", "HERA"]:
        f = F[key]
        q2max = 0.95 * (f.s - M_NUCLEON**2)
        xmin = 1.0 / q2max
        wmax = np.sqrt(M_NUCLEON**2 + 0.95 * (f.s - M_NUCLEON**2))
        rows.append([f.label.replace("$", "").replace("\\bar t", "t-bar").replace("\\times", "x"),
                     f"{f.lepton_energy:g}" + ("" if f.fixed_target else f" x {f.hadron_energy:g}"),
                     f"{f.sqrt_s:.1f}", f"{q2max:.0f}", sci(xmin), f"{wmax:.1f}", f"{0.95 * f.nu_max:.0f}",
                     "yes (simultaneous)" if f.kind == "fccee" else ("yes" if f.positrons else "no")])
    SUMMARY.append("## 1. Kinematic reach\n\n" + md_table(
        ["facility", "E [GeV]", "sqrt(s) [GeV]", "Q2max (x=1,y=.95)", "x_min (Q2=1)", "W_max [GeV]",
         "nu_max [GeV]", "lepton charge both?"], rows))


# =============================================================================
# 2. Scattered-lepton angle and detector acceptance (Z stage)
# =============================================================================
def _acceptance_map(stage_key, det_key, shade_label, fname):
    st = STAGES[stage_key]
    s = facilities.fixed_target_s(st.energy)
    fig, ax = P.figure(4.4, 3.4)
    x = np.geomspace(1e-3, 1, 300)
    qmax = kinematics.boundary_y(s, 0.95, x)
    q2w = kinematics.x_at_w2
    # accepted region (>= 50 % of azimuth), shaded very lightly
    lx = np.linspace(-3, 0, 220); lq = np.linspace(0, np.log10(qmax[-1] * 1.05), 200)
    X, Q = np.meshgrid(10**lx, 10**lq, indexing="ij")
    det = acceptance.DETECTORS[det_key]
    acc = det.accept_xq2(X, Q, st.energy)
    Y = Q / (X * (s - M_NUCLEON**2))
    W2 = M_NUCLEON**2 + Q * (1 - X) / X
    acc = np.where((Y <= 0.95) & (W2 >= 4.0), acc, np.nan)
    ax.contourf(X, Q, acc, levels=[0.5, 1.01], colors=["#f2dede"])
    ax.plot(x, qmax, color=P.INK, lw=1.0)
    P.label_end(ax, 1.0, qmax[-1], r"$y=0.95$", color=P.INK, size=7)
    qq = np.geomspace(1, qmax[-1], 200)
    ax.plot(q2w(4.0, qq), qq, color=P.MUTED, lw=0.7, ls=(0, (3, 2)))
    for th, lab, col in [(0.010, "10", P.MUTED), (0.030, "30", P.MUTED), (0.062, "62", P.SECOND),
                         (0.088, "88", P.SECOND), (0.150, "150", P.ACCENT), (0.3, "300", P.MUTED),
                         (1.0, "1000", P.MUTED)]:
        q = kinematics.fixed_target_q2_at_angle(th, st.energy, x=x)
        m = (q <= qmax) & (q >= 1)
        if m.sum() < 2:
            continue
        ax.plot(x[m], q[m], color=col, lw=0.7)
        if q[m][-1] < 0.8 * qmax[-1]:          # skip labels that would collide with the y=0.95 label
            P.label_end(ax, x[m][-1], q[m][-1], lab, color=col, size=7, dx=3)
    ax.text(1.2e-3, qmax[-1] * 0.6, rf"{st.label}, $E_e={st.energy:g}$ GeV", fontsize=8)
    ax.text(1.2e-3, qmax[-1] * 0.33, r"contours: lepton angle $\theta_e$ [mrad]", fontsize=7, color=P.MUTED)
    ax.text(1.2e-3, qmax[-1] * 0.19, "shaded: " + shade_label, fontsize=7, color=P.ACCENT)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e-3, 1); ax.set_ylim(1, qmax[-1] * 1.05)
    P.log_ticks(ax, "x", [1e-3, 1e-2, 1e-1, 1])
    P.log_ticks(ax, "y", [1, 10, 100] + ([1000] if qmax[-1] > 1000 else []))
    ax.set_xlabel(r"Bjorken $x$"); ax.set_ylabel(r"$Q^2$ [GeV$^2$]")
    P.range_frame(ax, (1e-3, 1), (1, 10 ** np.floor(np.log10(qmax[-1]))))
    P.save(fig, FIG / fname)


def study_acceptance():
    log("acceptance map")
    for stage_key in ("Z", "tt"):
        _acceptance_map(stage_key, DETECTOR, "central detector + LumiCal", f"acceptance_{stage_key}")

    # acceptance-integrated cross sections per detector model
    rows = []
    for stage_key, st in STAGES.items():
        s = facilities.fixed_target_s(st.energy)
        tot = dis.integrated_cross_section_nb(s, 1, 2, -1)
        r = [st.label.replace("$", "").replace("\\bar t", "t-bar"), f"{tot:.1f}"]
        for dk in ["central", "central+lumical", "forward"]:
            det = acceptance.DETECTORS[dk]
            acc = dis.integrated_cross_section_nb(s, 1, 2, -1, accept=lambda X, Q: det.accept_xq2(X, Q, st.energy))
            r.append(f"{acc:.1f} ({100 * acc / tot:.0f}%)")
        rows.append(r)
    SUMMARY.append("## 2. DIS cross section (e-D, per nucleon, Q2>1, W2>4, 0.01<y<0.95) in nb by detector\n\n"
                   + md_table(["stage", "all", "central >150 mrad", "+LumiCal 62-88 mrad",
                               "+forward tagger >10 mrad"], rows))


# =============================================================================
# 2b. Where do the scattered lepton and the current jet go?
# =============================================================================
def study_angles():
    log("angular distributions")
    fig, ax = P.figure(4.3, 3.2)
    rows = []
    for sk, col, lw in [("Z", P.ACCENT, 1.4), ("tt", P.INK, 1.0)]:
        st = STAGES[sk]
        s = facilities.fixed_target_s(st.energy)
        lx = np.linspace(np.log(1e-4), 0, 400)
        lq = np.linspace(0, np.log(s), 400)
        X, Q = np.meshgrid(np.exp(lx), np.exp(lq), indexing="ij")
        Y = Q / (X * (s - M_NUCLEON**2))
        W2 = M_NUCLEON**2 + Q * (1 - X) / X
        m = (Y > 0.01) & (Y < 0.95) & (W2 > 4) & (X < 1)
        w = np.where(m, dis.d2sigma_dxdq2(X, Q, s, 1, 2, -1) * X * Q, 0.0)
        _, the = kinematics.fixed_target_lepton(X, Q, st.energy)
        thq = kinematics.fixed_target_current_jet_angle(X, Q, st.energy)
        for th, ls, what in [(the, "-", "lepton"), (thq, (0, (3, 2)), "current jet")]:
            sel = m & np.isfinite(th)
            order = np.argsort(th[sel])
            c = np.cumsum(w[sel][order])
            c /= c[-1]
            tt = th[sel][order] * 1e3
            ax.plot(tt, c, color=col, lw=lw if what == "lepton" else 0.8, ls=ls)
            qlab = {("Z", "lepton"): 0.5, ("tt", "lepton"): 0.5, ("Z", "current jet"): 0.25,
                    ("tt", "current jet"): 0.75}[(sk, what)]
            k = np.searchsorted(c, qlab)
            name = st.label.replace("FCC-ee ", "")
            P.label_end(ax, tt[k], c[k], f"{name} {what}", color=col, size=7,
                        dx=-5 if what == "lepton" else 5, ha="right" if what == "lepton" else "left")
            rows.append([st.label.replace("$", "").replace("\\bar t", "t-bar"), what,
                         f"{np.interp(0.5, c, tt):.0f}", f"{100 * (1 - np.interp(150, tt, c)):.1f}"])
    for v in (62, 88, 150):
        ax.plot([v, v], [1.02, 1.07], color=P.SECOND, lw=0.8, clip_on=False)
        ax.text(v, 1.08, f"{v}", fontsize=6.5, color=P.SECOND, ha="center", va="bottom")
    ax.text(50, 1.08, "LumiCal and central-detector edges [mrad]:", fontsize=6.5, color=P.SECOND,
            va="bottom", ha="right")
    ax.set_xscale("log")
    ax.set_xlim(1, 1000); ax.set_ylim(0, 1.0)
    P.log_ticks(ax, "x", [1, 10, 100, 1000])
    ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel("polar angle w.r.t. the lepton beam [mrad]")
    ax.set_ylabel("fraction of DIS cross section below angle")
    ax.text(1.2, 0.92, r"$e^-$D, $Q^2>1$, $W^2>4$ GeV$^2$, $0.01<y<0.95$", fontsize=7, color=P.MUTED)
    P.range_frame(ax, (1, 1000), (0, 1))
    P.save(fig, FIG / "angles_cumulative")
    SUMMARY.append("## 2b. Polar angles of the DIS final state (cross-section weighted)\n\n" + md_table(
        ["stage", "object", "median angle [mrad]", "% above 150 mrad"], rows))


# =============================================================================
# 3. Luminosity vs gas density with machine limits
# =============================================================================
def study_lumi():
    log("luminosity vs density")
    st = STAGES["Z"]
    sig_gp = beamgas.photoproduction_cross_section_nb(st.energy)
    sig_dis = dis.integrated_cross_section_nb(facilities.fixed_target_s(st.energy), 1, 2, -1)
    sig_inel = sig_gp + sig_dis
    fig, ax = P.figure(4.4, 3.4)
    n = np.geomspace(1e11, 1e18, 300)
    gases = ["H", "D", "He", "Ar", "Xe"]
    for g in gases:
        G = targets.GASES[g]
        nlt = beamgas.max_density_lifetime(st, G, LIFETIME_BUDGET)
        npu = beamgas.max_density_pileup(st, G, sig_inel, MU_BUDGETS[1])
        L = beamgas.luminosity(st, n, G)
        m1 = n <= min(npu, nlt)
        m2 = (n >= npu) & (n <= nlt)
        col = P.ACCENT if g == "D" else P.INK
        ax.plot(n[m1], L[m1], color=col, lw=1.0)
        if m2.any():
            ax.plot(n[m2], L[m2], color=col, lw=0.6, ls=(0, (1, 2)))
        ax.plot([nlt], [beamgas.luminosity(st, nlt, G)], "o", ms=3, color=col)
        off = {"He": dict(dx=-5, ha="right"), "D": dict(dx=4), "H": dict(dx=4, dy=-3), "Ar": dict(dx=4),
               "Xe": dict(dx=4)}[g]
        P.label_end(ax, nlt, beamgas.luminosity(st, nlt, G), g, color=col, size=8, **off)
    for v, lab in [(1e34, "EIC peak ($ep$)"), (5e31, "HERMES (H, D)")]:
        ax.plot([4e17, 1e18], [v, v], color=P.SECOND, lw=1.0)
        P.label_end(ax, 4e17, v, lab, color=P.SECOND, size=7, dx=-3, ha="right")
    for key, yv in [("leak", 3e36), ("smog2", 3e36), ("polcell", 3e36), ("cell", 3e36)]:
        tc = targets.TARGET_CONCEPTS[key]
        ax.plot([tc.areal_density] * 2, [1.5e36, 2.4e36], color=P.MUTED, lw=0.6)
        ax.text(tc.areal_density, 3e36, {"leak": "leak", "smog2": "SMOG2", "polcell": "pol. cell",
                                         "cell": "cell/jet"}[key], fontsize=6.5, color=P.MUTED,
                ha="center", va="bottom", rotation=90)
    ax.text(1.5e15, 3e29, "solid: pile-up $<1\\%$ per crossing\ndotted: to beam-lifetime limit (dot)",
            fontsize=6.5, color=P.MUTED)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e11, 1e18); ax.set_ylim(1e29, 1e37)
    P.log_ticks(ax, "x", [1e11, 1e13, 1e15, 1e17])
    P.log_ticks(ax, "y", [1e29, 1e31, 1e33, 1e35])
    ax.set_xlabel(r"gas areal density [atoms cm$^{-2}$]")
    ax.set_ylabel(r"$\mathcal{L}$ per nucleon, per beam [cm$^{-2}$s$^{-1}$]")
    ax.text(1.2e11, 3.5e35, "FCC-ee $Z$ (1.29 A)", fontsize=8)
    P.range_frame(ax, (1e11, 1e18), (1e29, 1e35))
    P.save(fig, FIG / "lumi_vs_density_Z")

    rows = []
    for sk, stg in STAGES.items():
        sg = beamgas.photoproduction_cross_section_nb(stg.energy) + dis.integrated_cross_section_nb(
            facilities.fixed_target_s(stg.energy), 1, 2, -1)
        for g in ["H", "D", "He3", "Ar", "Xe"]:
            G = targets.GASES[g]
            nlt = beamgas.max_density_lifetime(stg, G, LIFETIME_BUDGET)
            np3 = beamgas.max_density_pileup(stg, G, sg, MU_BUDGETS[0])
            np2 = beamgas.max_density_pileup(stg, G, sg, MU_BUDGETS[1])
            nuse = min(np2, nlt)
            rows.append([stg.label.replace("$", "").replace("\\bar t", "t-bar"), g, sci(nlt), sci(np3), sci(np2),
                         sci(beamgas.luminosity(stg, min(np3, nlt), G)), sci(beamgas.luminosity(stg, nuse, G)),
                         f"{beamgas.brems_power_w(stg, G, nuse):.2g}"])
    SUMMARY.append(
        "## 3. Machine limits on the gas density (atoms/cm^2) and resulting luminosity per nucleon, per beam\n\n"
        f"Lifetime limit: gas losses <= {LIFETIME_BUDGET:g} x burn-off rate (energy acceptance + 0.3 mrad angular "
        "acceptance). Pile-up limit: beam-gas inelastic interactions (photoproduction + DIS, both beams) per "
        "bunch crossing <= mu.\n\n" + md_table(
            ["stage", "gas", "n_max lifetime", "n_max mu=1e-3", "n_max mu=1e-2", "L (mu=1e-3)",
             "L (mu=1e-2)", "brems power [W]"], rows))
    DATA["sigma_inel_Z_nb"] = sig_inel


# =============================================================================
# 4. Yields in the (x, Q2) plane
# =============================================================================
def _stage_lumi_nb(stage, gas, density, years=1.0):
    L = beamgas.luminosity(stage, density, targets.GASES[gas])
    return yields.integrated_lumi_nb(L, T_YEAR * years)


def _yield_map(y, title, path, xlim, qlim):
    fig, ax = P.figure(4.6, 3.6)
    n = y.n_minus
    for i in range(len(y.x_edges) - 1):
        for j in range(len(y.q2_edges) - 1):
            v = n[i, j]
            if v < 1:
                continue
            lg = np.log10(v)
            grey = 1.0 - 0.06 * min(lg, 10)
            ax.add_patch(__import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
                (y.x_edges[i], y.q2_edges[j]), y.x_edges[i + 1] - y.x_edges[i], y.q2_edges[j + 1] - y.q2_edges[j],
                facecolor=(grey, grey, grey), edgecolor="white", lw=0.6))
            ax.text(np.sqrt(y.x_edges[i] * y.x_edges[i + 1]), np.sqrt(y.q2_edges[j] * y.q2_edges[j + 1]),
                    f"{lg:.0f}", ha="center", va="center", fontsize=5.5,
                    color="white" if grey < 0.55 else P.INK)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(*xlim); ax.set_ylim(*qlim)
    P.log_ticks(ax, "x", [v for v in [1e-3, 1e-2, 1e-1, 1] if xlim[0] <= v <= xlim[1]])
    P.log_ticks(ax, "y", [v for v in [1, 10, 100, 1000] if qlim[0] <= v <= qlim[1]])
    ax.set_xlabel(r"Bjorken $x$"); ax.set_ylabel(r"$Q^2$ [GeV$^2$]")
    ax.text(xlim[0] * 1.15, qlim[1] / 1.6, title, fontsize=7.5, va="top")
    P.range_frame(ax, xlim, (qlim[0], 10 ** np.floor(np.log10(qlim[1]))))
    P.save(fig, path)


def study_yields():
    log("yield maps")
    edges_x = yields.log_edges(1e-3, 1.0, 5)
    edges_q = yields.log_edges(1.0, 1e3, 5)
    rows = []
    for sk in ["Z", "tt"]:
        st = STAGES[sk]
        lum = _stage_lumi_nb(st, BASE_GAS, BASE_DENSITY)
        for dk in ["central+lumical", "ideal"]:
            y = yields.binned_yields(st.energy, 1, 2, lum, detector=acceptance.DETECTORS[dk],
                                     x_edges=edges_x, q2_edges=edges_q)
            qmax = 0.95 * (facilities.fixed_target_s(st.energy) - M_NUCLEON**2)
            title = (f"{st.label}, e$^-$D, {sci(BASE_DENSITY, 0)} cm$^{{-2}}$, 1 yr\n"
                     f"{acceptance.DETECTORS[dk].label}\n"
                     r"numbers: $\log_{10}$ events per bin")
            _yield_map(y, title, FIG / f"yields_{sk}_D_{dk.replace('+', '_')}", (1e-3, 1.0),
                       (1.0, 10 ** np.ceil(np.log10(qmax))))
            rows.append([st.label.replace("$", "").replace("\\bar t", "t-bar"), dk, sci(lum * 1e-6, 2),
                         sci(np.sum(y.n_minus)), sci(np.sum(y.n_minus[:, edges_q[:-1] >= 10 - 1e-9])),
                         sci(np.sum(y.n_minus[np.ix_(edges_x[:-1] >= 0.3 - 1e-9, edges_q[:-1] >= 10 - 1e-9)]))])
    # EIC comparison: 10 fb^-1 at 5x41 and 18x275 (ideal acceptance, per nucleon)
    SUMMARY.append(
        f"## 4. e-D event yields per year ({sci(BASE_DENSITY, 0)} D atoms/cm^2, e- beam only; e+ beam doubles)\n\n"
        + md_table(["stage", "detector", "int. lumi / nucleon [fb^-1]", "N (Q2>1)", "N (Q2>10)",
                    "N (x>0.3, Q2>10)"], rows)
        + "\n\nFor reference the EIC plans ~10 fb^-1 per year and beam-energy configuration.")


# =============================================================================
# 5. Lepton-charge asymmetry and the C3q couplings
# =============================================================================
def _asym_dataset(stage, gas, density, years, detector=DETECTOR):
    G = targets.GASES[gas]
    lum = _stage_lumi_nb(stage, gas, density, years)
    y = yields.binned_yields(stage.energy, G.Z, G.A, lum, detector=acceptance.DETECTORS[detector],
                             x_edges=yields.log_edges(1e-3, 1.0, 5), q2_edges=yields.log_edges(1.0, 1e3, 8))
    return y


def study_asymmetry():
    log("charge asymmetry vs Q2")
    fig, ax = P.figure(4.4, 3.3)
    ys = {}
    for sk, col, mk in [("Z", P.ACCENT, "o"), ("tt", P.INK, "s")]:
        st = STAGES[sk]
        y = _asym_dataset(st, "D", BASE_DENSITY, st.years)
        ys[sk] = y
        sm = y.sigma_minus.sum(axis=0); sp = y.sigma_plus.sum(axis=0)
        nm = y.n_minus.sum(axis=0); npl = y.n_plus.sum(axis=0)
        ok = (nm + npl) > 100
        A = (sm - sp) / np.where(sm + sp > 0, sm + sp, 1)
        err = 1.0 / np.sqrt(np.where(ok, nm + npl, 1))
        qc = y.q2_centers
        ax.errorbar(qc[ok], A[ok], yerr=err[ok], fmt=mk, ms=3, color=col, lw=0.8, capsize=0, mfc="white" if sk == "tt" else col)
        idx = np.where(ok & (A < 0.03))[0][-1]
        if sk == "Z":
            P.label_end(ax, qc[idx], A[idx], f"{st.label}, {st.years:g} yr", color=col, size=7.5, dx=-6, ha="right")
        else:
            P.label_end(ax, qc[idx], A[idx] - err[idx], f"{st.label}, {st.years:g} yr", color=col, size=7.5,
                        dx=4, dy=-2, va="top")
    # Coulomb distortion for a heavy target (Xe), Z stage, illustrative at x=0.3, y ~ 0.5
    q2c = np.geomspace(2, 80, 60)
    s = facilities.fixed_target_s(STAGES["Z"].energy)
    xc = q2c / (0.5 * (s - M_NUCLEON**2))
    ok = xc < 0.9
    ac = dis.coulomb_charge_asymmetry(STAGES["Z"].energy, xc[ok], q2c[ok], 54, 131)
    vis = ac > -0.006
    ax.plot(q2c[ok][vis], ac[vis], color=P.SECOND, lw=0.8, ls=(0, (3, 2)))
    k = np.argmin(np.abs(q2c[ok] - 6))
    P.label_end(ax, q2c[ok][k], ac[k], "Coulomb distortion if Xe\n($Z$ stage, $y=0.5$)", color=P.SECOND,
                size=7, dx=-4, dy=-4, ha="right", va="top")
    ax.axhline(0, color=P.LIGHT, lw=0.6, zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(1, 400); ax.set_ylim(-0.006, 0.03)
    P.log_ticks(ax, "x", [1, 10, 100])
    ax.set_yticks([0, 0.01, 0.02, 0.03])
    ax.set_xlabel(r"$Q^2$ [GeV$^2$]")
    ax.set_ylabel(r"$A = (\sigma_{e^-}-\sigma_{e^+})/(\sigma_{e^-}+\sigma_{e^+})$")
    ax.text(1.2, 0.027, r"$e^\pm$D, $10^{14}$ cm$^{-2}$, central + LumiCal; stat. errors", fontsize=7, color=P.MUTED)
    P.range_frame(ax, (1, 400), (-0.006, 0.03))
    P.save(fig, FIG / "charge_asymmetry_Q2")

    log("C3q sensitivity")
    floors = np.geomspace(1e-5, 3e-3, 30)
    cases = {
        "Z 4 yr, 1e14": (STAGES["Z"], 1e14, 4),
        "Z 4 yr, 1e15": (STAGES["Z"], 1e15, 4),
        "tt 5 yr, 1e14": (STAGES["tt"], 1e14, 5),
    }
    curves = {}
    for name, (st, dens, yrs) in cases.items():
        y = _asym_dataset(st, "D", dens, yrs)
        ds = fits.AsymDataset.from_yields(y)
        curves[name] = [fits.sigma_2C3u_minus_C3d([ds], sys_floor=f) for f in floors]
        curves[name + " fixed"] = fits.sigma_2C3u_minus_C3d([ds], sys_floor=0.0, free_offset=False)
    # all stages combined
    dsets = [fits.AsymDataset.from_yields(_asym_dataset(st, "D", 1e14, st.years), name=k) for k, st in STAGES.items()]
    curves["all stages, 1e14"] = [fits.sigma_2C3u_minus_C3d(dsets, sys_floor=f) for f in floors]

    fig, ax = P.figure(4.4, 3.3)
    styles = {"Z 4 yr, 1e14": (P.ACCENT, 1.0, "-"), "Z 4 yr, 1e15": (P.ACCENT, 0.7, (0, (3, 2))),
              "tt 5 yr, 1e14": (P.INK, 1.0, "-"), "all stages, 1e14": (P.INK, 0.7, (0, (1, 1.5)))}
    lab = {"Z 4 yr, 1e14": r"$Z$, 4 yr, $10^{14}$", "Z 4 yr, 1e15": r"$Z$, 4 yr, $10^{15}$",
           "tt 5 yr, 1e14": r"$t\bar t$, 5 yr, $10^{14}$", "all stages, 1e14": r"all stages, $10^{14}$"}
    dys = {"Z 4 yr, 1e14": 3, "Z 4 yr, 1e15": 1, "tt 5 yr, 1e14": 0, "all stages, 1e14": -5}
    for name, (col, lw, ls) in styles.items():
        ax.plot(floors, curves[name], color=col, lw=lw, ls=ls)
        P.label_end(ax, floors[-1], curves[name][-1], lab[name], color=col, size=7, dy=dys[name])
    for v, txt in [(0.38, r"CERN $\mu^\pm$C (1983)"), (0.06, "JLab SoLID $e^+$ goal")]:
        ax.axhline(v, color=P.SECOND, lw=0.6, ls=(0, (4, 2)))
        above = "SoLID" in txt
        ax.text(1.1e-5, v * 1.08 if above else v / 1.08, txt, fontsize=7, color=P.SECOND,
                va="bottom" if above else "top")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e-5, 3e-3); ax.set_ylim(1e-2, 1.0)
    P.log_ticks(ax, "x", [1e-5, 1e-4, 1e-3])
    P.log_ticks(ax, "y", [0.01, 0.1, 1])
    ax.set_xlabel("uncorrelated systematic per bin on $A$")
    ax.set_ylabel(r"$\sigma(2C_{3u}-C_{3d})$")
    ax.text(1.1e-5, 0.7, "e$^\\pm$D, free $e^+/e^-$ normalisation offset", fontsize=7, color=P.MUTED)
    P.range_frame(ax, (1e-5, 3e-3), (0.01, 1))
    P.save(fig, FIG / "C3q_sensitivity")

    rows = []
    for name in cases:
        c = np.interp(np.log([1e-4, 1e-3]), np.log(floors), curves[name])
        rows.append([name, f"{curves[name + ' fixed']:.3f}", f"{curves[name][0]:.3f}", f"{c[0]:.3f}", f"{c[1]:.3f}"])
    c = np.interp(np.log([1e-4, 1e-3]), np.log(floors), curves["all stages, 1e14"])
    rows.append(["all stages, 1e14", "-", f"{curves['all stages, 1e14'][0]:.3f}", f"{c[0]:.3f}", f"{c[1]:.3f}"])
    SUMMARY.append(
        "## 5. Projected precision on 2C3u - C3d (SM tree 1.5; CERN mu+-C: 1.57 +- 0.38)\n\n"
        + md_table(["case (D target, atoms/cm^2)", "stat only, offset known", "stat, free offset",
                    "syst 1e-4/bin, free offset", "syst 1e-3/bin, free offset"], rows))
    DATA["C3q_curves"] = {k: (list(map(float, v)) if isinstance(v, list) else float(v)) for k, v in curves.items()}
    DATA["C3q_floors"] = list(map(float, floors))


def study_coulomb():
    log("Coulomb distortion vs nucleus")
    st = STAGES["Z"]
    s = facilities.fixed_target_s(st.energy)
    x, q2 = 0.3, 20.0
    fig, ax = P.figure(4.0, 3.0)
    gases = ["He", "N", "Ne", "Ar", "Kr", "Xe"]
    zs, ac, aew = [], [], []
    for g in gases:
        G = targets.GASES[g]
        zs.append(G.Z)
        ac.append(dis.coulomb_charge_asymmetry(st.energy, x, q2, G.Z, G.A))
        aew.append(float(dis.charge_asymmetry(x, q2, s, G.Z, G.A)))
    ac, aew = np.array(ac), np.array(aew)
    ax.plot(zs, np.abs(ac), "o", ms=3.5, color=P.SECOND)
    ax.plot(zs, aew, "s", ms=3.5, color=P.ACCENT, mfc="white")
    for z, a, g in zip(zs, np.abs(ac), gases):
        P.label_end(ax, z, a, g, color=P.SECOND, size=7, dx=5, dy=0, ha="left", va="center")
    P.label_end(ax, zs[3], aew[3], r"electroweak ($\gamma Z$), $e^->e^+$", color=P.ACCENT, size=7, dx=0, dy=5,
                ha="center", va="bottom")
    P.label_end(ax, zs[0], abs(ac[0]), "Coulomb distortion (EMA), $e^+>e^-$", color=P.SECOND, size=7, dx=0,
                dy=-6, ha="left", va="top")
    ax.set_yscale("log")
    ax.set_xlim(0, 58); ax.set_ylim(1e-4, 1e-2)
    ax.set_xticks(zs)
    P.log_ticks(ax, "y", [1e-4, 1e-3, 1e-2])
    ax.set_xlabel("nuclear charge $Z$")
    ax.set_ylabel(r"$e^-/e^+$ asymmetry")
    ax.text(1, 6e-3, rf"$Z$ stage, $x={x}$, $Q^2={q2:g}$ GeV$^2$", fontsize=7, color=P.MUTED)
    P.range_frame(ax, (zs[0], zs[-1]), (1e-4, 1e-2))
    P.save(fig, FIG / "coulomb_vs_Z")
    SUMMARY.append("## 6. Charge asymmetry from Coulomb distortion vs electroweak (Z stage, x=0.3, Q2=20)\n\n" + md_table(
        ["gas", "Z", "A_Coulomb (EMA)", "A_EW"], [[g, z, f"{a:.2e}", f"{b:.2e}"] for g, z, a, b in zip(gases, zs, ac, aew)]))


# =============================================================================
# 6. Elastic e+-p: epsilon reach and counts
# =============================================================================
def study_elastic():
    log("elastic")
    reach, rows = {}, []
    for sk, st in STAGES.items():
        lum = _stage_lumi_nb(st, "H", BASE_DENSITY)
        q2 = np.geomspace(1, elastic.q2_max_elastic(st.energy) * 0.99, 200)
        N = elastic.counts_above_q2(st.energy, q2, lum)
        q_reach = q2[np.where(N >= 100)[0][-1]] if (N >= 100).any() else np.nan
        reach[sk] = q_reach
        th = elastic.theta_elastic(st.energy, q_reach)
        rows.append([st.label.replace("$", "").replace("\\bar t", "t-bar"), f"{q_reach:.1f}",
                     f"{1e3 * th:.0f}", f"{1 - elastic.epsilon(st.energy, q_reach):.3f}"])
    fig, ax = P.figure(4.2, 3.2)
    for e, lab, col, lw, qend in [(2.01, "OLYMPUS, 2 GeV", P.MUTED, 0.8, None),
                                  (27.6, "HERMES, 27.6 GeV", P.MUTED, 0.8, None),
                                  (45.6, r"FCC-ee $Z$", P.ACCENT, 1.4, reach["Z"]),
                                  (182.5, r"FCC-ee $t\bar t$", P.ACCENT, 1.0, reach["tt"])]:
        qmax = min(elastic.q2_max_elastic(e) * 0.999, 30.0 if qend is None else qend)
        q2 = np.geomspace(0.1, qmax, 200)
        eps = elastic.epsilon(e, q2)
        ax.plot(q2, eps, color=col, lw=lw)
        if qend is not None:
            ax.plot([q2[-1]], [eps[-1]], "o", ms=3, color=col)
            up = e > 100
            P.label_end(ax, q2[-1], eps[-1], lab, color=col, size=7, dx=-4 if up else 4, dy=5 if up else -5,
                        ha="right" if up else "left", va="bottom" if up else "top")
        else:
            P.label_end(ax, q2[-1], eps[-1], lab, color=col, size=7)
    ax.set_xscale("log")
    ax.set_xlim(0.1, 30); ax.set_ylim(0, 1.0)
    P.log_ticks(ax, "x", [0.1, 1, 10])
    ax.set_yticks([0, 0.5, 0.9, 1.0])
    ax.set_xlabel(r"$Q^2$ [GeV$^2$]"); ax.set_ylabel(r"virtual-photon polarisation $\varepsilon$")
    ax.text(0.12, 0.22, "two-photon exchange in $e^+p/e^-p$\nscales as $(1-\\varepsilon)$\n\n"
            "FCC-ee curves end where 100 events/yr\nremain above $Q^2$ ($10^{14}$ H cm$^{-2}$)",
            fontsize=7, color=P.MUTED)
    P.range_frame(ax, (0.1, 30), (0, 1))
    P.save(fig, FIG / "elastic_epsilon")
    SUMMARY.append("## 7. Elastic e p (H at 1e14/cm^2, 1 year, e- beam): Q2 with >=100 events above it\n\n" + md_table(
        ["stage", "Q2 reach [GeV2]", "theta_e [mrad]", "1 - epsilon"], rows))


# =============================================================================
# 7. Hadronisation in nuclei: nu coverage
# =============================================================================
def study_nu():
    log("nu reach")
    F = facilities.all_facilities()
    items = [("JLab12", "JLab 12 GeV"), ("HERMES", "HERMES"), ("FCCee-Z", r"FCC-ee $Z$"),
             ("FCCee-WW", r"FCC-ee $WW$"), ("FCCee-ZH", r"FCC-ee $ZH$"), ("FCCee-tt", r"FCC-ee $t\bar t$"),
             ("EIC-5x41", r"EIC $5\times41$"), ("EIC-18x110A", r"EIC $18\times110$")]
    fig, ax = P.figure(4.4, 3.0)
    # band: prehadron formation length ~ nuclear size for z = 0.5 (l = z(1-z) nu / kappa, kappa = 1 GeV/fm)
    ax.axvspan(2 / 0.25, 14 / 0.25, color="#f2f2f2", zorder=0, lw=0)
    ax.text(np.sqrt(8 * 56), len(items) - 0.2, "formation length\n2-14 fm ($z=0.5$)", fontsize=6.5,
            color=P.MUTED, ha="center", va="bottom")
    for i, (k, lab) in enumerate(items):
        f = F[k]
        lo, hi = kinematics.nu_range(f.s, 0.05, 0.95)
        col = P.ACCENT if k.startswith("FCC") else (P.SECOND if k.startswith("EIC") else P.INK)
        yv = len(items) - 1 - i
        ax.plot([lo, hi], [yv, yv], color=col, lw=2.0, solid_capstyle="butt")
        ax.text(lo / 1.25, yv, lab, ha="right", va="center", fontsize=7, color=col)
    ax.set_xscale("log")
    ax.set_xlim(0.1, 1e4); ax.set_ylim(-0.6, len(items) + 0.4)
    ax.set_yticks([]); ax.spines["left"].set_visible(False)
    P.log_ticks(ax, "x", [0.1, 1, 10, 100, 1000, 1e4])
    ax.set_xlabel(r"energy transfer $\nu$ in the nucleus rest frame [GeV]  ($0.05<y<0.95$)")
    P.range_frame(ax, (0.1, 1e4), None)
    P.save(fig, FIG / "nu_coverage")


# =============================================================================
# 8. Rates and pile-up at the baseline density
# =============================================================================
def study_rates():
    log("rates")
    rows = []
    for sk, st in STAGES.items():
        s = facilities.fixed_target_s(st.energy)
        G = targets.GASES[BASE_GAS]
        sg = beamgas.photoproduction_cross_section_nb(st.energy)
        sd = dis.integrated_cross_section_nb(s, 1, 2, -1)
        r_tot = beamgas.interaction_rate_hz(st, G, BASE_DENSITY, sg + sd)
        r_dis = beamgas.interaction_rate_hz(st, G, BASE_DENSITY, sd)
        mu = r_tot / st.bunch_crossing_rate
        z_rate = st.ee_lumi_per_ip * 40e-33 if sk == "Z" else np.nan  # sigma(ee->Z->had) ~ 40 nb
        rows.append([st.label.replace("$", "").replace("\\bar t", "t-bar"), f"{sg / 1e3:.1f}", f"{sd:.0f}",
                     sci(r_dis), sci(r_tot), sci(mu), "-" if np.isnan(z_rate) else sci(z_rate),
                     f"{beamgas.gas_lifetime_s(st, G, BASE_DENSITY) / 3600:.3g}"])
    SUMMARY.append(
        f"## 8. Rates at the baseline target ({BASE_GAS}, {sci(BASE_DENSITY, 0)} atoms/cm^2, both beams)\n\n"
        + md_table(["stage", "sigma_gamma* (Q2<1) [ub/nucleon]", "sigma_DIS [nb/nucleon]", "DIS rate [Hz]",
                    "inelastic rate [Hz]", "mu per crossing", "ee->Z->hadrons [Hz]", "gas lifetime [h]"], rows))


# =============================================================================
# 9. An LHCb-like forward spectrometer (dedicated fixed-target IP)
# =============================================================================
def _accepted_fraction(st, det, y_min=0.01, jet=False):
    s = facilities.fixed_target_s(st.energy)
    tot = dis.integrated_cross_section_nb(s, 1, 2, -1, y_min=0.01)
    if jet:
        def acc(X, Q):
            return det.accept_direction(kinematics.fixed_target_current_jet_angle(X, Q, st.energy))
    else:
        def acc(X, Q):
            return det.accept_xq2(X, Q, st.energy)
    return dis.integrated_cross_section_nb(s, 1, 2, -1, y_min=y_min, accept=acc) / tot


def study_forward():
    log("forward spectrometer: acceptance vs inner angle")
    tmins = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30, 50]) * 1e-3
    fig, ax = P.figure(4.3, 3.2)
    for sk, col, lw in [("Z", P.ACCENT, 1.4), ("WW", P.ACCENT, 0.7), ("ZH", P.INK, 0.7), ("tt", P.INK, 1.4)]:
        st = STAGES[sk]
        fr = [_accepted_fraction(st, acceptance.lhcb_like(tm, with_central=True)) for tm in tmins]
        ax.plot(tmins * 1e3, fr, color=col, lw=lw)
        P.label_end(ax, tmins[-1] * 1e3, fr[-1], st.label.replace("FCC-ee ", ""), color=col, size=7.5,
                    dy={"Z": 0, "WW": 5, "ZH": 0, "tt": -5}[sk])
        DATA.setdefault("forward_fraction_vs_tmin", {})[sk] = list(map(float, fr))
    ax.plot([10, 10], [1.03, 1.08], color=P.SECOND, lw=0.8, clip_on=False)
    ax.text(10, 1.09, "LHCb inner edge", fontsize=6.5, color=P.SECOND, ha="center", va="bottom")
    ax.set_xscale("log")
    ax.set_xlim(1, 50); ax.set_ylim(0, 1)
    P.log_ticks(ax, "x", [1, 2, 5, 10, 20, 50])
    ax.set_yticks([0, 0.5, 1])
    ax.set_xlabel(r"inner edge of the forward arms $\theta_{\min}$ [mrad]")
    ax.set_ylabel("accepted fraction of DIS cross section")
    ax.text(1.1, 0.08, r"LHCb-like arms (to 300 $\times$ 250 mrad) + central;" "\n"
            r"$e^-$D, $Q^2>1$, $W^2>4$ GeV$^2$, $0.01<y<0.95$", fontsize=6.5, color=P.MUTED)
    P.range_frame(ax, (1, 50), (0, 1))
    P.save(fig, FIG / "forward_theta_min")

    log("forward spectrometer: acceptance maps, yields")
    for sk in ("Z", "tt"):
        _acceptance_map(sk, "lhcb+central", "LHCb-like arms (10-300 mrad) + central", f"acceptance_{sk}_lhcb")

    rows = []
    for sk, st in STAGES.items():
        r = [st.label.replace("$", "").replace("\\bar t", "t-bar")]
        r.append(f"{100 * _accepted_fraction(st, acceptance.DETECTORS['central+lumical']):.0f}%")
        for tm in (0.002, 0.005, 0.010, 0.020):
            r.append(f"{100 * _accepted_fraction(st, acceptance.lhcb_like(tm, with_central=True)):.0f}%")
        r.append(f"{100 * _accepted_fraction(st, acceptance.DETECTORS['lhcb+central'], y_min=0.1):.0f}%")
        r.append(f"{100 * _accepted_fraction(st, acceptance.DETECTORS['central'], jet=True):.0f}%")
        r.append(f"{100 * _accepted_fraction(st, acceptance.DETECTORS['lhcb+central'], jet=True):.0f}%")
        rows.append(r)
    SUMMARY.append(
        "## 9a. LHCb-like forward arms: accepted fraction of the e-D DIS cross section (Q2>1, W2>4, y>0.01)\n\n"
        "Arms along each outgoing beam, |theta_x|<300 mrad, |theta_y|<250 mrad, theta>theta_min, 5 mrad dead cone "
        "around the other beam's pipe at 30 mrad; plus the central detector (>150 mrad).\n\n" + md_table(
            ["stage", "central+LumiCal", "arms 2 mrad", "arms 5 mrad", "arms 10 mrad", "arms 20 mrad",
             "arms 10 mrad, y>0.1", "current jet in central", "current jet in arms 10 mrad"], rows))

    st = STAGES["Z"]
    lum = _stage_lumi_nb(st, BASE_GAS, BASE_DENSITY)
    edges_x = yields.log_edges(1e-3, 1.0, 5)
    edges_q = yields.log_edges(1.0, 1e3, 5)
    y = yields.binned_yields(st.energy, 1, 2, lum, detector=acceptance.DETECTORS["lhcb+central"],
                             x_edges=edges_x, q2_edges=edges_q)
    title = (f"{st.label}, e$^-$D, {sci(BASE_DENSITY, 0)} cm$^{{-2}}$, 1 yr\nLHCb-like arms + central\n"
             r"numbers: $\log_{10}$ events per bin")
    _yield_map(y, title, FIG / "yields_Z_D_lhcb", (1e-3, 1.0), (1.0, 100.0))
    DATA["forward_yield_Z_1e14_Q2gt1"] = float(np.sum(y.n_minus))

    log("forward spectrometer: dipole synchrotron radiation")
    rows = []
    for sk, stg in STAGES.items():
        rows.append([stg.label.replace("$", "").replace("\\bar t", "t-bar"),
                     f"{1e3 * mdi.deflection_rad(stg.energy, 4.0):.1f}",
                     f"{mdi.sr_power_w(stg.energy, stg.current, 1.0, 4.0) / 1e6:.1f}",
                     f"{mdi.critical_energy_kev(stg.energy, 1.0) / 1e3:.1f}"])
    rows.append(["LHC 7 TeV p (LHCb)", f"{1e3 * mdi.deflection_rad(7000.0, 4.0):.2f}", "~0", "-"])
    SUMMARY.append(
        "## 9b. Why an LHCb-style dipole cannot sit on the beam line (4 Tm = 1 T x 4 m), per beam\n\n"
        "The FCC-ee synchrotron-radiation budget is 50 MW per beam for the whole ring.\n\n" + md_table(
            ["stage", "beam deflection [mrad]", "SR power [MW]", "critical energy [MeV]"], rows))

    log("forward spectrometer: dedicated-IP luminosity and C3q")
    D = targets.GASES["D"]
    sg = beamgas.photoproduction_cross_section_nb(st.energy) + dis.integrated_cross_section_nb(
        facilities.fixed_target_s(st.energy), 1, 2, -1)
    dens_mu = {mu: beamgas.max_density_pileup(st, D, sg, mu) for mu in (1e-3, 1e-2, 1e-1)}
    n_lt = beamgas.max_density_lifetime(st, D, LIFETIME_BUDGET)
    DATA["forward_density_mu"] = {str(k): float(v) for k, v in dens_mu.items()}

    ref_dens = 1e14
    lum4 = _stage_lumi_nb(st, "D", ref_dens, st.years)
    ys = {}
    for dk in ("central+lumical", "lhcb+central"):
        ys[dk] = yields.binned_yields(st.energy, 1, 2, lum4, detector=acceptance.DETECTORS[dk],
                                      x_edges=yields.log_edges(1e-3, 1.0, 5),
                                      q2_edges=yields.log_edges(1.0, 1e3, 8))
    dens_grid = np.geomspace(1e13, 3e16, 25)
    fig, ax = P.figure(4.4, 3.3)
    curves = {}
    for dk, col in [("central+lumical", P.MUTED), ("lhcb+central", P.ACCENT)]:
        for floor, ls, lw in [(0.0, "-", 1.2), (1e-4, (0, (3, 2)), 0.8)]:
            v = [fits.sigma_2C3u_minus_C3d([fits.AsymDataset.from_yields(ys[dk], scale=d / ref_dens,
                                                                         e_beam=st.energy)],
                                           sys_floor=floor, arm_tilt=True) for d in dens_grid]
            curves[(dk, floor)] = v
            ax.plot(dens_grid, v, color=col, lw=lw, ls=ls)
    P.label_end(ax, dens_grid[-1], curves[("lhcb+central", 0.0)][-1], "LHCb-like arms, stat.",
                color=P.ACCENT, size=7)
    P.label_end(ax, dens_grid[-1], curves[("lhcb+central", 1e-4)][-1], r"arms, $10^{-4}$ syst./bin",
                color=P.ACCENT, size=7, dy=4)
    P.label_end(ax, dens_grid[0], curves[("central+lumical", 0.0)][0], "central + LumiCal",
                color=P.MUTED, size=7, dx=0, dy=6, ha="left", va="bottom")
    for v, txt in [(0.38, r"CERN $\mu^\pm$C (1983)"), (0.06, "JLab SoLID $e^+$ goal")]:
        ax.axhline(v, color=P.SECOND, lw=0.6, ls=(0, (4, 2)))
        ax.text(3e16, v * 1.08, txt, fontsize=6.5, color=P.SECOND, va="bottom", ha="right")
    for mu, d in dens_mu.items():
        ax.plot([d, d], [1.3, 1.7], color=P.INK, lw=0.7, clip_on=False)
        ax.text(d, 1.8, rf"$\mu={mu:g}$", fontsize=6.5, ha="center", va="bottom")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(1e13, 3e16); ax.set_ylim(1e-3, 1.0)
    P.log_ticks(ax, "x", [1e13, 1e14, 1e15, 1e16])
    P.log_ticks(ax, "y", [1e-3, 1e-2, 0.1, 1])
    ax.set_xlabel(r"D areal density [atoms cm$^{-2}$]")
    ax.set_ylabel(r"$\sigma(2C_{3u}-C_{3d})$, $Z$ run (4 yr)")
    ax.text(1.2e13, 1.3e-3, "free $e^+/e^-$ offset and arm-to-arm efficiency tilts\n"
            "tick marks: beam-gas interactions per crossing", fontsize=6.5, color=P.MUTED)
    P.range_frame(ax, (1e13, 3e16), (1e-3, 1))
    P.save(fig, FIG / "C3q_sensitivity_forward")

    rows = []
    for label, d in [("1e14 (mu~1e-3)", 1e14), ("1e15 (mu~1e-2)", 1e15),
                     (f"{sci(dens_mu[1e-1])} (mu=0.1, dedicated IP)", dens_mu[1e-1])]:
        for dk in ("central+lumical", "lhcb+central"):
            ds = fits.AsymDataset.from_yields(ys[dk], scale=d / ref_dens, e_beam=st.energy)
            r = [label, dk, sci(beamgas.luminosity(st, d, D))]
            r += [f"{fits.sigma_2C3u_minus_C3d([ds], sys_floor=f):.3f}" for f in (0.0, 1e-4, 1e-3)]
            r += [f"{fits.sigma_2C3u_minus_C3d([ds], sys_floor=1e-4, arm_tilt=True):.3f}"]
            rows.append(r)
    SUMMARY.append(
        "## 9c. 2C3u - C3d from the Z run (4 yr, D) with LHCb-like arms\n\n"
        f"Beam-lifetime limit for D: {sci(n_lt)} atoms/cm^2. A dedicated (non-colliding) IP can tolerate "
        "LHCb-like pile-up, so mu = 0.1 is shown.\n\n" + md_table(
            ["D density", "detector", "L / nucleon / beam", "stat", "syst 1e-4", "syst 1e-3",
             "syst 1e-4 + free arm tilts"], rows))


STUDIES = {"plane": study_plane, "acceptance": study_acceptance, "angles": study_angles, "lumi": study_lumi,
           "yields": study_yields, "asymmetry": study_asymmetry, "coulomb": study_coulomb,
           "elastic": study_elastic, "rates": study_rates, "nu": study_nu,
           "forward": study_forward}


def main(argv):
    sel = argv or list(STUDIES)
    FIG.mkdir(exist_ok=True); RES.mkdir(exist_ok=True)
    for i, k in enumerate(sel, 1):
        log(f"({i}/{len(sel)}) {k}")
        STUDIES[k]()
    if not argv:
        head = ("# LEAC study summary (auto-generated by scripts/run_studies.py)\n\n"
                f"Baseline: {BASE_GAS} gas at {sci(BASE_DENSITY, 0)} atoms/cm^2 at one FCC-ee IP, "
                f"{T_YEAR:.1e} s per year, detector '{DETECTOR}'. All luminosities are per nucleon and per beam; "
                "the e- and e+ beams illuminate the gas simultaneously.\n")
        (RES / "summary.md").write_text(head + "\n\n".join([""] + SUMMARY) + "\n")
        (RES / "summary.json").write_text(json.dumps(DATA, indent=1))
    log("done")


if __name__ == "__main__":
    main(sys.argv[1:])
