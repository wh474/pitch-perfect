#!/usr/bin/env python3
"""Independent cross-check of the open-loop analysis (numpy/scipy only).

Every model is rebuilt here from the PUBLISHED source numbers (re-typed,
not read from model_params.m), and all quantities are computed in Python:
poles, char. polynomial, omega_n, zeta, transfer-function coefficients,
|G(jw)| and angle G(jw), ramp slope / final value. Only at the end are the
results compared with results/matlab_results.json written by MATLAB.

Run from the open_loop folder:  python3 verify.py
"""
import json
import os
import sys

import numpy as np
from scipy import signal

HERE = os.path.dirname(os.path.abspath(__file__))
TOL = 1e-4
W_CHECK = np.array([0.01, 0.1, 1.0, 10.0])  # rad/s


# ---------------------------------------------------------------- models
def ctms3():
    """CTMS Aircraft Pitch (U. Michigan), mirror ece.ualberta.ca/~tchen/ctm."""
    A = np.array([[-0.313, 56.7, 0.0],
                  [-0.0139, -0.426, 0.0],
                  [0.0, 56.7, 0.0]])
    B = np.array([[0.232], [0.0203], [0.0]])
    C = np.array([[0.0, 0.0, 1.0]])
    return A, B, C


def b747(units="metric"):
    """Etkin & Reid p.166 B747 (M 0.8, 40 kft), as coded in MIT 16.333 lecture4.m."""
    if units == "metric":
        Xu, Xw = -1.982e3, 4.025e3
        Zu, Zw, Zq, Zwd = -2.595e4, -9.030e4, -4.524e5, 1.909e3
        Mu, Mw, Mq, Mwd = 1.593e4, -1.563e5, -1.521e7, -1.702e4
        g, S, cbar, U0, Iyy, rho = 9.81, 511.0, 8.324, 235.9, 0.449e8, 0.3045
        m = 2.83176e6 / g
    else:  # English branch of the same file: ft, slug, lbf
        Xu, Xw = -1.358e2, 2.758e2
        Zu, Zw, Zq, Zwd = -1.778e3, -6.188e3, -1.017e5, 1.308e2
        Mu, Mw, Mq, Mwd = 3.581e3, -3.515e4, -1.122e7, -3.826e3
        g, S, cbar, U0, Iyy, rho = 32.2, 5500.0, 27.31, 774.0, 0.331e8, 0.0005909
        m = 636636.0 / g
    th0 = 0.0
    qS = 0.5 * rho * U0**2 * S
    Xde, Zde, Mde = -3.818e-6 * qS, -0.3648 * qS, -1.444 * qS * cbar
    mz = m - Zwd
    A = np.array([
        [Xu / m, Xw / m, 0.0, -g * np.cos(th0)],
        [Zu / mz, Zw / mz, (Zq + m * U0) / mz, -m * g * np.sin(th0) / mz],
        [(Mu + Zu * Mwd / mz) / Iyy, (Mw + Zw * Mwd / mz) / Iyy,
         (Mq + (Zq + m * U0) * Mwd / mz) / Iyy, -m * g * np.sin(th0) * Mwd / mz / Iyy],
        [0.0, 0.0, 1.0, 0.0]])
    B = np.array([[Xde / m], [Zde / mz], [(Mde + Zde * Mwd / mz) / Iyy], [0.0]])
    C = np.array([[0.0, 0.0, 0.0, 1.0]])
    return A, B, C


def b737(units="rad"):
    """NASA CR-4268 App. A p.82, TSRV B737 cruise condition #159 (M 0.78, 35 kft).

    Printed in ft and degrees: states U [ft/s], ALPHA [deg], Q [deg/s],
    THETA [deg] (H column is all zero and dropped); input DE [deg].
    """
    A = np.array([[-0.422307E-01, -0.391491E+00, -0.775813E+00, -0.560582E+00],
                  [-0.279749E-02, -0.542493E+00, 0.999048E+00, 0.247901E-05],
                  [0.686186E-01, -0.207439E+01, -0.907272E+00, 0.170303E-03],
                  [0.0, 0.0, 1.0, 0.0]])
    B = np.array([[-0.661506E-01], [-0.321807E-01], [-0.297967E+01], [0.0]])
    C = np.array([[0.0, 0.0, 0.0, 1.0]])
    if units == "rad":
        d = np.pi / 180
        T = np.diag([1, d, d, d])
        A, B = T @ A @ np.linalg.inv(T), T @ B / d
    return A, B, C


def b738(etaH=1.0):
    """Team 737-800 model (L. Chen, corrected), rebuilt from Nelson's formulas.

    Inputs re-typed from lisa_model/pitch_model.m (mass/geometry from the
    Wolfram Boeing737800 model; coefficients flagged there as unsourced).
    M_wdot is written in Nelson's form Cm_adot (c/2U0) QSc/(U0 Iy), not the
    algebraically equivalent form used in pitch_model.m.
    """
    m, Iy, S, c, b, g = 66361.0, 3394953.0, 124.6, 3.96, 34.32, 9.81
    M, rho, U0 = 0.78, 0.3796, 231.3
    qb = 0.5 * rho * U0**2
    CL0 = m * g / (qb * S)
    CD0, CLa, CDa, Cma, CmM, CLaH = 0.035, 4.0, 0.2, -1.5, -0.002, 4.0
    SH, lH, Se = 32.78, 16.22, 6.55
    VH = SH / S * lH / c
    tau = 1.129 * (Se / SH) ** 0.4044 - 0.1772
    CLde, Cmde = SH / S * etaH * CLaH * tau, -etaH * VH * CLaH * tau
    Cmq = -2 * etaH * CLaH * VH * lH / c
    Cmad = Cmq * 2 * CLa / (np.pi * b**2 / S)
    CLu = M**2 / (1 - M**2) * CL0
    k = qb * S / (m * U0)
    Xu, Xw = -k * 2 * CD0, k * (CL0 - CDa)
    Zu, Zw = -k * (CLu + 2 * CL0), -k * (CLa + CD0)
    Mu = qb * S * c / (Iy * U0) * M * CmM
    Mw = qb * S * c / (Iy * U0) * Cma
    Mq = qb * S * c**2 / (2 * Iy * U0) * Cmq
    Mwd = Cmad * (c / (2 * U0)) * qb * S * c / (U0 * Iy)
    Zde, Mde = -qb * S / m * CLde, qb * S * c / Iy * Cmde
    A = np.array([[Xu, Xw, 0, -g], [Zu, Zw, U0, 0],
                  [Mu + Mwd * Zu, Mw + Mwd * Zw, Mq + Mwd * U0, 0], [0, 0, 1, 0]])
    B = np.array([[0.0], [Zde], [Mde + Mwd * Zde], [0.0]])
    C = np.array([[0.0, 0.0, 0.0, 1.0]])
    return A, B, C


def b738sp():
    """Short-period approximation: u = 0, states [w, q, theta]."""
    A, B, _ = b738()
    return A[1:, 1:], B[1:], np.array([[0.0, 0.0, 1.0]])


def b738ph():
    """Phugoid approximation: w-dot = q-dot = 0 (quasi-steady short period).

    Written out by substitution rather than block formulas: solve the two
    algebraic equations 0 = A[f,:] x + B[f] de for (w, q) in terms of (u, theta, de).
    """
    A, B, _ = b738()
    M = A[np.ix_([1, 2], [1, 2])]                     # coefficients of (w, q)
    N = np.hstack([A[np.ix_([1, 2], [0, 3])], B[[1, 2]]])  # coefficients of (u, theta, de)
    K = -np.linalg.inv(M) @ N                         # (w, q) = K (u, theta, de)
    # u-dot = Xu u + Xw w - g theta ;  theta-dot = q
    rows = np.array([A[0, [0, 3]].tolist() + [B[0, 0]], [0.0, 0.0, 0.0]])
    rows[0] += A[0, 1] * K[0] + A[0, 2] * K[1]
    rows[1] += K[1]
    return rows[:, :2], rows[:, 2:3], np.array([[0.0, 1.0]])


# ------------------------------------------------------------- analysis
def analyse(A, B, C):
    poles = np.linalg.eigvals(A)
    num, den = signal.ss2tf(A, B, C, np.zeros((1, 1)))
    num = np.atleast_1d(num.squeeze())
    # omega_n, zeta from the quadratic factors of the char. polynomial
    modes = []
    for p in np.roots(den):
        if p.imag > 0:
            c1, c0 = -2 * p.real, abs(p) ** 2          # s^2 + c1 s + c0
            wn = np.sqrt(c0)
            modes.append(dict(p=p, wn=wn, zeta=c1 / (2 * wn), quad=(1.0, c1, c0),
                              T=2 * np.pi / (wn * np.sqrt(1 - (c1 / (2 * wn)) ** 2))))
    modes.sort(key=lambda d: -d["wn"])
    # G(jw) = C (jwI - A)^-1 B, evaluated directly by a linear solve
    n = A.shape[0]
    H = np.array([(C @ np.linalg.solve(1j * w * np.eye(n) - A, B)).item() for w in W_CHECK])
    return dict(poles=poles, num=num, den=den, modes=modes, H=H)


def match(a, b):
    """Nearest-neighbour pairing; returns list of (a_i, b_j)."""
    b = list(b)
    out = []
    for x in a:
        j = int(np.argmin([abs(x - y) for y in b]))
        out.append((x, b.pop(j)))
    return out


rows = []


def check(name, expected, actual, ok):
    rows.append((name, expected, actual, "Pass" if ok else "FAIL"))


def main():
    path = os.path.join(HERE, "results", "matlab_results.json")
    if not os.path.exists(path):
        sys.exit("results/matlab_results.json missing: run open_loop_analysis.m first")

    py = {"ctms3": analyse(*ctms3()), "b747": analyse(*b747("metric")),
          "b737": analyse(*b737("rad")), "b738": analyse(*b738()),
          "b738sp": analyse(*b738sp()), "b738ph": analyse(*b738ph())}

    # team model: final value, independently
    t = np.linspace(0, 6000, 60001)
    with np.errstate(all="ignore"):
        _, y = signal.step((*b738(), np.zeros((1, 1))), T=t)
    assert np.isfinite(y).all()
    g8 = py["b738"]["num"][-1] / py["b738"]["den"][-1]
    check("5 (b738) final value, scipy step vs G(0)", f"{g8:.6f} deg",
          f"{y[-1]:.6f} deg", abs(y[-1] - g8) / abs(g8) < 1e-4)

    # reduced-order approximations of the team model (closed forms)
    A8, B8, C8 = b738()
    U0, g = 231.3, 9.81
    Xu, Zu, Zw, Mw, Mq = A8[0, 0], A8[1, 0], A8[1, 1], A8[2, 1], A8[2, 2]
    sp_cf = (np.sqrt(Zw * Mq - U0 * Mw), -(Zw + Mq) / (2 * np.sqrt(Zw * Mq - U0 * Mw)))
    wp_n = np.sqrt(-g * Zu / U0); zp_n = -Xu / (2 * wp_n)
    wp_l = np.sqrt(2) * g / U0
    dc_full = (C8 @ np.linalg.solve(-A8, B8)).item()
    Ap, Bp, Cp = b738ph()
    dc_ph = (Cp @ np.linalg.solve(-Ap, Bp)).item()
    check("R (b738ph) DC gain equals full model", f"{dc_full:.6f}", f"{dc_ph:.6f}",
          abs(dc_ph - dc_full) / abs(dc_full) < 1e-10)
    An = np.array([[Xu, -g], [-Zu / U0, 0.0]])
    dc_n = (np.array([[0.0, 1.0]]) @ np.linalg.solve(-An, np.array([[0.0], [-B8[1, 0] / U0]]))).item()
    check("R Nelson phugoid as elevator model has wrong-sign G(0)", f"sign opposite to {dc_full:.3f}",
          f"{dc_n:.4f}", np.sign(dc_n) != np.sign(dc_full))
    reduced_py = {"sp_cf": sp_cf, "nelson": (wp_n, zp_n, dc_n), "lanchester": wp_l}

    # 737 units: printed (deg) model and converted (rad) model must agree, and
    # the printed gravity term must equal g cos(theta0) only if angles are in deg
    deg = analyse(*b737("deg"))
    e = np.max(np.abs(deg["H"] - py["b737"]["H"]) / np.abs(py["b737"]["H"]))
    check("7 (b737) G(jw): printed deg model vs rad model", "rel. diff < 1e-12", f"{e:.1e}", e < 1e-12)
    gcos = 32.174 * np.cos(np.deg2rad(3.3496))
    a14 = -b737("deg")[0][0, 3] * 180 / np.pi
    check("7 (b737) -A14 (per deg) x 180/pi = g cos(alpha0)", f"{gcos:.4f} ft/s^2",
          f"{a14:.4f} ft/s^2", abs(a14 - gcos) / gcos < 1e-4)

    # ---- independent sanity checks that need no MATLAB at all ----------
    r = py["ctms3"]
    print("ctms3  num:", r["num"], " den:", r["den"])
    a = ctms3()[0]; b = ctms3()[1].ravel()
    hand_num = [a[2, 1] * b[1], a[2, 1] * (a[1, 0] * b[0] - a[0, 0] * b[1])]
    hand_den = [1, -(a[0, 0] + a[1, 1]), a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0], 0]
    e = max(np.max(np.abs(np.array(hand_num) - r["num"][-2:]) / np.abs(hand_num)),
            np.max(np.abs(np.array(hand_den[:3]) - r["den"][:3]) / np.abs(hand_den[:3])))
    check("4a (ctms3) closed-form G(s) vs scipy ss2tf", "rel. err < 1e-6", f"{e:.1e}", e < 1e-6)

    # units: English-unit 747 model must give identical dynamics
    eng = analyse(*b747("english"))
    pe = max(abs(x - y) / abs(x) for x, y in match(py["b747"]["poles"], eng["poles"]))
    he = np.max(np.abs(py["b747"]["H"] - eng["H"]) / np.abs(py["b747"]["H"]))
    check("7 (b747) SI vs English-unit poles", "rel. diff < 1e-2 (source rounding)",
          f"{pe:.1e}", pe < 1e-2)
    check("7 (b747) SI vs English-unit G(jw)", "rel. diff < 1e-2 (source rounding)",
          f"{he:.1e}", he < 1e-2)

    # ramp slope / final value, independently
    rc = py["ctms3"]
    slope = np.deg2rad(1) * rc["num"][-1] / rc["den"][-2] * 180 / np.pi   # deg/s
    t = np.linspace(0, 400, 40001)
    # numpy 2.0 + macOS Accelerate emits spurious matmul FP warnings even on
    # finite data; the output is checked to be finite below.
    with np.errstate(all="ignore"):
        _, y = signal.step((*ctms3(), np.zeros((1, 1))), T=t)
    assert np.isfinite(y).all()
    fit = np.polyfit(t[t >= 300], np.rad2deg(np.deg2rad(1) * y[t >= 300]), 1)[0]
    check("5 (ctms3) ramp slope, scipy step vs s*G(s)|s=0", f"{slope:.6f} deg/s",
          f"{fit:.6f} deg/s", abs(fit - slope) / slope < 1e-4)
    rb = py["b747"]
    g0 = rb["num"][-1] / rb["den"][-1]
    t = np.linspace(0, 6000, 60001)
    # numpy 2.0 + macOS Accelerate emits spurious matmul FP warnings even on
    # finite data; the output is checked to be finite below.
    with np.errstate(all="ignore"):
        _, y = signal.step((*b747("metric"), np.zeros((1, 1))), T=t)
    assert np.isfinite(y).all()
    check("5 (b747) final value, scipy step vs G(0)", f"{g0:.6f} deg",
          f"{y[-1]:.6f} deg", abs(y[-1] - g0) / abs(g0) < 1e-4)
    # (step of 1 deg in, theta in deg out: numerically the same as rad/rad)

    # ---- comparison with MATLAB --------------------------------------
    with open(path) as f:
        mat = json.load(f)
    red = mat.get("reduced", {})
    byname = {v["name"]: v for v in red.values()}
    if byname:
        m_sp = byname["Short-period closed form"]; m_n = byname["Nelson phugoid closed form"]
        m_l = byname["Lanchester estimate"]
        e = max(abs(m_sp["sp_wn"] - reduced_py["sp_cf"][0]), abs(m_sp["sp_z"] - reduced_py["sp_cf"][1]))
        check("4R short-period closed form vs MATLAB", "diff < 1e-4", f"{e:.1e}", e < TOL)
        e = max(abs(m_n["ph_wn"] - reduced_py["nelson"][0]), abs(m_n["ph_z"] - reduced_py["nelson"][1]),
                abs(m_n["dc"] - reduced_py["nelson"][2]))
        check("4R Nelson phugoid closed form vs MATLAB", "diff < 1e-4", f"{e:.1e}", e < TOL)
        e = abs(m_l["ph_wn"] - reduced_py["lanchester"])
        check("4R Lanchester estimate vs MATLAB", "diff < 1e-4", f"{e:.1e}", e < TOL)
    for tag, r in py.items():
        M = mat[tag]
        mp = np.array(M["poles_re"]) + 1j * np.array(M["poles_im"])
        ep = max(abs(x - y) for x, y in match(r["poles"], mp))
        check(f"4 ({tag}) poles vs MATLAB eig", "|diff| < 1e-4", f"{ep:.1e}", ep < TOL)

        dp = np.array(M["damp_p_re"]) + 1j * np.array(M["damp_p_im"])
        dwn, dz = np.array(M["damp_wn"]), np.array(M["damp_zeta"])
        ew = ez = 0.0
        for md in r["modes"]:
            j = int(np.argmin(np.abs(dp - md["p"])))
            ew = max(ew, abs(md["wn"] - dwn[j]) / dwn[j])
            ez = max(ez, abs(md["zeta"] - dz[j]))
        check(f"4 ({tag}) wn vs MATLAB damp", "rel. diff < 1e-4", f"{ew:.1e}", ew < TOL)
        check(f"4 ({tag}) zeta vs MATLAB damp", "|diff| < 1e-4", f"{ez:.1e}", ez < TOL)

        mag_m = np.array(M["mag"]); ph_m = np.array(M["phase_deg"])
        mag_p = np.abs(r["H"]);     ph_p = np.angle(r["H"], deg=True)
        em = np.max(np.abs(mag_p - mag_m) / mag_m)
        dph = (ph_p - ph_m + 180) % 360 - 180
        eph = np.max(np.abs(dph))
        check(f"4 ({tag}) |G(jw)| at w = 0.01,0.1,1,10", "rel. diff < 1e-4", f"{em:.1e}", em < TOL)
        check(f"4 ({tag}) angle G(jw) at w = 0.01,0.1,1,10", "|diff| < 1e-4 deg", f"{eph:.1e} deg", eph < TOL)

        num_m = np.array(M["num"]); den_m = np.array(M["den"])
        en = np.max(np.abs(r["num"] - num_m)) / np.max(np.abs(num_m))
        ed = np.max(np.abs(r["den"] - den_m)) / np.max(np.abs(den_m))
        check(f"4 ({tag}) TF coefficients vs MATLAB tf", "rel. diff < 1e-4", f"num {en:.1e}, den {ed:.1e}",
              max(en, ed) < TOL)

        print(f"\n--- {tag} (Python) ---")
        print("poles:", np.array2string(r["poles"], precision=6))
        for md in r["modes"]:
            print(f"  pole {md['p']:.6f}: wn = {md['wn']:.6f} rad/s, zeta = {md['zeta']:.6f}, "
                  f"period = {md['T']:.3f} s")
        for w, h in zip(W_CHECK, r["H"]):
            print(f"  w = {w:5.2f} rad/s: |G| = {abs(h):.8g}, angle = {np.angle(h, deg=True):.6f} deg")

    # ---- derived quantities quoted in report.md (not checks) -----------
    print("\n--- derived quantities for the report ---")
    g, U0 = 9.81, 235.9
    wl = np.sqrt(2) * g / U0
    print(f"Lanchester phugoid estimate sqrt(2) g/U0 = {wl:.5f} rad/s, period {2*np.pi/wl:.1f} s")
    # 2nd-order phugoid approximation: s^2 - Xu s + 2 g^2/U0^2  =>  zeta ~ -Xu/(2 wp)
    for tag, (Xu, gg, UU) in {"b747": (b747("metric")[0][0, 0], 9.81, 235.9),
                              "b737": (b737("rad")[0][0, 0], 32.174, 758.85)}.items():
        wp = np.sqrt(2) * gg / UU
        print(f"{tag} phugoid approx: Xu = {Xu:.6f} 1/s, wp = {wp:.5f} rad/s "
              f"(T {2*np.pi/wp:.1f} s), zeta ~ -Xu/(2 wp) = {-Xu/(2*wp):.4f}")
    t = np.linspace(0, 6000, 60001)
    with np.errstate(all="ignore"):
        _, y = signal.step((*b737("rad"), np.zeros((1, 1))), T=t)
    assert np.isfinite(y).all()
    g0 = py["b737"]["num"][-1] / py["b737"]["den"][-1]
    check("5 (b737) final value, scipy step vs G(0)", f"{g0:.6f} deg",
          f"{y[-1]:.6f} deg", abs(y[-1] - g0) / abs(g0) < 1e-4)
    for tg, (At, Bt, Ct) in {"b737": b737("rad"), "b738": b738()}.items():
        mg = np.array([abs((Ct @ np.linalg.solve(1j * w * np.eye(4) - At, Bt)).item())
                       for w in np.logspace(-3, 2, 20001)])
        kk = int(np.argmax(mg))
        gg = py[tg]["num"][-1] / py[tg]["den"][-1]
        print(f"{tg} |G| peak {20*np.log10(mg[kk]):.2f} dB at {np.logspace(-3, 2, 20001)[kk]:.4f} rad/s; "
              f"|G(0)| = {abs(gg):.4f} = {20*np.log10(abs(gg)):.2f} dB")
    for tag, r in py.items():
        for md in r["modes"]:
            z, wn = md["zeta"], md["wn"]
            os_ = 100 * np.exp(-np.pi * z / np.sqrt(1 - z**2))
            print(f"{tag} mode wn={wn:.4f}: 2nd-order overshoot {os_:.1f} %, "
                  f"4/(zeta wn) settling {4/(z*wn):.1f} s, cycles to half amplitude "
                  f"{np.log(2)/(z*wn)/md['T']:.2f}")

    A7, B7, C7 = b747("metric")
    wg = np.logspace(-3, 2, 20001)
    mags = np.array([abs((C7 @ np.linalg.solve(1j * w * np.eye(4) - A7, B7)).item()) for w in wg])
    k = int(np.argmax(mags))
    print(f"b747 |G| peak {20*np.log10(mags[k]):.2f} dB at {wg[k]:.4f} rad/s; "
          f"|G(0)| = {abs(rb['num'][-1]/rb['den'][-1]):.4f} = {20*np.log10(abs(rb['num'][-1]/rb['den'][-1])):.2f} dB")
    zs = np.roots(np.trim_zeros(np.where(np.abs(rb["num"]) < 1e-12, 0, rb["num"]), "f"))
    ph = [m["p"] for m in rb["modes"] if m["wn"] < 0.5][0]
    print(f"b747 distance from zero {zs.real.max():.5f} to phugoid pole: {min(abs(zs - ph)):.4f} rad/s")

    print("\n| Check | Expected | Actual | Pass/Fail |\n|---|---|---|---|")
    for row in rows:
        print("| " + " | ".join(row) + " |")
    with open(os.path.join(HERE, "results", "verify_results.md"), "w") as f:
        f.write("| Check | Expected | Actual | Pass/Fail |\n|---|---|---|---|\n")
        for row in rows:
            f.write("| " + " | ".join(row) + " |\n")
    nfail = sum(r[3] != "Pass" for r in rows)
    print(f"\n{len(rows) - nfail}/{len(rows)} checks passed")
    sys.exit(1 if nfail else 0)


if __name__ == "__main__":
    main()
