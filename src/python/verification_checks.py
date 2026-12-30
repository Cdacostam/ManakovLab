"""Additional verification checks (added in v1.1.0).

    python verification_checks.py [section ...] > ../../results/verification_checks.txt     # from src/python
    python verification_checks.py --json=../../results/verification_checks.json

Sections (all by default):

  anderson     robustness of the Anderson-accelerated L1 solver over nu and amplitude, with plain Picard
               iteration for comparison
  corner       amplitudes up to 10, Anderson depths 0 to 20, and the power bound of the L1 scheme
  domain       fractional solitons with algebraic tails: periodic truncation for alpha = 1.2, 1.5, 1.8,
               Petviashvili tolerance, and exact-mode orders on L = 40, 80, 160
  mittag       linear Caputo problem against Mittag-Leffler references for nu from 0.1 to 0.99, with the
               reference summed from its power series independently of the scheme
  collision    the periodic domain in the dynamics: space-collision on L = 160 and 320 at fixed dx
  alpha2       the space-fractional model at alpha = 2 against the classical model
  alpha2limit  continuity as alpha -> 2^-: profiles and a classical run with alpha = 1.9 to 1.999
  independent  comparisons with solvers written separately, by the same authors, with other formulations:
               (b) a predictor-corrector (Adams-Bashforth-Moulton) solver for spatially uniform Caputo data, and (c) a Crank-Nicolson solver with the fractional centred difference for a
               space-fractional collision; (a) is the section mittag

Every solver of Manakov Lab is called from the Python port, which is checked against the PHP reference
implementation by crosscheck.py; the independent solvers are defined in this file and share no code with
the package except the initial data.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from manakov_lab import __version__  # noqa: E402
from manakov_lab.core import (CaputoSolver, SimulationError, SplitStepSolver, fractional_soliton,  # noqa: E402
                              grid, manakov)
from manakov_lab.presets import problem  # noqa: E402
from manakov_lab.simulation import Simulation  # noqa: E402

ONE = lambda t: 1.0  # noqa: E731
ZERO = lambda t: 0.0  # noqa: E731
OUT: dict = {}


def r_auto(nu: float) -> float:
    return min(10.0, (2.0 - nu) / nu) if nu < 1.0 else 1.0


def order(e1: float, e2: float, h1: float, h2: float) -> float:
    return math.log(e1 / e2) / math.log(h1 / h2) if e1 > 0 and e2 > 0 else float("nan")


# ------------------------------------------------------------------------------------------- anderson
def anderson() -> None:
    print("\n== anderson: nonlinear solver of the L1 scheme over nu and amplitude ==")
    print("one soliton, polarization (1, 0.7i), beta = gamma = 1, g = V = 0, L = 40, Nx = 512, T = 1, r = auto;")
    print("amplitude = peak |q| = 2 eta. Cells: mean / max iterations per step, or the step where the run stopped.")
    L, Nx, T = 40.0, 512, 1.0
    x, _, _ = grid(L, Nx)
    nus = (0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99)
    amps = (0.5, 1.0, 2.0, 4.0)
    rows = []
    for N, depth in ((64, 0), (64, 10), (256, 10)):
        label = f"N = {N}, " + ("plain Picard" if depth == 0 else f"Anderson depth {depth}")
        print(f"\n{label}")
        print("  nu    " + "".join(f"  A = {a:<10g}" for a in amps))
        for nu in nus:
            cells = []
            for A in amps:
                eta = A / 2.0
                Q0 = manakov(x, 0.0, eta, 0.0, (1.0, 0.7j), 0.0)
                s = CaputoSolver(L, Nx, nu, ONE, ONE, ZERO, anderson=depth)
                rec = dict(N=N, anderson=depth, nu=nu, amplitude=A)
                try:
                    with np.errstate(all="ignore"):     # a diverging Picard iteration overflows before it stops
                        s.solve(Q0, T, N, r_auto(nu), 10, lambda t, Q: None)
                    rec.update(converged=True, mean=s.sum_picard / s.steps_done, max=s.max_picard)
                    cells.append(f"{rec['mean']:5.1f} / {rec['max']:<4d}")
                except SimulationError:
                    rec.update(converged=False, failed_at_step=s.steps_done + 1)
                    cells.append(f"stop @ {s.steps_done + 1:<5d}")
                rows.append(rec)
            print(f"  {nu:<5g} " + "".join(f"  {c:<12s}" for c in cells))
    ok = [r for r in rows if r["anderson"] > 0]
    print(f"\nAnderson: {sum(r['converged'] for r in ok)} of {len(ok)} runs converged; "
          f"largest iteration count {max(r['max'] for r in ok if r['converged'])}.")
    pic = [r for r in rows if r["anderson"] == 0]
    print(f"Picard:   {sum(r['converged'] for r in pic)} of {len(pic)} runs converged.")
    OUT["anderson"] = rows


# --------------------------------------------------------------------------------------------- corner
def corner() -> None:
    print("\n== corner: limits of the nonlinear solver, Anderson depth, and the power bound of the L1 scheme ==")
    print("same problem as anderson; amplitude 10 (eta = 5) is the largest one the web interface admits")
    L, Nx, T = 40.0, 512, 1.0
    x, _, _ = grid(L, Nx)

    def solve(nu, A, N, depth):
        P: list = []
        s = CaputoSolver(L, Nx, nu, ONE, ONE, ZERO, anderson=depth)
        try:
            with np.errstate(all="ignore"):
                s.solve(manakov(x, 0.0, A / 2.0, 0.0, (1.0, 0.7j), 0.0), T, N, r_auto(nu), N,
                        lambda t, Q: P.append(float(np.sum(np.abs(Q) ** 2))))
        except SimulationError:
            return None, None
        return s.max_picard, max(P) / P[0]

    print("\n(i) maximum iterations per step, Anderson depth 10; 'stops' = the run ends with an error")
    rows, ratio = [], 0.0
    nus = (0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99)
    print("  A    N    " + "".join(f"nu={nu:<7g}" for nu in nus))
    for A in (4.0, 6.0, 8.0, 10.0):
        for N in (64, 256):
            cells = []
            for nu in nus:
                m, q = solve(nu, A, N, 10)
                cells.append("stops" if m is None else str(m))
                ratio = max(ratio, q or 0.0)
                rows.append(dict(A=A, N=N, nu=nu, max=m))
            print(f"  {A:<4g} {N:<4d} " + "".join(f"{c:<10s}" for c in cells))
    print(f"  largest max_n P(t_n)/P(0) - 1 over these runs: {ratio - 1:.1e} (bound for g <= 0: P(t_n) <= P(0))")

    print("\n(ii) Anderson depth on the 28 cases of section anderson with N = 64")
    deps = []
    for depth in (0, 2, 5, 10, 20):
        res = [solve(nu, A, 64, depth)[0] for nu in nus for A in (0.5, 1.0, 2.0, 4.0)]
        ok = [r for r in res if r is not None]
        deps.append(dict(depth=depth, converged=len(ok), max=max(ok)))
        print(f"  depth {depth:<3d} {len(ok)} of 28 converged, largest count {max(ok)}")
    OUT["corner"] = dict(iterations=rows, depths=deps, power_ratio=ratio)


# --------------------------------------------------------------------------------------------- domain
def domain() -> None:
    print("\n== domain: fractional solitons with algebraic tails (eta = 0.5, mu = 1) ==")
    dx = 80.0 / 512
    res: dict = {}
    for alpha in (1.2, 1.5, 1.8):
        Lref = 640.0
        xr, kr, _ = grid(Lref, int(round(Lref / dx)))
        phir, resid, it = fractional_soliton(xr, kr, alpha, 1.0)
        amp_ref = float(np.max(phir))
        mass_ref = float(np.sum(phir ** 2) * dx)
        # tail exponent from the reference profile on 20 <= x <= 80
        m = (xr >= 20) & (xr <= 80)
        slope = float(np.polyfit(np.log(xr[m]), np.log(phir[m]), 1)[0])
        print(f"\nalpha = {alpha}: reference L = {Lref:g}, Nx = {len(xr)} (residual {resid:.1e}, {it} iterations); "
              f"tail exponent {slope:.2f} (theory {-(1 + alpha):.2f})")
        print("   L    Nx    |amp - amp_ref|   |mass - mass_ref|/mass_ref   |phi(L/2)|/max phi")
        rows = []
        for Lb in (40.0, 80.0, 160.0, 320.0):
            n = int(round(Lb / dx))
            x, k, _ = grid(Lb, n)
            phi, _, _ = fractional_soliton(x, k, alpha, 1.0)
            da = abs(float(np.max(phi)) - amp_ref)
            dm = abs(float(np.sum(phi ** 2) * dx) - mass_ref) / mass_ref
            edge = float(phi[0] / np.max(phi))
            rows.append(dict(L=Lb, Nx=n, amp_err=da, mass_rel_err=dm, edge_ratio=edge))
            print(f"  {Lb:4.0f} {n:5d}   {da:13.2e}     {dm:13.2e}              {edge:9.2e}")
        rates = [order(rows[i]["amp_err"], rows[i + 1]["amp_err"], rows[i]["L"], rows[i + 1]["L"])
                 for i in range(len(rows) - 1)]
        print("  amplitude error decreases as L^p with p = " + ", ".join(f"{-p:.2f}" for p in rates))
        # practical rule: amplitude error per unit edge-to-peak ratio, which the user can read off the profile
        ratios = [r_["amp_err"] / r_["edge_ratio"] for r_ in rows]
        at = ratios[1]
        print("  amplitude error / edge-to-peak ratio on L = 40, 80, 160, 320: "
              + ", ".join(f"{c:.2f}" for c in ratios))

        # Petviashvili tolerance at the preset grid L = 80, Nx = 512
        x, k, _ = grid(80.0, 512)
        phi13, _, _ = fractional_soliton(x, k, alpha, 1.0, tol=1e-13)
        tol_rows = []
        for tol in (1e-6, 1e-8, 1e-10, 1e-12):
            p, r_, it_ = fractional_soliton(x, k, alpha, 1.0, tol=tol)
            tol_rows.append(dict(tol=tol, max_diff=float(np.max(np.abs(p - phi13))), residual=r_, iterations=it_))
        print("  Petviashvili tolerance (L = 80, Nx = 512), max |phi_tol - phi_1e-13|: "
              + ", ".join(f"{t['tol']:.0e}: {t['max_diff']:.1e}" for t in tol_rows))

        # exact-mode convergence on three box sizes at fixed dx
        conv = []
        for Lb in (40.0, 80.0, 160.0):
            P = problem("space-exact", params=dict(alpha=alpha, L=Lb, Nx=int(round(Lb / dx))))
            c = Simulation(P).run()["convergence"]
            conv.append(dict(L=Lb, err=c["err"], order=c["order"], refFloor=c["refFloor"]))
            print(f"  exact mode, L = {Lb:3.0f}: errors " + ", ".join(f"{e:.3e}" for e in c["err"])
                  + "  orders " + ", ".join("-" if o is None else f"{o:.3f}" for o in c["order"])
                  + f"  floor {c['refFloor']:.1e}")
        spread = max(abs(conv[i]["err"][-1] / conv[1]["err"][-1] - 1) for i in (0, 2))
        print(f"  finest-level error changes by at most {spread:.2%} between L = 40, 80 and 160")
        res[str(alpha)] = dict(tail_exponent=slope, truncation=rows, tolerance=tol_rows, exact_mode=conv,
                               amp_err_at_edge_ratio_1e3=at)
    OUT["domain"] = res


# --------------------------------------------------------------------------------------------- mittag
def mittag_leffler(nu: float, z: complex, terms: int = 600) -> complex:
    """E_nu(z) by its power series, summed in log-gamma form (|z| < 1 here)."""
    s = 0.0 + 0.0j
    lz = complex(z)
    for j in range(terms):
        term = (lz ** j) * math.exp(-math.lgamma(nu * j + 1.0)) if j else 1.0
        s += term
        if j > 20 and abs(term) < 1e-18:
            break
    return s


def mittag() -> None:
    print("\n== mittag: linear Caputo problem, q = E_nu(-i t^nu) e^{ix} (beta = 1, gamma = g = V = 0) ==")
    print("L = 2 pi, Nx = 16, c = (1, 0.5i)/|.|, T = 1/4, r = auto (capped at 10); maximum error over all time nodes")
    try:
        from scipy.special import erfi  # only to confirm the series against the closed form at nu = 1/2
        t = 0.25
        closed = math.exp(-t) * (1 - 1j * erfi(math.sqrt(t)))
        print(f"series check at nu = 1/2, t = 1/4: |series - closed form| = {abs(mittag_leffler(0.5, -1j * t ** 0.5) - closed):.1e}")
    except ImportError:
        pass
    L, Nx, T = 2 * math.pi, 16, 0.25
    x, _, _ = grid(L, Nx)
    c = np.array([1.0, 0.5j]) / math.sqrt(1.25)
    Ns = (32, 64, 128, 256, 512)
    rows = []
    print("  nu     r      expected   " + "".join(f"N={N:<10d}" for N in Ns) + " observed orders")
    for nu in (0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.99):
        r = r_auto(nu)
        errs = []
        for N in Ns:
            Q0 = c[:, None] * np.exp(1j * x)[None, :]
            s = CaputoSolver(L, Nx, nu, ONE, ZERO, ZERO)
            e = [0.0, 0.0]

            def on_save(t, Q, e=e, Q0=Q0, nu=nu):
                ref = mittag_leffler(nu, -1j * t ** nu) * Q0 if t > 0 else Q0
                err = float(np.max(np.abs(Q - ref)))
                if err > e[0]:
                    e[0], e[1] = err, t
            s.solve(Q0, T, N, r, N, on_save)       # every step stored: the maximum over all time nodes
            errs.append(e[0])
            tmax = e[1]
        ords = [order(errs[i], errs[i + 1], 2, 1) for i in range(len(errs) - 1)]
        exp_ = min(r * nu, 2 - nu)
        rows.append(dict(nu=nu, r=r, expected=exp_, N=list(Ns), err=errs, order=ords, t_of_max_at_N512=tmax))
        print(f"  {nu:<5g} {r:6.3g}  {exp_:8.3f}   " + "".join(f"{e:<12.3e}" for e in errs)
              + " " + ", ".join(f"{o:.3f}" for o in ords) + f"   (max at t = {tmax:.2g})")
    OUT["mittag"] = rows


# --------------------------------------------------------------------------------------------- alpha2
def alpha2() -> None:
    print("\n== alpha2: space-fractional model at alpha = 2 against the classical model ==")
    rows = []
    for pid in ("classic-exact", "classic-collision", "classic-trap"):
        P = problem(pid, exact=False, convergence=False)
        a = Simulation(P).run()
        Ps = dict(P, model="space", alpha=2.0)
        b = Simulation(Ps).run()
        d = float(np.max(np.abs(np.asarray(a["final"]) - np.asarray(b["final"]))))
        dH = float(np.max(np.abs(np.array(a["diagnostics"]["H"]) - np.array(b["diagnostics"]["H"]))))
        rows.append(dict(preset=pid, max_field_diff=d, max_H_diff=dH))
        print(f"  {pid:18s} max |q_space - q_classic| = {d:.1e}, max |H_space - H_classic| = {dH:.1e}")
    k = grid(80.0, 512)[1]
    print(f"  symbol: max | |k|**2.0 - k*k | = {float(np.max(np.abs(np.abs(k) ** 2.0 - k * k))):.1e} on L = 80, Nx = 512")
    OUT["alpha2"] = rows


# ---------------------------------------------------------------------------------------- independent
def abm_caputo(f, y0: np.ndarray, nu: float, T: float, N: int) -> np.ndarray:
    """Fractional Adams-Bashforth-Moulton predictor-corrector (Diethelm, Ford & Freed 2002) on a uniform mesh
    for D^nu y = f(t, y), 0 < nu < 1, y(0) = y0. Written independently of manakov_lab."""
    h = T / N
    y = np.zeros((N + 1,) + y0.shape, dtype=complex)
    F = np.zeros_like(y)
    y[0] = y0
    F[0] = f(0.0, y0)
    g1 = math.gamma(nu + 1.0)
    g2 = math.gamma(nu + 2.0)
    m = np.arange(N + 3, dtype=float)
    Pn = m ** nu                       # m^nu and m^(nu+1), tabulated once
    Pn1 = m ** (nu + 1.0)
    cb = h ** nu / g1
    ca = h ** nu / g2
    for n in range(N):
        d = n - np.arange(n + 1)                                               # n - j, j = 0..n
        b = (Pn[d + 1] - Pn[d]) * cb                                           # predictor weights
        a = Pn1[d + 2] + Pn1[d] - 2.0 * Pn1[d + 1]                             # corrector weights, j >= 1
        a[0] = Pn1[n] - (n - nu) * Pn[n + 1]
        a *= ca
        yp = y0 + np.tensordot(b, F[: n + 1], axes=(0, 0))
        y[n + 1] = y0 + np.tensordot(a, F[: n + 1], axes=(0, 0)) + ca * f((n + 1) * h, yp)
        F[n + 1] = f((n + 1) * h, y[n + 1])
    return y[N]


def cn_fcd(Q0: np.ndarray, L: float, alpha: float, T: float, dt: float) -> np.ndarray:
    """Crank-Nicolson scheme for i q_t - (-d_xx)^{alpha/2} q + 2 |q|^2 q = 0 with the fractional centred
    difference (Celik & Duman 2012), whose lattice symbol is |2 sin(k h / 2) / h|^alpha, and a fixed-point
    iteration for the midpoint nonlinearity. Written independently of manakov_lab."""
    Nx = Q0.shape[-1]
    h = L / Nx
    k = 2 * np.pi * np.fft.fftfreq(Nx, d=h)
    S = np.abs(2 * np.sin(k * h / 2) / h) ** alpha
    Am = (1 - 0.5j * dt * S)
    Ap = (1 + 0.5j * dt * S)
    Q = Q0.copy()
    for _ in range(int(round(T / dt))):
        Qh = np.fft.fft(Q, axis=-1)
        Qn = Q
        for _ in range(50):
            M = 0.5 * (Q + Qn)
            NL = 1j * 2 * np.sum(np.abs(M) ** 2, axis=0)[None, :] * M
            new = np.fft.ifft((Am * Qh + dt * np.fft.fft(NL, axis=-1)) / Ap, axis=-1)
            if np.max(np.abs(new - Qn)) < 1e-13:
                Qn = new
                break
            Qn = new
        Q = Qn
    return Q


def independent() -> None:
    print("\n== independent: solvers written independently of the Manakov Lab formulations ==")
    res: dict = {}
    # (b) spatially uniform data: i D^nu q + 2 gamma |q|^2 q = i g q  ->  D^nu q = g q + 2 i gamma |q|^2 q
    print("(b) uniform data q0 = 0.8 (1, 0.6i)/|.|, gamma = 1, g = 0.1, T = 1: CaputoSolver (L1, graded) vs")
    print("    fractional Adams-Bashforth-Moulton on a uniform mesh, N = 2^13, 2^14, 2^15, Richardson-extrapolated")
    print("    with its own observed order. The error of the extrapolated reference is estimated by the difference")
    print("    between the extrapolations from (2^13, 2^14) and from (2^14, 2^15)")
    gval = 0.1
    q0 = 0.8 * np.array([1.0, 0.6j]) / math.sqrt(1.36)
    f = lambda t, y: gval * y + 2j * np.sum(np.abs(y) ** 2) * y  # noqa: E731
    rowsA = []
    for nu in (0.3, 0.6, 0.9):
        y0 = abm_caputo(f, q0, nu, 1.0, 2 ** 13)
        y1 = abm_caputo(f, q0, nu, 1.0, 2 ** 14)
        y2 = abm_caputo(f, q0, nu, 1.0, 2 ** 15)
        p_abm = math.log2(np.max(np.abs(y1 - y0)) / np.max(np.abs(y2 - y1)))
        yref = y2 + (y2 - y1) / (2 ** p_abm - 1)
        abm15_err = float(np.max(np.abs(yref - y2)))                        # error of ABM(2^15) itself
        ref_err = float(np.max(np.abs(yref - (y1 + (y1 - y0) / (2 ** p_abm - 1)))))   # of the extrapolation
        errs = []
        for N in (128, 256, 512, 1024):
            Q = np.tile(q0[:, None], (1, 4))
            s = CaputoSolver(2 * math.pi, 4, nu, ONE, ONE, lambda t: gval)
            Q = s.solve(Q, 1.0, N, r_auto(nu), 10, lambda t, Q: None)
            errs.append(float(np.max(np.abs(Q[:, 0] - yref))))
        ords = [order(errs[i], errs[i + 1], 2, 1) for i in range(3)]
        rowsA.append(dict(nu=nu, abm_order=p_abm, abm15_err=abm15_err, ref_err=ref_err,
                          ref_err_fraction=ref_err / errs[-1],
                          N=[128, 256, 512, 1024], err=errs, order=ords))
        print(f"  nu = {nu}: |L1 - ABM_extrap| = " + ", ".join(f"{e:.3e}" for e in errs)
              + f"  (N = 128..1024), orders " + ", ".join(f"{o:.2f}" for o in ords)
              + f" (expected {2 - nu:.2f}); ABM order {p_abm:.2f}; error of ABM(2^15) {abm15_err:.1e}"
              + f" ({abm15_err / errs[-1]:.1%} of the smallest difference); error of the extrapolated reference"
              + f" {ref_err:.1e} ({ref_err / errs[-1]:.1%})")
    res["uniform_caputo"] = rowsA

    # (c) space-fractional collision, alpha = 1.5 (space-collision with T = 10)
    print("(c) space-collision (alpha = 1.5, L = 160, T = 10): split-step (spectral |k|^alpha) vs Crank-Nicolson")
    print("    with the fractional centred difference, both from the same initial data, dt = 0.0025. The FCD is")
    print("    applied through its lattice symbol |2 sin(k h/2)/h|^alpha on the same periodic grid (FFT); what")
    print("    differs is the spatial operator and the time integrator, so the comparison tests both")
    rowsB = []
    history = []
    alpha, L, T, dt = 1.5, 160.0, 10.0, 0.0025
    for Nx in (1024, 2048, 4096, 8192):
        P = problem("space-collision", params=dict(Nx=Nx, T=T, dt=dt))
        sim = Simulation(P)
        Q0 = sim.initial_condition()
        ss = SplitStepSolver(L, Nx, alpha, ONE, ONE, ZERO)
        Qs = ss.solve(Q0, T, dt, 1, lambda t, Q: None)
        Qc = cn_fcd(Q0, L, alpha, T, dt)
        d = float(np.max(np.abs(Qs - Qc)))
        rowsB.append(dict(Nx=Nx, dx=L / Nx, max_diff=d, peak=float(np.max(np.abs(Qs)))))
        history.append((Qs, Qc))
    for i, r in enumerate(rowsB):
        o = "" if i == 0 else f"   order in dx {order(rowsB[i - 1]['max_diff'], r['max_diff'], rowsB[i - 1]['dx'], r['dx']):.2f}"
        print(f"  Nx = {r['Nx']:5d} (dx = {r['dx']:.4f}): max |q_split - q_CN| = {r['max_diff']:.2e}  (peak |q| {r['peak']:.3f}){o}")
    # Richardson extrapolation of the CN-FCD solutions in dx (order 2) on the coarser of the last two grids
    (Qs_c, Qc_c), (Qs_f, Qc_f) = history[-2:]
    Qx = Qc_f[:, ::2] + (Qc_f[:, ::2] - Qc_c) / 3.0
    dx_ = float(np.max(np.abs(Qs_f[:, ::2] - Qx)))
    print(f"  CN-FCD Richardson-extrapolated in dx (Nx = 4096, 8192) vs split-step: max difference {dx_:.1e}")
    res["space_collision_extrapolated_diff"] = dx_
    res["space_collision"] = rowsB
    OUT["independent"] = res


# ------------------------------------------------------------------------------------------ collision
def collision() -> None:
    print("\n== collision: periodic domain in the dynamics (space-collision, T = 25, dt = 0.01) ==")
    print("same dx = 0.15625; L = 160 (Nx = 1024, the preset) against L = 320 (Nx = 2048). Initial profiles are")
    print("computed by Petviashvili on each domain, so the difference contains every effect of the box size.")
    rows = []
    for alpha in (1.2, 1.5):
        out = {}
        for L, Nx in ((160.0, 1024), (320.0, 2048)):
            P = problem("space-collision", params=dict(L=L, Nx=Nx, alpha=alpha))
            sim = Simulation(P)
            r = sim.run()
            out[L] = (sim.x, np.asarray(r["final"]), r["diagnostics"])
        x1, F1, d1 = out[160.0]
        x2, F2, d2 = out[320.0]
        sel2 = np.abs(x2) < 80.0 - 1e-9          # points of the large grid that are on the small grid
        common = np.isin(np.round(x2[sel2], 9), np.round(x1, 9))
        F2c = F2[:, sel2][:, common]
        m1 = np.isin(np.round(x1, 9), np.round(x2[sel2][common], 9))
        F1c = F1[:, m1]
        win = np.abs(x1[m1]) <= 60.0
        dq = float(np.max(np.abs(F1c[:, win] - F2c[:, win])))
        peak = float(np.max(np.abs(F2)))
        pk1 = float(np.max(np.abs(F1)))
        rows.append(dict(alpha=alpha, max_diff_window60=dq, peak_L320=peak, peak_diff=abs(pk1 - peak)))
        print(f"  alpha = {alpha}: max |q_L160 - q_L320| on |x| <= 60 at T = 25: {dq:.1e} "
              f"(peak |q| {peak:.3f}, peak difference {abs(pk1 - peak):.1e})")
    OUT["collision"] = rows


# ------------------------------------------------------------------------------------------ alpha2limit
def alpha2limit() -> None:
    print("\n== alpha2limit: continuity as alpha -> 2^- ==")
    print("(i) Petviashvili profile (mu = 1, L = 80, Nx = 512) against the exact alpha = 2 profile sech(x);")
    print("(ii) classic-collision run as a space-fractional run with alpha < 2 against the classical run (alpha = 2)")
    x, k, _ = grid(80.0, 512)
    exact = 1.0 / np.cosh(x)
    phi2, _, _ = fractional_soliton(x, k, 2.0, 1.0)
    print(f"  alpha = 2: max |phi - sech x| = {float(np.max(np.abs(phi2 - exact))):.1e}")
    P = problem("classic-collision", exact=False, convergence=False)
    ref = np.asarray(Simulation(P).run()["final"])
    rows = []
    for alpha in (1.9, 1.95, 1.99, 1.999):
        phi, _, _ = fractional_soliton(x, k, alpha, 1.0)
        dp = float(np.max(np.abs(phi - exact)))
        fin = np.asarray(Simulation(dict(P, model="space", alpha=alpha)).run()["final"])
        dq = float(np.max(np.abs(fin - ref)))
        rows.append(dict(alpha=alpha, profile_diff=dp, field_diff=dq))
    for i, r in enumerate(rows):
        o = "" if i == 0 else (f"   ratios to previous {rows[i - 1]['profile_diff'] / r['profile_diff']:.2f}, "
                               f"{rows[i - 1]['field_diff'] / r['field_diff']:.2f} for a factor "
                               f"{(2 - rows[i - 1]['alpha']) / (2 - r['alpha']):.0f} in 2 - alpha")
        print(f"  alpha = {r['alpha']}: profile {r['profile_diff']:.2e}, classic-collision field at T = 30 "
              f"{r['field_diff']:.2e}{o}")
    OUT["alpha2limit"] = rows


SECTIONS = dict(anderson=anderson, corner=corner, domain=domain, collision=collision, mittag=mittag, alpha2=alpha2,
                alpha2limit=alpha2limit, independent=independent)


def main(argv: list) -> None:
    js = None
    names = []
    for a in argv:
        if a.startswith("--json="):
            js = a.split("=", 1)[1]
        else:
            names.append(a)
    names = names or list(SECTIONS)
    print(f"Manakov Lab {__version__} (Python port, NumPy {np.__version__}): additional verification checks")
    t0 = time.perf_counter()
    for n in names:
        SECTIONS[n]()
    print(f"\ntotal run time {time.perf_counter() - t0:.0f} s")
    if js:
        Path(js).write_text(json.dumps(dict(version=__version__, **OUT), indent=1, default=float))


if __name__ == "__main__":
    main(sys.argv[1:])
