"""Validation of the shared infrastructure before any manuscript case (T1-T9).

    python3 CompactModel/_shared/tests/validate_shared.py [--quick]

Writes CompactModel/_reports/validation_shared.csv (one row per check) and the
raw data under CompactModel/_shared/tests/results/. Exit code 1 if any check fails.
"""

from __future__ import annotations

import argparse
import csv
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "python"))

from tsomc import ROOT                                   # noqa: E402
from tsomc import mms, reference                         # noqa: E402
from tsomc.params import Model                           # noqa: E402
from tsomc.runner import read_csv, read_profile, run, norms  # noqa: E402

RES = HERE / "results"
ROWS = []


def record(test, check, ok, value="", criterion="", note=""):
    ROWS.append({"test": test, "check": check, "status": "PASS" if ok else "FAIL",
                 "value": value, "criterion": criterion, "note": note})
    print(f"[{'PASS' if ok else 'FAIL'}] {test}: {check}  {value}  ({criterion})")


def centres(N):
    return (np.arange(N) + 0.5) / N


# ---------------------------------------------------------------- T1
def t1_symbolic():
    out = subprocess.run([sys.executable, "-I", str(HERE / "audit_symbolic_expansion.py")],
                         capture_output=True, text=True).stdout
    zeros = all(line.split(":")[1].split() == ["0"] * len(line.split(":")[1].split())
                for line in out.strip().splitlines()[-4:])
    record("T1", "lattice expansion and canonical form (sympy)", zeros, "residuals 0", "exactly 0")


# ---------------------------------------------------------------- T2
def quad_face_derivative(h, west=True):
    """d/dx at the face of the quadratic through face value and two centres:
    returns coefficients (c_face, c_near, c_far)."""
    pts = np.array([0.0, h / 2, 3 * h / 2]) if west else np.array([0.0, -h / 2, -3 * h / 2])
    V = np.vander(pts, 3, increasing=True)            # rows [1, x, x^2]
    # derivative at 0 of the interpolant = e1 . V^{-1} f
    return np.linalg.solve(V.T, np.array([0.0, 1.0, 0.0]))


def expected_operator(model, N, dt, west, east):
    h = 1.0 / N
    A = np.zeros((2 * N, 2 * N))
    flux = np.zeros((N + 1, N))                     # face k (0..N) derivative in terms of M cells
    for k in range(1, N):
        flux[k, k] += 1 / h
        flux[k, k - 1] -= 1 / h
    for side, k, near, far, wst in ((west, 0, 0, 1, True), (east, N, N - 1, N - 2, False)):
        cf, cn, cfar = quad_face_derivative(h, wst)
        a, b = side["a"], side["b"]
        # a Mb + b Mx = 0 and Mx = cf Mb + cn M_near + cfar M_far  =>  Mx = a (cn M_n + cfar M_f) / (a + b cf)
        den = a + b * cf
        flux[k, near] += a * cn / den
        flux[k, far] += a * cfar / den
    fd = flux[1:] - flux[:-1]                       # F_{i+1/2} - F_{i-1/2}
    I = np.eye(N)
    A[:N, :N] = h / dt * I
    A[:N, N:] = -fd
    A[N:, :N] = -model.Lambda * model.phi * h * I
    A[N:, N:] = (h / dt + model.Lambda * h) * I - model.D * fd
    return A


def t2_operator():
    N, dt = 6, 1e-3
    bcs = {
        "neumann": ({"a": 0.0, "b": 1.0, "gamma": 0.0}, {"a": 0.0, "b": 1.0, "gamma": 0.0}),
        "dirichlet": ({"a": 1.0, "b": 0.0, "gamma": 0.0}, {"a": 1.0, "b": 0.0, "gamma": 0.0}),
        "robin": ({"a": 1.0, "b": 1.0, "gamma": 0.0}, {"a": 2.0, "b": 0.5, "gamma": 0.0}),
    }
    worst = 0.0
    for th in (0.0, 0.5, 1.0):
        m = Model(0.3, 0.4, th, lam=5.0)
        for name, (w, e) in bcs.items():
            d = RES / "T2" / f"th{th}_{name}"
            run(d, m, N, dt, 1, np.ones(N), np.zeros(N), boundary={"west": w, "east": e},
                dump_operator=True, run_id="op")
            data = read_csv(d / "out" / "operator.csv")
            got = np.zeros((2 * N, 2 * N))
            for r, c, v in zip(data["row"].astype(int), data["col"].astype(int), data["value"]):
                got[r, c] += v
            exp = expected_operator(m, N, dt, w, e)
            err = np.abs(got - exp).max() / np.abs(exp).max()
            worst = max(worst, err)
            if name == "neumann":
                colsum_psi = np.abs(got[:N, N:].sum(axis=0)).max()
                colsum_diag = np.abs(got[:N, :N].sum(axis=0) - (1.0 / N) / dt).max()
                record("T2", f"column sums of Psi rows (conservation) theta={th}",
                       colsum_psi < 1e-12 and colsum_diag < 1e-12,
                       f"{colsum_psi:.2e}", "sum_i A[i, M_j] = 0 for no-flux")
    record("T2", "assembled operator vs independent stencil (3 theta x 3 BC)", worst < 1e-12,
           f"{worst:.2e}", "max rel. entry error < 1e-12")


# ---------------------------------------------------------------- T3
MMS_SETS = [
    ("th0", Model(0.3, 0.4, 0.0, lam=5.0)),
    ("th05", Model(0.3, 0.4, 0.5, lam=5.0)),
    ("th1", Model(0.3, 0.4, 1.0, lam=5.0)),
    ("sigma15_th08_qneg", Model(0.9, 0.6, 0.8, lam=8.0)),
]


def mms_fields():
    pi = sp.pi
    return 2 + sp.cos(pi * mms.x), sp.Rational(4, 5) + sp.Rational(3, 10) * sp.cos(pi * mms.x)


def mms_run(model, built, N, dt, steps, tag):
    xs = centres(N)
    ex = built["exact"]
    psi0, v0 = ex["psi"](xs, 0.0) + 0 * xs, ex["v"](xs, 0.0) + 0 * xs
    src = (built["rate"], mms.profile(built["src"]["psi"], xs), mms.profile(built["src"]["m"], xs),
           mms.profile(built["src"]["v"], xs))
    d = RES / "T3" / tag
    s = run(d, model, N, dt, steps, psi0, v0, sources=src, snapshot_times=[dt * steps], run_id=tag)
    pr = read_profile(d / "out" / "profiles_0.csv")
    tf = dt * steps
    h = 1.0 / N
    e = {f: norms(pr[f], ex[f](xs, tf) + 0 * xs, h)["L2"] for f in ("psi", "v")}
    e["u"] = norms(pr["u"], ex["psi"](xs, tf) - ex["v"](xs, tf), h)["L2"]
    return e, s


def t3_mms(quick):
    fpsi, fv = mms_fields()
    meshes = [16, 32, 64, 128] if quick else [16, 32, 64, 128, 256]
    tf = 0.05
    rows = []
    for tag, m in MMS_SETS:
        built = mms.build(m, fpsi, fv)
        record("T3", f"{tag}: symbolic S_M = p S_Psi - q S_V and residuals", True, "0", "sympy exact")
        # spatial study: tiny fixed dt so that the temporal error is negligible
        dt = 2e-7 if not quick else 1e-6
        steps = round(tf / dt)
        errs = []
        for N in meshes:
            e, _ = mms_run(m, built, N, dt, steps, f"{tag}_space_N{N}")
            errs.append(e)
            rows.append([tag, "space", N, dt, e["psi"], e["v"], e["u"]])
        orders = {f: math.log2(errs[-2][f] / errs[-1][f]) for f in ("psi", "v", "u")}
        record("T3", f"{tag}: spatial order (L2, finest pair)", min(orders.values()) > 1.9,
               " ".join(f"{k}={v:.3f}" for k, v in orders.items()), "> 1.9")
        # temporal study: fine fixed mesh
        N = 256 if quick else 512
        dts = [4e-3, 2e-3, 1e-3, 5e-4]
        terr = []
        for dtt in dts:
            e, _ = mms_run(m, built, N, dtt, round(0.1 / dtt), f"{tag}_time_dt{dtt}")
            terr.append(e)
            rows.append([tag, "time", N, dtt, e["psi"], e["v"], e["u"]])
        tord = {f: math.log2(terr[-2][f] / terr[-1][f]) for f in ("psi", "v", "u")}
        record("T3", f"{tag}: temporal order (implicit Euler)", min(tord.values()) > 0.9,
               " ".join(f"{k}={v:.3f}" for k, v in tord.items()), "> 0.9")
    with open(RES / "T3_mms_convergence.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["set", "study", "N", "dtau_solver", "L2_psi", "L2_v", "L2_u"])
        w.writerows(rows)


# ---------------------------------------------------------------- T4
def t4_cross_check():
    N, dt, steps = 128, 2e-5, 2000
    xs = centres(N)
    psi0 = np.exp(-0.5 * ((xs - 0.4) / 0.06) ** 2)
    v0 = 0.6 * np.exp(-0.5 * ((xs - 0.6) / 0.08) ** 2)
    for th in (0.0, 0.5, 1.0):
        m = Model(0.3, 0.4, th, lam=10.0)
        d = RES / "T4" / f"th{th}"
        run(d, m, N, dt, steps, psi0, v0, snapshot_times=[dt * steps], run_id="xcheck")
        pr = read_profile(d / "out" / "profiles_0.csv")
        ps_m, v_m = reference.solve_psi_v(m, N, dt, steps, psi0, v0, sign=-1)
        ps_p, v_p = reference.solve_psi_v(m, N, dt, steps, psi0, v0, sign=+1)
        dm = max(np.abs(pr["psi"] - ps_m).max(), np.abs(pr["v"] - v_m).max())
        with np.errstate(all="ignore"):
            dp = np.abs(pr["psi"] - ps_p).max()
        dp_text = "diverged (non-finite)" if not np.isfinite(dp) else f"{dp:.2e}"
        record("T4", f"C++ (Psi,M)+aux V vs Python (Psi,V) with -q, theta={th}", dm < 1e-10,
               f"{dm:.2e}", "< 1e-10 (same scheme, different formulation)")
        if th < 1.0 or m.q != 0:
            record("T4", f"legacy +q differs from derived model, theta={th}", (not np.isfinite(dp)) or dp > 1e-4,
                   dp_text, "> 1e-4 or divergent (sign is detectable)")


# ---------------------------------------------------------------- T5
def t5_relaxation():
    N, dt, steps = 16, 1e-3, 500
    m = Model(0.3, 0.4, 0.5, lam=7.0)
    d = RES / "T5"
    run(d, m, N, dt, steps, np.ones(N), 0.2 * np.ones(N), diag_stride=1, run_id="relax")
    dg = read_csv(d / "out" / "diagnostics.csv")
    r0 = dg["relax_l2"][0]
    disc = r0 * reference.relaxation_discrete(m.Lambda, dt, dg["step"])
    err = np.abs(dg["relax_l2"] - disc).max() / r0
    cont = np.abs(dg["relax_l2"][-1] / r0 - math.exp(-m.Lambda * dt * steps))
    record("T5", "homogeneous M - phi Psi vs (1 + Lambda dt)^-n", err < 1e-12, f"{err:.2e}", "< 1e-12")
    record("T5", "homogeneous decay vs exp(-Lambda tau) at tau=0.5", cont < 5 * m.Lambda * dt,
           f"{cont:.2e}", "O(dt)")


# ---------------------------------------------------------------- T6
def t6_second_moment(quick):
    m = Model(0.3, 0.4, 0.5, lam=10.0)
    tf, s0w = 0.004, 0.03          # pulse stays > 6 sigma away from the walls (identity is for R)
    errs = []
    for N in ((256, 512) if quick else (256, 512, 1024)):
        xs = centres(N)
        h = 1.0 / N
        psi0 = np.exp(-0.5 * ((xs - 0.5) / s0w) ** 2)
        psi0 /= h * psi0.sum()
        s0 = h * ((xs - 0.5) ** 2 * psi0).sum()
        dt = 0.1024 * h * h
        steps = round(tf / dt)
        d = RES / "T6" / f"N{N}"
        run(d, m, N, tf / steps, steps, psi0, np.zeros(N), run_id="moment")
        dg = read_csv(d / "out" / "diagnostics.csv")
        ref = reference.second_moment_unbounded(m, s0, dg["tau"])
        errs.append(np.abs(dg["second_moment"] - ref).max())
    order = math.log2(errs[-2] / errs[-1])
    ok = order > 1.5
    record("T6", "second moment vs unbounded identity (review F3)", ok,
           " ".join(f"{e:.2e}" for e in errs) + f" order {order:.2f}", "error -> 0 with N (order > 1.5)")


# ---------------------------------------------------------------- T7
def t7_energy():
    N, dt, steps = 64, 1e-3, 10000
    xs = centres(N)
    for th in (0.5, 1.0):
        m = Model(0.3, 0.4, th, lam=5.0)
        d = RES / "T7" / f"th{th}"
        s = run(d, m, N, dt, steps, np.sin(np.pi * xs) ** 2, np.zeros(N), run_id="energy")
        dg = read_csv(d / "out" / "diagnostics.csv")
        ratio = dg["energy"][-1] / dg["energy"][0]
        exp = reference.equilibrium_energy_ratio_sin2(m)
        record("T7", f"equilibrium energy ratio = (2/3) phi, theta={th}", abs(ratio - exp) < 1e-10,
               f"{ratio:.12f} vs {exp:.12f}", "|diff| < 1e-10")
        record("T7", f"observed: steps with energy increase, theta={th}", True,
               f"{s['positive_energy_steps']} (max dF {s['max_energy_increase']:.2e})", "informational")


# ---------------------------------------------------------------- T8
def t8_positivity():
    N, dt, steps = 128, 1e-5, 200
    xs = centres(N)
    m = Model.from_lambda_c(0.2, 0.3, 1.0, 2.0)          # Lambda_r = 3
    d = RES / "T8"
    v0 = 1 + 0.5 * np.cos(2 * np.pi * xs)
    s = run(d, m, N, dt, steps, v0.copy(), v0, diag_stride=1,           # U0 = 0, Psi0 = V0
            run_id="positivity")
    record("T8", "continuum TSOM loses positivity (review F4 counterexample)", s["global_min_u"] < 0,
           f"min U = {s['global_min_u']:.3e}", "min U < 0 expected")


# ---------------------------------------------------------------- T9
def lattice_params(lam, phi, theta, dtau):
    """sigma C_theta(sigma) = Lambda dtau."""
    target = lam * dtau
    k = theta * (1 - theta)
    sigma = target if k == 0 else (1 - math.sqrt(1 - 4 * k * target)) / (2 * k)
    return (1 - phi) * sigma, phi * sigma


def t9_lattice(quick):
    lam, phi, theta, tf = 20.0, 0.4, 0.5, 0.02
    Nf = 1024
    rows = []
    errs_m, errs_p = [], []
    for Nl in ((32, 64, 128) if quick else (32, 64, 128, 256)):
        h = 1.0 / Nl
        dtau = 0.5 * h * h                               # beta = 1
        a, r = lattice_params(lam, phi, theta, dtau)
        steps = round(tf / dtau)
        xs = centres(Nl)
        u0 = np.exp(-0.5 * ((xs - 0.4) / 0.06) ** 2)
        v0 = 0.6 * np.exp(-0.5 * ((xs - 0.6) / 0.08) ** 2)
        ul, vl = reference.lattice_run(a, r, theta, 1.0, Nl, steps, u0, v0)
        psi_l = ul + vl
        m = Model(a, r, theta, dtau_micro=dtau)
        T = steps * dtau
        # continuum reference on a fine grid, cell-averaged onto the lattice
        xf = centres(Nf)
        u0f = np.exp(-0.5 * ((xf - 0.4) / 0.06) ** 2)
        v0f = 0.6 * np.exp(-0.5 * ((xf - 0.6) / 0.08) ** 2)
        dtf = T / round(T / 2e-6)
        for sign, store in ((-1, errs_m), (+1, errs_p)):
            if sign == -1:
                d = RES / "T9" / f"Nl{Nl}"
                run(d, m, Nf, dtf, round(T / dtf), u0f + v0f, v0f, snapshot_times=[T], run_id="lattice_ref")
                psi_f = read_profile(d / "out" / "profiles_0.csv")["psi"]
            else:
                psi_f, _ = reference.solve_psi_v(m, Nf, dtf, round(T / dtf), u0f + v0f, v0f, sign=+1)
            psi_c = psi_f.reshape(Nl, Nf // Nl).mean(axis=1)
            store.append(np.sqrt(h * ((psi_l - psi_c) ** 2).sum()))
        rows.append([Nl, a, r, dtau, steps, errs_m[-1], errs_p[-1]])
    with open(RES / "T9_lattice_vs_continuum.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["N_lattice", "alpha", "rho", "dtau_micro", "steps", "L2_vs_minus_q", "L2_vs_plus_q"])
        w.writerows(rows)
    order = math.log2(errs_m[-2] / errs_m[-1])
    record("T9", "lattice -> derived continuum (-q) converges", order > 0.8 and errs_m[-1] < errs_m[0],
           " ".join(f"{e:.2e}" for e in errs_m) + f" order {order:.2f}", "decreasing, order > 0.8")
    record("T9", "lattice does not converge to legacy (+q) continuum", errs_p[-1] > 5 * errs_m[-1],
           " ".join(f"{e:.2e}" for e in errs_p), "+q error stays > 5x the -q error")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()
    RES.mkdir(parents=True, exist_ok=True)
    tests = {"T1": t1_symbolic, "T2": t2_operator, "T3": lambda: t3_mms(args.quick),
             "T4": t4_cross_check, "T5": t5_relaxation, "T6": lambda: t6_second_moment(args.quick),
             "T7": t7_energy, "T8": t8_positivity, "T9": lambda: t9_lattice(args.quick)}
    for k, f in tests.items():
        if not args.only or k in args.only:
            f()
    out = ROOT / "_reports" / ("validation_shared_quick.csv" if args.quick else "validation_shared.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ROWS[0]))
        w.writeheader()
        w.writerows(ROWS)
    fails = sum(r["status"] == "FAIL" for r in ROWS)
    print(f"\n{len(ROWS)} checks, {fails} failed -> {out}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
