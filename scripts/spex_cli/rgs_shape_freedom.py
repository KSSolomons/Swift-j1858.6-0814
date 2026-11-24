#!/usr/bin/env python
"""Phase C, RGS: line scan, simulations and limits with the continuum SHAPE free within the pn constraint.

The Phase C2-C5 RGS results froze the continuum shape (bb kT, Gamma, bb/pow ratio) at the pn Persistent fit for
both intervals and refitted only the level and instrument normalisations. Here, in every fit (data and fakes,
with and without a trial line) 12 nuisance parameters are refitted together with the line:
    level (all instruments), RGS2-Persistent / RGS1-Shallow / RGS2-Shallow normalisations,
    per interval (Persistent, Shallow): N_H(loc) [free], bb kT, Gamma, x = r/r0 - 1 [Gaussian pn prior],
with r = bb/pow norm ratio (r0 = SPEX pn Persistent). `--nh shared` uses one N_H for both intervals instead.
The prior (pn_shape_prior.py, run in henv) is the pn v2 likelihood (0.7-10 keV, W-stat, nuisance lines) as a
Gaussian in (kT, Gamma, ln r) per interval, N_H and level marginalised: the stand-in for a joint pn+RGS fit.
Its Persistent centre is the SPEX pn fit (the RGS baseline); Shallow is offset by the pn Shallow - Persistent
differences. ln r -> x to first order (x = e^{ln r - ln r0} - 1). The statistic is C-stat + prior chi^2.

Linear model, re-centred: mu = mu0 + sum_k p_k dmu/dtheta_k. mu0 and the derivatives (central differences, +-1
step) come from SPEX channel dumps at an expansion point PER INTERVAL. `converge` moves the expansion points to
the null fit (no line) and repeats until the fitted shape shifts are < 0.02 step (Gauss-Newton with SPEX in the
loop); `validate` checks linearity there with +-2 step and combined-shift dumps. The bb term is exactly linear in
x; N_H, kT and Gamma are not, which is why the expansion is re-centred. C-stat with a linear model is convex.

Simulations: parametric bootstrap of the joint likelihood. Truth = the null fit to the data; RGS counts Poisson;
the pn "measurement" (prior centre) redrawn from N(truth shape, pn covariance) in every fake.

Modes:  converge | validate | scan | simulate [--nsim N --seed S] | limits      (all take --nh split|shared)
Outputs: products/<obs>/rgs/spex/joint_Persistent_Shallow/fast/shape[/nh_shared]/. Run in the spex conda env.
SPEX runs are single-threaded (OpenMP segfault otherwise).
"""
from __future__ import annotations

import argparse
import copy
import csv
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_line_scan as F  # noqa: E402
import line_upper_limits as LUL  # noqa: E402

J = F.REPO / "products" / "0865600201" / "rgs" / "spex" / "joint_Persistent_Shallow"
SHAPE_DIR = J / "fast" / "shape"
DUMPS = SHAPE_DIR / "dumps"          # SPEX dumps, cached by parameter shift (shared by the --nh variants)
OUT = SHAPE_DIR                      # results; SHAPE_DIR / "nh_shared" with --nh shared
Q = ("nh", "kT", "gamma", "x")
IVS = ("Persistent", "Shallow")
IV_INST = {"Persistent": (0, 1), "Shallow": (2, 3)}   # Setup.parts order: RGS1-P, RGS2-P, RGS1-S, RGS2-S
GRID = np.round(np.arange(7.02, 27.99, 0.02), 4)
WIDTHS = (100, 1000, 3000)
NH_STEP = 6.0e-5        # 1 sigma of the shared N_H in the baseline fit (SPEX units, 1e24 cm^-2)


# ------------------------------------------------------------------------------------------------ SPEX dumps
def chan_com():
    return (J / "fast" / "chan_dump.com").read_text()


def base_values(com):
    g = lambda pat: float(re.findall(pat, com, re.M)[-1])  # noqa: E731
    return {"nh": g(r"^par 1 2 nh v ([-0-9.eE+]+)$"), "kT": g(r"^par 1 3 t v ([-0-9.eE+]+)$"),
            "gamma": g(r"^par 1 4 gamm v ([-0-9.eE+]+)$"), "r": g(r"factor ([-0-9.eE+]+)$")}


def dump_name(shift):
    s = {q: float(f"{shift.get(q, 0.0):.6g}") for q in Q}
    return "d_" + "_".join(f"{q}{s[q]:+.6g}" for q in Q)


def shifted_com(shift, name):
    """chan_dump.com (written for fast/) -> a copy run from fast/shape/dumps/ with the parameters shifted:
    nh, kT, gamma additive (physical units), x: bb/pow ratio r = r0 (1 + x). Dump written to <name>.qdp."""
    com = chan_com()
    b = base_values(com)
    s = com.replace("../../../", "../../../../").replace("../../baseline/mask", "../../../baseline/mask")
    s = s.replace("plot adum chan overwrite", f"plot adum {name} overwrite")
    lines = s.splitlines()
    i = max(k for k, ln in enumerate(lines) if ln.startswith("par 1 2 nh v"))   # the fitted N_H (sector 2 coupled)
    lines[i] = f"par 1 2 nh v {b['nh'] + shift.get('nh', 0.0):.8e}"
    s = "\n".join(lines) + "\n"
    s = re.sub(r"^par ([12]) 3 t v .*$", lambda m: f"par {m.group(1)} 3 t v {b['kT'] + shift.get('kT', 0.0):.8f}", s, flags=re.M)
    s = re.sub(r"^par ([12]) 4 gamm v .*$", lambda m: f"par {m.group(1)} 4 gamm v {b['gamma'] + shift.get('gamma', 0.0):.8f}",
               s, flags=re.M)
    s = re.sub(r"factor [-0-9.eE+]+$", f"factor {b['r'] * (1 + shift.get('x', 0.0)):.8e}", s, flags=re.M)
    return s


def ensure_dumps(shifts, ncpu=8):
    """Run SPEX for every shift whose dump is not cached yet (ncpu single-threaded runs at a time)."""
    DUMPS.mkdir(parents=True, exist_ok=True)
    todo = {}
    for sh in shifts:
        nm = dump_name(sh)
        if not (DUMPS / f"{nm}.qdp").exists():
            todo[nm] = shifted_com(sh, nm)
    if not todo:
        return
    spex90 = os.environ.get("SPEX90", str(Path.home() / "miniforge3/envs/spex/opt/spex"))
    env = dict(os.environ, SPEX90=spex90, LD_LIBRARY_PATH=f"{spex90}/lib", OMP_NUM_THREADS="1", SPEX_NCORE="1",
               OMP_STACKSIZE="128M", PATH=f"{spex90}/bin:" + os.environ.get("PATH", ""))

    def one(item):
        name, com = item
        wd = DUMPS / f"run_{name}"                 # own directory: SPEX scratch files must not collide
        wd.mkdir(exist_ok=True)
        (wd / "run.com").write_text(com.replace(f"plot adum {name}", f"plot adum ../{name}")
                                    .replace("../../../../", "../../../../../").replace("../../../baseline/mask", "../../../../baseline/mask"))
        with open(wd / "run.com") as fh:
            p = subprocess.run(["spex"], stdin=fh, cwd=wd, env=env, capture_output=True, text=True, timeout=3600)
        if not (DUMPS / f"{name}.qdp").exists():
            raise RuntimeError(f"SPEX dump {name} failed:\n{p.stdout[-2000:]}")
        for f in wd.iterdir():
            f.unlink()
        wd.rmdir()
        return name

    print(f"  running {len(todo)} SPEX dumps", flush=True)
    with ThreadPoolExecutor(ncpu) as ex:
        list(ex.map(one, todo.items()))


# -------------------------------------------------------------------------------------------- linear model
def load_prior():
    pr = json.loads((SHAPE_DIR / "pn_prior.json").read_text())
    lab, mean, cov = pr["labels"], np.array(pr["mean"]), np.array(pr["cov"])
    e = dict(zip(lab, pr["err"]))
    steps = {"nh": NH_STEP, "kT": e["Persistent kT"], "gamma": e["Persistent Gamma"], "x": e["Persistent lnr"]}
    # physical prior mean relative to the SPEX baseline (Persistent at 0) and covariance, order (iv, kT/gamma/x)
    key = {"kT": "kT", "gamma": "Gamma", "x": "lnr"}
    idx = [lab.index(f"{iv} {key[q]}") for iv in IVS for q in ("kT", "gamma", "x")]
    m, jac = [], []
    for iv in IVS:
        for q in ("kT", "gamma", "x"):
            d = mean[lab.index(f"{iv} {key[q]}")] - mean[lab.index(f"Persistent {key[q]}")]
            m.append(np.expm1(d) if q == "x" else d)
            jac.append(np.exp(d) if q == "x" else 1.0)          # dx = e^{d} d(ln r)
    jac = np.array(jac)
    cov = cov[np.ix_(idx, idx)] * np.outer(jac, jac)
    return steps, np.array(m), cov


def load_expansion():
    f = OUT / "expansion.json"
    if f.exists():
        return json.loads(f.read_text())["expansion"]
    return {iv: {q: 0.0 for q in Q} for iv in IVS}


class Model:
    def __init__(self, nh_mode="split", expansion=None):
        self.S = S = F.Setup()
        self.nh_mode = nh_mode
        self.e = expansion or load_expansion()
        self.steps, pm_phys, pcov_phys = load_prior()
        self.n = S.n_bin.astype(float)
        edges = np.cumsum([0] + [p["nbin"] for p in S.parts])
        self.sl = [slice(a, b) for a, b in zip(edges[:-1], edges[1:])]
        self.inst_of_bin = np.concatenate([np.full(p["nbin"], k) for k, p in enumerate(S.parts)])
        shifts = []
        for iv in IVS:
            shifts.append(self.e[iv])
            for q in Q:
                for k in (1, -1):
                    shifts.append(dict(self.e[iv], **{q: self.e[iv][q] + k * self.steps[q]}))
        ensure_dumps(shifts)
        src = np.zeros_like(self.n)
        d = {iv: {} for iv in IVS}
        self.ivmask = {iv: np.isin(self.inst_of_bin, IV_INST[iv]) for iv in IVS}
        for iv in IVS:
            m = self.ivmask[iv]
            src[m] = self.binned_src(self.e[iv])[m]
            for q in Q:
                up = self.binned_src(dict(self.e[iv], **{q: self.e[iv][q] + self.steps[q]}))
                dn = self.binned_src(dict(self.e[iv], **{q: self.e[iv][q] - self.steps[q]}))
                d[iv][q] = np.where(m, 0.5 * (up - dn), 0.0)
        self.src, self.d = src, d
        self.mu0 = S.bkg_bin + src
        rows, names = [src], ["level"]
        for k in (1, 2, 3):
            rows.append(np.where(self.inst_of_bin == k, src, 0.0))
            names.append(f"norm_{S.parts[k]['name'].replace(' ', '_')}")
        if nh_mode == "shared":
            if abs(self.e["Persistent"]["nh"] - self.e["Shallow"]["nh"]) > 1e-12:
                raise RuntimeError("shared N_H needs equal expansion N_H in both intervals")
            rows.append(d["Persistent"]["nh"] + d["Shallow"]["nh"])
            names.append("nh")
        for iv in IVS:
            for q in Q:
                if q == "nh" and nh_mode == "shared":
                    continue
                rows.append(d[iv][q])
                names.append(f"{iv}_{q}")
        self.Jm = np.array(rows)                  # (K, nbin): dmu per unit p (p = parameter shift / step)
        self.names, self.K = names, len(names)
        self.JJ = (self.Jm[:, None, :] * self.Jm[None, :, :]).reshape(self.K * self.K, -1)
        # prior on (kT, gamma, x) per interval, in p units relative to the expansion point
        self.pidx = np.array([names.index(f"{iv}_{q}") for iv in IVS for q in ("kT", "gamma", "x")])
        sc = np.array([self.steps[q] for iv in IVS for q in ("kT", "gamma", "x")])
        ex = np.array([self.e[iv][q] for iv in IVS for q in ("kT", "gamma", "x")])
        self.pmean = (pm_phys - ex) / sc
        self.pcov = pcov_phys / np.outer(sc, sc)
        self.picov = np.linalg.inv(self.pcov)

    def binned_src(self, shift):
        S = self.S
        dump = F.read_adum(DUMPS / f"{dump_name(shift)}.qdp")
        out = []
        for k, p in enumerate(S.parts):
            c = dump[k]
            if c.shape[0] != len(p["idx"]) or np.max(np.abs(c[:, 0] - p["chan_lam"])) > 1e-6:
                raise RuntimeError(f"dump {dump_name(shift)} channels differ from the baseline ({p['name']})")
            sel = p["binid"] >= 0
            out.append(np.bincount(p["binid"][sel], (c[:, 6] * p["fac"])[sel], p["nbin"]))
        return np.concatenate(out)

    def fit(self, n, L=None, pmean=None, p0=None, iters=60, tol=1e-7, mu0=None):
        """Minimise C(n | mu0 + p J [+ sum_l a_l L_l]) + prior chi^2 over p (and the a_l).
        L: None, (T, nbin) one line per problem, or (T, nl, nbin) several lines fitted together.
        Returns params (T, [nl+]K; line amplitudes first) and the total statistic (T,)."""
        mu0 = self.mu0 if mu0 is None else mu0
        pmean = self.pmean if pmean is None else pmean
        Jm, K = self.Jm, self.K
        if L is not None and L.ndim == 2:
            L = L[:, None, :]
        T = 1 if L is None else len(L)
        off = 0 if L is None else L.shape[1]
        P = np.zeros((T, K + off))
        if p0 is not None:
            P[:, off:] = p0
        pi = self.pidx + off

        def model(P):
            mu = mu0[None, :] + P[:, off:] @ Jm
            if L is not None:
                mu = mu + np.einsum("tl,tln->tn", P[:, :off], L)
            return mu

        def total(P, mu):
            bad = (mu <= 0).any(axis=1)
            d = P[:, pi] - pmean
            st = F.cstat(n[None, :], np.maximum(mu, 1e-300)) + np.einsum("ti,ij,tj->t", d, self.picov, d)
            return np.where(bad, np.inf, st)

        mu = model(P)
        tot = total(P, mu)
        for _ in range(iters):
            R = 1.0 - n[None, :] / mu
            W = n[None, :] / mu ** 2
            g = np.empty((T, K + off))
            H = np.empty((T, K + off, K + off))
            g[:, off:] = 2 * R @ Jm.T
            H[:, off:, off:] = (2 * W @ self.JJ.T).reshape(T, K, K)
            if L is not None:
                g[:, :off] = 2 * np.einsum("tn,tln->tl", R, L)
                WL = W[:, None, :] * L
                H[:, :off, :off] = 2 * np.einsum("tln,tmn->tlm", WL, L)
                H[:, :off, off:] = 2 * WL @ Jm.T
                H[:, off:, :off] = np.swapaxes(H[:, :off, off:], 1, 2)
            if len(pi):
                d = P[:, pi] - pmean
                g[:, pi] += 2 * d @ self.picov
                H[:, pi[:, None], pi[None, :]] += 2 * self.picov
            dg = np.sqrt(np.maximum(np.einsum("tkk->tk", H), 1e-300))
            Hs = H / dg[:, :, None] / dg[:, None, :] + 1e-12 * np.eye(K + off)
            step = -np.linalg.solve(Hs, (g / dg)[..., None])[..., 0] / dg
            lam = np.ones(T)
            ok = np.zeros(T, bool)
            for _h in range(40):
                Pn = P + lam[:, None] * step
                tn = total(Pn, model(Pn))
                ok = tn <= tot + 1e-10
                if ok.all():
                    break
                lam = np.where(ok, lam, 0.5 * lam)
            lam = np.where(ok, lam, 0.0)
            P = P + lam[:, None] * step
            mu = model(P)
            tn = total(P, mu)
            dt = tot - tn
            tot = tn
            if np.all(dt < tol):
                break
        return P, tot

    def phys(self, p):
        """p (K,) -> physical values: shape parameters as shifts from the SPEX baseline, scales as fractions."""
        out = {}
        for nm, v in zip(self.names, p):
            if nm == "nh":
                out["nh"] = self.e["Persistent"]["nh"] + v * self.steps["nh"]
            elif nm.split("_")[0] in IVS:
                iv, q = nm.split("_", 1)
                out[nm] = self.e[iv][q] + v * self.steps[q]
            else:
                out[nm] = float(v)
        return {k: float(v) for k, v in out.items()}


def null_fit(M, n=None, pmean=None):
    n = M.n if n is None else n
    P, t = M.fit(n, pmean=pmean)
    return P[0], float(t[0])


# ------------------------------------------------------------------------------------------------- modes
def mode_converge(nh_mode):
    e = load_expansion()
    hist = []
    for it in range(6):
        M = Model(nh_mode, e)
        p, t = null_fit(M)
        ph = M.phys(p)
        shape_p = np.array([v for nm, v in zip(M.names, p) if nm == "nh" or nm.split("_")[0] in IVS])
        c = float(F.cstat(M.n, M.mu0 + p @ M.Jm))
        hist.append({"iteration": it, "C": c, "total": t, "max_shape_step": float(np.max(np.abs(shape_p))), "params": ph})
        print(f"iteration {it}: C {c:.3f}  C+prior {t:.3f}  max |shape shift| {np.max(np.abs(shape_p)):.3f} step", flush=True)
        if np.max(np.abs(shape_p)) < 0.02:
            break
        e = {iv: {q: (ph["nh"] if (q == "nh" and nh_mode == "shared") else ph[f"{iv}_{q}"]) for q in Q} for iv in IVS}
        e = {iv: {q: float(f"{v:.6g}") for q, v in d.items()} for iv, d in e.items()}
    for k, v in ph.items():
        print(f"   {k:22s} {v:+.5g}")
    d = p[M.pidx] - M.pmean
    print(f"   prior pulls (sigma, diag): {np.round(d / np.sqrt(np.diag(M.pcov)), 2)}")
    (OUT / "expansion.json").write_text(json.dumps({"expansion": M.e, "nh_mode": nh_mode, "history": hist,
                                                    "null_fit": ph, "prior_pull_sigma": (d / np.sqrt(np.diag(M.pcov))).tolist()},
                                                   indent=1))


def mode_validate(M):
    S, n = M.S, M.n
    pnull, tnull = null_fit(M)
    print(f"null fit at the expansion point: C {F.cstat(n, M.mu0 + pnull @ M.Jm):.3f} (+ prior = {tnull:.3f}); "
          f"frozen baseline C {F.cstat(n, S.mu_bin):.3f} [SPEX 1234.91]")
    print("\nlinearity per interval (exact SPEX dump vs linear model; that interval's bins only, no refit):")
    print(f"  {'interval':10s} {'param':6s} {'step':>9s} {'k':>3s}  {'C exact':>9s} {'C linear':>9s} {'diff':>7s}  max|dmu|/sqrt(mu)")
    res = {}
    shifts = [dict(M.e[iv], **{q: M.e[iv][q] + k * M.steps[q]}) for iv in IVS for q in Q for k in (2, -2)]
    combo = {iv: {q: M.e[iv][q] + s * M.steps[q] for q, s in zip(Q, (1, 1, -1, 1))} for iv in IVS}
    combo2 = {iv: {q: M.e[iv][q] + s * M.steps[q] for q, s in zip(Q, (-2, 2, 2, -2))} for iv in IVS}
    ensure_dumps(shifts + list(combo.values()) + list(combo2.values()))
    for iv in IVS:
        m = M.ivmask[iv]
        for q in Q:
            for k in (1, -1, 2, -2):
                exact = S.bkg_bin + M.binned_src(dict(M.e[iv], **{q: M.e[iv][q] + k * M.steps[q]}))
                lin = M.mu0 + k * M.d[iv][q]
                ce, cl = F.cstat(n[m], exact[m]), F.cstat(n[m], lin[m])
                dev = np.max(np.abs(exact - lin)[m] / np.sqrt(np.maximum(exact[m], 1e-3)))
                res[f"{iv}_{q}_{k:+d}"] = {"C_exact": ce, "C_linear": cl, "max_dev_sigma": float(dev)}
                print(f"  {iv:10s} {q:6s} {M.steps[q]:9.3g} {k:+3d}  {ce:9.3f} {cl:9.3f} {cl - ce:+7.3f}  {dev:.4f}")
        for tag, cb, sg in (("combo +1+1-1+1", combo, (1, 1, -1, 1)), ("combo -2+2+2-2", combo2, (-2, 2, 2, -2))):
            exact = S.bkg_bin + M.binned_src(cb[iv])
            lin = M.mu0 + sum(s * M.d[iv][q] for q, s in zip(Q, sg))
            ce, cl = F.cstat(n[m], exact[m]), F.cstat(n[m], lin[m])
            dev = np.max(np.abs(exact - lin)[m] / np.sqrt(np.maximum(exact[m], 1e-3)))
            res[f"{iv}_{tag}"] = {"C_exact": ce, "C_linear": cl, "max_dev_sigma": float(dev)}
            print(f"  {iv:10s} {tag:20s}      {ce:9.3f} {cl:9.3f} {cl - ce:+7.3f}  {dev:.4f}")
    # with no nuisance parameters, the line fits must reproduce the frozen fast scan (fast_line_scan.fit_norms)
    T = S.templates(GRID[::50], 1000)
    _, c_old = F.fit_norms(n, S.mu_bin, T)
    M0 = copy.copy(M)
    M0.Jm, M0.K, M0.JJ = np.zeros((0, len(n))), 0, np.zeros((0, len(n)))
    M0.pidx, M0.pmean, M0.picov = np.array([], int), np.zeros(0), np.zeros((0, 0))
    _, c_new = M0.fit(n, L=T, mu0=S.mu_bin)
    print(f"\nfrozen-continuum check (fit_norms vs this Newton with no nuisance): max |dC| {np.max(np.abs(c_new - c_old)):.2e}")
    # the profiled line fit is a true minimum: compare with a brute-force refit started elsewhere
    T1 = S.templates([25.86, 17.05, 13.7], 3000)
    P1, t1 = M.fit(n, L=T1, p0=pnull)
    P2, t2 = M.fit(n, L=T1, p0=pnull + 0.5)
    print(f"line fits from two starting points: |dC| max {np.max(np.abs(t1 - t2)):.2e}")
    (OUT / "validate.json").write_text(json.dumps(res, indent=1))


def scan_all(M, n, pnull, tnull, pmean=None, Ts=None, chunk=350):
    """Delta C (null - line, both profiled) and line amplitude for all widths on GRID."""
    out = {}
    for v in WIDTHS:
        T = Ts[v]
        dcs, amps = [], []
        for i in range(0, len(T), chunk):
            P, t = M.fit(n, L=T[i:i + chunk], pmean=pmean, p0=pnull)
            dcs.append(tnull - t)
            amps.append(P[:, 0])
        out[v] = (np.concatenate(dcs), np.concatenate(amps))
    return out


def edge_flags():
    ef = {round(float(r["lambda_A"]), 3): int(r["near_mask_edge"]) for r in csv.DictReader(open(J / "scan" / "scan_100kms.csv"))}
    return np.array([ef.get(round(float(x), 3), 0) for x in GRID], bool)


def mode_scan(M):
    pnull, tnull = null_fit(M)
    c_null = F.cstat(M.n, M.mu0 + pnull @ M.Jm)
    c_frozen = F.cstat(M.n, M.S.mu_bin)
    print(f"null fit: C {c_null:.2f} + prior {tnull - c_null:.2f} = {tnull:.2f}   (frozen-shape baseline C {c_frozen:.2f})")
    Ts = {v: M.S.templates(GRID, v) for v in WIDTHS}
    res = scan_all(M, M.n, pnull, tnull, Ts=Ts)
    edge = edge_flags()
    summary = {"null": {"C": float(c_null), "total": tnull, "params": M.phys(pnull), "C_frozen": float(c_frozen)}, "peaks": []}
    for v in WIDTHS:
        dc, a = res[v]
        np.savetxt(OUT / f"fast_scan_{v}kms.csv", np.c_[GRID, dc, a], delimiter=",", header="lambda_A,dC,amp", comments="")
        old = np.genfromtxt(J / "fast" / f"fast_scan_{v}kms.csv", delimiter=",", names=True)
        for sg, m in (("em", a > 0), ("abs", a < 0)):
            for tag, mm in (("", m), ("_noedge", m & ~edge)):
                i = np.argmax(np.where(mm, dc, -np.inf))
                mo = (old["amp"] > 0) if sg == "em" else (old["amp"] < 0)
                if tag:
                    mo &= ~edge
                io = np.argmax(np.where(mo, old["dC"], -np.inf))
                summary["peaks"].append({"width": v, "sign": sg + tag, "lambda_A": float(GRID[i]), "dC": float(dc[i]),
                                         "frozen_lambda_A": float(old["lambda_A"][io]), "frozen_dC": float(old["dC"][io])})
                print(f"{v:5d} km/s {sg + tag:10s}: free-shape peak dC {dc[i]:6.2f} at {GRID[i]:6.2f} A | "
                      f"frozen {old['dC'][io]:6.2f} at {old['lambda_A'][io]:6.2f} A")
        dd = dc - old["dC"]
        print(f"          dC(free) - dC(frozen) over the grid: median {np.median(dd):+.2f}, 5/95% "
              f"{np.percentile(dd, 5):+.2f} / {np.percentile(dd, 95):+.2f}, at 25.86 A {dd[np.argmin(np.abs(GRID - 25.86))]:+.2f}")
    (OUT / "scan_summary.json").write_text(json.dumps(summary, indent=1))


def mode_simulate(M, nsim, seed, save_dir=None):
    dest = Path(save_dir) if save_dir else OUT     # e.g. on the home disk: the USB data drive can drop out
    dest.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    pnull, _ = null_fit(M)
    truth = M.mu0 + pnull @ M.Jm
    Ts = {v: M.S.templates(GRID, v) for v in WIDTHS}
    edge = edge_flags()
    Lp = np.linalg.cholesky(M.pcov)
    out = []
    for i in range(nsim):
        n = rng.poisson(truth).astype(float)
        pm = pnull[M.pidx] + Lp @ rng.standard_normal(len(M.pidx))      # this fake's pn measurement
        p_, t_ = null_fit(M, n, pm)
        res = scan_all(M, n, p_, t_, pmean=pm, Ts=Ts)
        rec = {"null_C": float(F.cstat(n, M.mu0 + p_ @ M.Jm)), "null_total": t_}
        for v, (dc, a) in res.items():
            for sgn, m0 in (("em", a > 0), ("abs", a < 0)):
                for tag, m in (("", m0), ("_noedge", m0 & ~edge)):
                    x = np.sort(dc[m])[::-1] if m.any() else np.zeros(3)
                    x = np.r_[x, np.zeros(3)]
                    rec[f"{v}_{sgn}{tag}"] = [float(x[0]), float(x[1]), float(x[2]),
                                              int((dc[m] >= 9).sum()), int((dc[m] >= 16).sum())]
        out.append(rec)
        if (i + 1) % 25 == 0:
            print(f"  seed {seed}: {i + 1} simulations", flush=True)
            (dest / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))
    (dest / f"sims_seed{seed}_n{nsim}.json").write_text(json.dumps(out))


def profile_interval(M, t, pnull, n=None, dchi=LUL.DCHI):
    """Best amplitude of template t and its interval (statistic + dchi, nuisance parameters profiled).
    The negative end stops at the mu > 0 boundary. Returns (a_best, a_lo, a_hi, stat_best, lo_at_boundary)."""
    n = M.n if n is None else n
    P, tb = M.fit(n, L=t[None, :], p0=pnull)
    a_best, t_best = float(P[0, 0]), float(tb[0])

    def prof(a):                      # profiled statistic at fixed line amplitude a, minus the interval level
        _, tt = M.fit(n, mu0=M.mu0 + a * t, p0=P[0, 1:])
        return float(tt[0]) - (t_best + dchi)
    step = max(abs(a_best), 1e-4)
    hi = a_best + step
    while prof(hi) < 0:
        step *= 2
        hi = a_best + step
    a_hi = brentq(prof, a_best, hi, xtol=1e-7 * step)
    with np.errstate(divide="ignore"):
        a_min = np.max(np.where(t > 0, -M.mu0 / t, -np.inf)) * 0.98   # keep mu > 0 with room for the refit
    step = max(abs(a_best), 1e-4)
    lo = max(a_best - step, a_min)
    while lo > a_min and prof(lo) < 0:
        step *= 2
        lo = max(a_best - step, a_min)
    bound = prof(lo) < 0
    a_lo = lo if bound else brentq(prof, lo, a_best, xtol=1e-7 * step)
    return a_best, a_lo, a_hi, t_best, bool(bound)


def mode_limits(M):
    """90% EW ranges (Delta C = 2.706, nuisance parameters profiled) at the plan section-1 lines."""
    S, n = M.S, M.n
    pnull, tnull = null_fit(M)
    old = {(r["line"], r["fwhm_kms"]): r for r in json.loads((J / "fast" / "line_upper_limits.json").read_text())}
    out = []
    print(f"{'line':15s} {'lam':>6s} {'FWHM':>5s} {'RGS':>9s} | {'best EW':>8s} {'dC':>5s} | {'90% range (mA)':>18s} | "
          f"{'frozen-shape range':>18s}")
    for name, lam in LUL.LINES:
        for v in (100, 1000):
            t = S.templates([lam], v)[0]
            if t.max() <= 0:
                continue
            cov, mA, _ = LUL.ew_factor(S, lam, v, t, M.inst_of_bin)
            a_best, a_abs, a_em, t_best, bound = profile_interval(M, t, pnull)
            o = old.get((name, v), {})
            rec = {"line": name, "lambda_A": lam, "fwhm_kms": v, "covered_by": "+".join(cov),
                   "best_ew_mA": a_best * mA, "dC_best": tnull - t_best,
                   "ew90_emission_mA": a_em * mA, "ew90_absorption_mA": a_abs * mA, "absorption_at_boundary": bool(bound),
                   "frozen_best_ew_mA": o.get("best_ew_mA"), "frozen_dC_best": o.get("dC_best"),
                   "frozen_ew90": [o.get("ew90_absorption_mA"), o.get("ew90_emission_mA")]}
            out.append(rec)
            print(f"{name:15s} {lam:6.2f} {v:5d} {'+'.join(cov):>9s} | {a_best * mA:+8.1f} {tnull - t_best:5.2f} | "
                  f"{a_abs * mA:+8.1f} … {a_em * mA:+7.1f} | {o.get('ew90_absorption_mA', np.nan):+8.1f} … "
                  f"{o.get('ew90_emission_mA', np.nan):+7.1f}")
    (OUT / "line_upper_limits.json").write_text(json.dumps(out, indent=1))


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["converge", "validate", "scan", "simulate", "limits"])
    ap.add_argument("--nsim", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--save-dir", default=None, help="simulate: write the sims here instead (copy them to the output dir after)")
    ap.add_argument("--nh", choices=["split", "shared"], default="split",
                    help="N_H(loc) per interval (default) or one shared value as in the frozen baseline")
    args = ap.parse_args()
    if args.nh == "shared":
        OUT = SHAPE_DIR / "nh_shared"
        OUT.mkdir(parents=True, exist_ok=True)
    if args.mode == "converge":
        mode_converge(args.nh)
        return
    if not (OUT / "expansion.json").exists():
        raise SystemExit(f"run `converge --nh {args.nh}` first")
    M = Model(args.nh)
    print("nuisance parameters:", ", ".join(M.names))
    {"validate": lambda: mode_validate(M), "scan": lambda: mode_scan(M),
     "simulate": lambda: mode_simulate(M, args.nsim, args.seed, args.save_dir), "limits": lambda: mode_limits(M)}[args.mode]()


if __name__ == "__main__":
    main()
