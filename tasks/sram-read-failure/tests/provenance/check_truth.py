#!/usr/bin/env python3
"""Consistency checks behind the reference values.

1. Verifier model against the reference model: V_Q, V_M and the read-access margin of random mismatch vectors,
   computed by tests/test_sram_read.py (scalar Brent solves, per-cell leakage, DOP853 on both lines) and by
   reference_bounds.py (vectorised Newton, summed leakage, batch DOP853).
2. Time integration: the verifier's DOP853 margin against a fixed-step RK4 with 20000 steps.
3. Exactness of the reduction: plain Monte Carlo over every mismatch variable (each unselected leakage factor
   drawn separately, offset drawn per device) on a version of each case with a larger resolution margin, so that
   the nominal differential at the middle sense time sits 1.5 offset sigmas above it (probability near 0.2),
   against the reduced reference computation of the same modified case.
4. Discretisation of the reference: every probability recomputed with Gauss-Legendre order 8, and with 61 S_same nodes;
   the change in equivalent sigma must stay below 0.002.
"""
import copy
import json
import math
import os
import sys

import numpy as np
from scipy.special import ndtri

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
import reference_bounds as rb  # noqa: E402
import test_sram_read as tv  # noqa: E402


def load_cases():
    out = {}
    for fn in ("public.json", "heldout.json"):
        out.update(json.load(open(os.path.join(HERE, "..", "verification", fn)))["columns"])
    return out


def dp_from(c, za, zp, unsel, sa, pu=0.0, pd1=0.0):
    return {"selected_cell": {"access_0": float(za), "pull_down_0": float(zp), "pull_up_1": float(pu), "pull_down_1": float(pd1)},
            "unselected_access": [float(v) for v in unsel], "sense_amplifier": [float(v) for v in sa]}


def check_models(name, c, rng):
    R = rb.Ref(c)
    V = tv._Col(c)
    worst = 0.0
    for _ in range(20):
        za, zp, zu, zd = rng.normal(0, 2, 4)
        a = float(R.vq(R.VDD, za, zp))
        b = V.vq(V.VDD, za, zp)
        worst = max(worst, abs(a - b))
        a = float(R.vm(zu, zd))
        b = V.vm(zu, zd)
        worst = max(worst, abs(a - b))
    print(f"{name}: V_Q and V_M, verifier vs reference, max |diff| = {worst:.2e} V")
    worst = 0.0
    for t in c["sense_times_ns"][:2]:
        for _ in range(3):
            za, zp = rng.normal(0, 1.5, 2)
            unsel = rng.normal(0, 1, R.N - 1)
            sa = rng.normal(0, 1, len(R.cm))
            m_v = V.access_margin(dp_from(c, za, zp, unsel, sa), t)
            s = np.exp(-R.a * unsel)
            Ss, So = float(s[R.same_mask].sum()), float(s[~R.same_mask].sum())
            vd = R.vd_batch(np.array([za]), np.array([zp]), np.array([Ss]), [t])[0, 0]
            vr = float(R.VR(np.array([So]), t * 1e-9)[0])
            m_r = vr - vd - R.Vres - R.sD * float(np.sum(R.cm * R.sm * sa))
            worst = max(worst, abs(m_v - m_r))
    print(f"{name}: read-access margin, verifier (per cell) vs reference (summed), max |diff| = {worst:.2e} V")
    return worst


def check_rk4(name, c, rng):
    V = tv._Col(c)
    t = c["sense_times_ns"][1]
    za, zp = 1.0, 0.5
    unsel = rng.normal(0, 1, len(c["stored_bits"]) - 1)
    sa = np.zeros(len(c["sense_amplifier"]["coefficients"]))
    m = V.access_margin(dp_from(c, za, zp, unsel, sa), t)
    steps = 20000
    dt = t * 1e-9 / steps

    # the leakage factors are fixed during one read, so they are summed once
    s = np.exp(-V.s["access"] * np.asarray(unsel) / (V.n * V.vt))
    mask = np.array([V.bits[j] == V.bits[V.i] for j in V.others])
    Ss, So = s[mask].sum(), s[~mask].sum()

    def h(v):
        return V.IS * math.exp((-V.vn + V.eta * v) / (V.n * V.vt)) * (1 - math.exp(-v / V.vt))

    def g(y):
        vd, vr = y
        return np.array([-(V.icell(vd, za, zp) + Ss * h(vd)) / V.C, -So * h(vr) / V.C])
    y = np.array([V.VDD, V.VDD])
    for _ in range(steps):
        k1 = g(y); k2 = g(y + 0.5 * dt * k1); k3 = g(y + 0.5 * dt * k2); k4 = g(y + dt * k3)
        y = y + dt * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    m_rk = y[1] - y[0] - V.Vres
    print(f"{name}: DOP853 vs RK4 (20000 steps) margin difference {abs(m - m_rk):.2e} V")
    return abs(m - m_rk)


def check_mc(name, c, rng, M=40000):
    c2 = copy.deepcopy(c)
    R0 = rb.Ref(c2)
    # choose a resolution margin that brings the middle read-access probability near 1e-2
    t = c2["sense_times_ns"][1]
    vd0 = R0.vd_batch(np.zeros(1), np.zeros(1), np.array([float(R0.Ns)]), [t])[0, 0]
    vr0 = float(R0.VR(np.array([float(R0.No)]), t * 1e-9)[0])
    c2["resolution_margin_V"] = float(vr0 - vd0 - 1.5 * R0.so)
    c2["sense_times_ns"] = [t]
    R = rb.Ref(c2)
    p_ref = rb.access_probability(R)[0]
    za = rng.normal(size=M)
    zp = rng.normal(size=M)
    unsel = rng.normal(size=(M, R.N - 1))
    sa = rng.normal(size=(M, len(R.cm)))
    s = np.exp(-R.a * unsel)
    Ss = s[:, R.same_mask].sum(1)
    So = s[:, ~R.same_mask].sum(1)
    vd = R.vd_batch(za, zp, Ss, [t])[:, 0]
    vr = R.VR(So, t * 1e-9)
    vos = sa @ (R.cm * R.sm)
    fail = (vr - vd) < R.Vres + R.sD * vos
    p = fail.mean()
    se = math.sqrt(p * (1 - p) / M)
    print(f"{name}: plain Monte Carlo over all {4 + R.N - 1 + len(R.cm)} variables, M = {M}: P = {p:.4e} +- {se:.1e}; "
          f"reduced reference {p_ref:.4e}; |diff| / se = {abs(p - p_ref) / se:.2f}")
    return abs(p - p_ref) / se


def check_discretisation(name, c, ref):
    R = rb.Ref(c)
    worst = 0.0
    for kw in (dict(order=8, nnodes=41), dict(order=6, nnodes=61)):
        P = rb.access_probability(R, **kw)
        for p, e in zip(P, ref["read_access"]):
            worst = max(worst, abs(-ndtri(p) - e["beta_eq"]))
    print(f"{name}: reference refined (GL order 8; 61 S_same nodes) max change in beta_eq = {worst:.5f}")
    return worst


def main():
    cases = load_cases()
    refs = json.load(open(os.path.join(HERE, "..", "verification", "reference_bounds.json")))["cases"]
    rng = np.random.default_rng(7)
    ok = True
    for name, c in cases.items():
        ok &= check_models(name, c, rng) < 1e-7
        ok &= check_rk4(name, c, rng) < 1e-7
        ok &= check_mc(name, c, rng) < 4.0
        ok &= check_discretisation(name, c, refs[name]) < 0.002
    print("ALL CHECKS OK" if ok else "SOME CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
