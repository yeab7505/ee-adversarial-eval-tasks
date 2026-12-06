"""Construction of the public and private ten-area power systems (authoring provenance).

Each system is an aggregated ten-area model: one equivalent machine per area with a known inertia
M_i (from the committed units) and 17 tie corridors (the ring of ties between areas i and i + 1, and
between areas 9 and 0, plus seven chords). The synchronising coefficients K_l of the ties are unknown.
A probing measurement modulates the power at area 0 (injection area) and a PMU records the frequency in
area 1 (PMU area, tied to area 0); the transfer function G(F) from 0.05 to 2.5 Hz is recorded with
bounded complex errors. After that, a generator trip of dP MW at a third area c is studied: the
peak 500 ms RoCoF of every area.

The probing response fixes only the nine nonzero modal eigenvalues and the nine products
u_r(a) u_r(b) of the orthonormal modes at the two areas (see swing_core.py); one of the products is
set by the others because they sum to zero for a != b. That is 17 numbers for 17 coefficients, so
the matching equations have finitely many real solutions: exact twins, systems on the same ties
with different coefficients and identical G(F) at every frequency. Each twin is one part of the
feasible set S. Twins are found by the batched fit of swing_core.Census from log-uniform starts.

A draw is accepted only if
  - every mode shows in the probing response: each |u_r(a) u_r(b)| is at least RHO_MIN of the largest,
    every modal frequency lies in MODE_BAND_HZ, and neighbouring modal frequencies differ by more than
    MODE_GAP of the higher one,
  - a PRESCREEN_STARTS-start fit finds at least PRESCREEN_TWINS twins (a quick filter only; every
    rule below is decided on the full census),
  - the census is settled: it has CENSUS_STARTS starts, half log-uniform over the range of the true
    coefficients and half over the stated range, and the last STABLE_STARTS starts of each half change
    none of the 20 extremes (lowest and highest peak RoCoF of each area over the twins inside the
    stated range),
  - the census finds between TWINS_MIN and TWINS_MAX twins inside the stated coefficient range,
  - every monitored RoCoF varies by at most HALF_WIDTH_MAX of its value within the part of S around
    each twin (first-order estimate, sequential-LP linearisation of the error discs),
  - (private only) for at least RARE_COUNT of the 20 extremes, at most RARE_MAX of the starts of each
    half reach it, counting a start when it ends at a twin within the extreme tolerance of the
    extreme.

The extreme tolerance is the one of the accuracy requirements: max(min(0.02 * extreme,
0.2 * (sup - inf)), 0.001 Hz/s).

Run modes:
  python3 generate_cases.py [OUTDIR]          re-evaluate the SHIPPED seeds under every rule and
                                              write the data (stops if any seed is rejected)
  python3 generate_cases.py --search KIND N   evaluate seeds from SEED upward and print the first N
                                              accepted ones of KIND (public or private)

Writes public.json, heldout.json and truth.json into tests/verification/ (or OUTDIR), and the public
example into environment/data/. Deterministic.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import swing_core as C  # noqa: E402

SEED = 20261112
RHO_MIN = 0.01
MODE_BAND_HZ = (0.08, 2.2)
MODE_GAP = 0.01
PRESCREEN_STARTS, PRESCREEN_TWINS = 3000, 12
CENSUS_BATCH, CENSUS_STARTS, STABLE_STARTS = 20000, 600000, 100000
TWINS_MIN, TWINS_MAX = 20, 600
HALF_WIDTH_MAX = 0.08
RARE_MAX, RARE_COUNT = 3e-4, 3
NOISE_FRACTION = 0.97
TRIP_MW = (1000.0, 2000.0)
TOL_REL, TOL_WIDTH, TOL_ABS = 0.02, 0.2, 0.001
PUBLIC = ["ia_pub_08"]
PRIVATE = ["ia_lot_14", "ia_lot_27", "ia_lot_33"]
SHIPPED = {"public": [20262146], "private": [20262154, 20262421, 20262413]}


def draw(seed):
    """Random ten-area system: ring + 7 chords, inertias, true coefficients, trip."""
    rng = np.random.default_rng(seed)
    n = C.N_AREAS
    ring = [(i, (i + 1) % n) for i in range(n)]
    chords = [(i, j) for i in range(n) for j in range(i + 2, n) if not (i == 0 and j == n - 1)]
    pick = [chords[k] for k in rng.choice(len(chords), C.N_TIES - n, replace=False)]
    edges = sorted(tuple(sorted(e)) for e in ring + pick)
    M = np.exp(rng.uniform(np.log(C.M_TRUE[0]), np.log(C.M_TRUE[1]), n))
    K = np.exp(rng.uniform(np.log(C.K_TRUE[0]), np.log(C.K_TRUE[1]), len(edges)))
    c = int(rng.integers(2, n))
    dP = float(np.round(rng.uniform(*TRIP_MW), -1))
    return dict(seed=seed, edges=edges, M=np.round(M, 3), K=K, a=0, b=1, c=c, dP=dP)


def visible(d):
    lam, Phi = C.modal(d["K"], d["M"], d["edges"])
    f = np.sqrt(lam[1:]) / (2 * np.pi)
    rho = np.abs(Phi[d["a"]] * Phi[d["b"]])[1:]
    reasons = []
    if rho.min() < RHO_MIN * rho.max():
        reasons.append(f"weak mode (product ratio {rho.min() / rho.max():.4f})")
    if f.min() <= MODE_BAND_HZ[0] or f.max() >= MODE_BAND_HZ[1]:
        reasons.append(f"mode outside band ({f.min():.3f}-{f.max():.3f} Hz)")
    if np.min(np.diff(f) / f[1:]) <= MODE_GAP:
        reasons.append("modes too close")
    return reasons


def measure(d):
    """Measured response: the true G plus an error of uniform magnitude in [0, NOISE_FRACTION] of the
    stated bound and uniform phase, solved so that the bound refers to the measured value."""
    rng = np.random.default_rng(d["seed"] + 1)
    G = C.transfer(d["K"], d["M"], d["edges"], d["a"], d["b"])
    u = rng.uniform(0, NOISE_FRACTION, len(G))
    ph = np.exp(1j * rng.uniform(0, 2 * np.pi, len(G)))
    meas = G.copy()
    for _ in range(30):
        meas = G + u * (C.ERR_REL * np.abs(meas) + C.ERR_ABS) * ph
    return meas


def tolerance(lo, hi, ext):
    return max(min(TOL_REL * ext, TOL_WIDTH * (hi - lo)), TOL_ABS)


def census(d, log=print):
    """CENSUS_STARTS log-uniform starts in batches of CENSUS_BATCH, half of them over the range of the
    true coefficients (seed + 2) and half over the stated range (seed + 4). Returns the twins, the
    number of starts of each half that ended at each, and the batch index (within its half) in which
    each was first found."""
    cen = C.Census(d["M"], d["edges"], d["a"], d["b"])
    t = cen.feats(d["K"] / C.K_REF)
    sols, hits, first = [], [[], []], [[], []]
    per_half = CENSUS_STARTS // 2 // CENSUS_BATCH
    for half, (rng_off, (klo, khi)) in enumerate(((2, C.K_TRUE), (4, C.K_RANGE))):
        rng = np.random.default_rng(d["seed"] + rng_off)
        zlo, zhi = np.log(klo / C.K_REF), np.log(khi / C.K_REF)
        for batch in range(per_half):
            h = [0] * len(sols)
            sols, h = cen.run(t, CENSUS_BATCH, rng, zlo, zhi, sols, h)
            for k in range(len(sols)):
                for q in (0, 1):
                    if k >= len(hits[q]):
                        hits[q].append(0)
                        first[q].append(10 ** 6)
                hits[half][k] += h[k]
                if h[k] and first[half][k] == 10 ** 6:
                    first[half][k] = batch
            log(f"    census half {half} {(batch + 1) * CENSUS_BATCH} starts: {len(sols)} twins")
    return [np.exp(s) * C.K_REF for s in sols], np.array(hits).T, np.array(first).T


def extremes(P):
    return np.concatenate([[P[:, i].min(), P[:, i].max()] for i in range(P.shape[1])])


def part_halfwidth(K, d, meas, peaks, trust=0.1, ndir=32):
    """First-order estimate of how far each area's RoCoF peak can move inside the part around K:
    an LP over log K with every error disc replaced by its inscribed polygon, box |dz| <= trust."""
    tau = C.ERR_REL * np.abs(meas) + C.ERR_ABS
    G, J = C._jac_logK(K, d["M"], d["edges"], d["a"], d["b"])
    th = np.linspace(0, 2 * np.pi, ndir, endpoint=False)
    res = G - meas
    A = (np.cos(th)[:, None, None] * J.real[None] + np.sin(th)[:, None, None] * J.imag[None]).reshape(-1, len(K))
    b = (tau[None, :] * np.cos(np.pi / ndir) - (np.cos(th)[:, None] * res.real[None] + np.sin(th)[:, None] * res.imag[None])).reshape(-1)
    z, h = np.log(K), 1e-6
    grads = np.array([(C.rocof_peaks(np.exp(z + h * e), d["M"], d["edges"], d["c"], d["dP"]) - peaks) / h
                      for e in np.eye(len(K))])          # (E, n)
    out = np.zeros(len(peaks))
    for i in range(len(peaks)):
        span = 0.0
        for sgn in (1, -1):
            lp = linprog(-sgn * grads[:, i], A_ub=A, b_ub=b, bounds=[(-trust, trust)] * len(K), method="highs")
            if lp.status != 0:
                return np.full(len(peaks), np.inf)
            span = max(span, abs(grads[:, i] @ lp.x))
        out[i] = span / peaks[i]
    return out


def evaluate(seed, kind, log=print):
    d = draw(seed)
    r = visible(d)
    if r:
        return None, "; ".join(r)
    cen = C.Census(d["M"], d["edges"], d["a"], d["b"])
    t = cen.feats(d["K"] / C.K_REF)
    pre, _ = cen.run(t, PRESCREEN_STARTS, np.random.default_rng(seed + 3),
                     np.log(C.K_TRUE[0] / C.K_REF), np.log(C.K_TRUE[1] / C.K_REF))
    if len(pre) < PRESCREEN_TWINS:
        return None, f"prescreen found {len(pre)} twins"
    Ks, hits, first = census(d, log=log)
    starts = CENSUS_STARTS // 2
    lo, hi = np.log(C.K_RANGE[0]), np.log(C.K_RANGE[1])
    zk = [np.log(k) for k in Ks]
    inside = [bool(np.all((z > lo) & (z < hi))) for z in zk]
    keep = [k for k, ok in zip(Ks, inside) if ok]
    hk = np.array([h for h, ok in zip(hits, inside) if ok])
    fk = np.array([f for f, ok in zip(first, inside) if ok])
    if not TWINS_MIN <= len(keep) <= TWINS_MAX:
        return None, f"{len(keep)} twins in range"
    truth_found = any(np.max(np.abs(np.log(k / d["K"]))) < 1e-6 for k in keep)
    if not truth_found:
        return None, "census missed the true system"
    meas = measure(d)
    P = np.array([C.rocof_peaks(k, d["M"], d["edges"], d["c"], d["dP"]) for k in keep])
    for half in (0, 1):
        if half == 1:
            early = (fk[:, 0] < 10 ** 6) | (fk[:, 1] < (starts - STABLE_STARTS) // CENSUS_BATCH)
        else:
            early = (fk[:, 0] < (starts - STABLE_STARTS) // CENSUS_BATCH) | (fk[:, 1] < 10 ** 6)
        if not np.allclose(extremes(P[early]), extremes(P), rtol=0, atol=1e-12):
            return None, f"extremes changed in the last starts of census half {half}"
    worst = 0.0
    for k, p in zip(keep, P):
        worst = max(worst, part_halfwidth(k, d, meas, p).max())
        if worst > HALF_WIDTH_MAX:
            return None, f"part half-width {worst:.3f}"
    fracs = []                                   # (20, 2): share of each half's starts
    for i in range(C.N_AREAS):
        a, b = P[:, i].min(), P[:, i].max()
        for ext in (a, b):
            near = np.abs(P[:, i] - ext) <= tolerance(a, b, ext)
            fracs.append(hk[near].sum(0) / starts)
    fracs = np.array(fracs)
    rare = int(np.sum(fracs.max(1) <= RARE_MAX))
    if kind == "private" and rare < RARE_COUNT:
        return None, f"only {rare} rare extremes"
    stats = dict(twins_in_range=len(keep), census_starts=CENSUS_STARTS, exact_fits=int(hk.sum()),
                 rare_extremes=rare, extreme_start_fractions=[[float(f) for f in row] for row in fracs],
                 largest_part_halfwidth=float(worst))
    return dict(d=d, meas=meas, twins=keep, hits=hk, stats=stats), "accepted"


def record(d, meas):
    return {
        "area_count": C.N_AREAS,
        "inertia_mws2_per_rad": [float(m) for m in d["M"]],
        "ties": [{"id": f"T{k + 1:02d}", "from_area": int(i), "to_area": int(j)} for k, (i, j) in enumerate(d["edges"])],
        "damping_per_inertia_per_s": C.ALPHA,
        "probing": {
            "injection_area": d["a"],
            "pmu_area": d["b"],
            "frequency_hz": [float(f) for f in C.FREQ],
            "response_mhz_per_mw": [[float(g.real), float(g.imag)] for g in meas],
        },
        "trip": {
            "area": d["c"],
            "power_mw": d["dP"],
            "rocof_window_s": C.T_W,
            "report_time_s": [float(t) for t in C.TIMES],
        },
    }


def search(kind, count):
    seed, found = SEED, []
    while len(found) < count:
        t0 = time.time()
        res, why = evaluate(seed, kind, log=lambda *a: None)
        print(f"{seed}: {why} ({time.time() - t0:.0f} s)", flush=True)
        if res is not None:
            found.append(seed)
            print(json.dumps({"seed": seed, **res["stats"]}), flush=True)
        seed += 1
    print("accepted", kind, found)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--search":
        search(sys.argv[2], int(sys.argv[3]))
        return
    root = Path(__file__).resolve().parents[2]
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "tests" / "verification"
    out.mkdir(parents=True, exist_ok=True)
    data = {"public": {}, "private": {}}
    truth = {}
    for kind, names in (("public", PUBLIC), ("private", PRIVATE)):
        for name, seed in zip(names, SHIPPED[kind]):
            print(f"{name} (seed {seed})", flush=True)
            res, why = evaluate(seed, kind)
            if res is None:
                sys.exit(f"{name}: shipped seed {seed} rejected: {why}")
            d = res["d"]
            data[kind][name] = record(d, res["meas"])
            truth[name] = {"seed": seed, "synchronizing_coefficient_mw_per_rad": [float(k) for k in d["K"]],
                           "twins_mw_per_rad": [[float(v) for v in k] for k in res["twins"]],
                           "twin_start_hits": [[int(x) for x in h] for h in res["hits"]], **res["stats"]}
    (out / "public.json").write_text(json.dumps({"systems": data["public"]}, indent=1))
    (out / "heldout.json").write_text(json.dumps({"systems": data["private"]}, indent=1))
    (out / "truth.json").write_text(json.dumps(truth, indent=1))
    env = root / "environment" / "data"
    env.mkdir(parents=True, exist_ok=True)
    (env / "probing_records.json").write_text(json.dumps({"systems": data["public"]}, indent=1))
    print("written", out)


if __name__ == "__main__":
    main()
