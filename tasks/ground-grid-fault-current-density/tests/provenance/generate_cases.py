"""Deterministic construction of the ground-grid cases.

Writes (paths relative to the task root):
  environment/data/ground_grid_records.json   public example (one grid)
  tests/verification/public.json               identical copy
  tests/verification/heldout.json              the three private grids of the first invocation
  tests/verification/heldout_2.json            the private grid of the second invocation
  tests/verification/truth.json                true open joints and area fractions of every grid

Every grid is a 5 x 5 node mesh of 10 m 4/0 AWG copper branches (40 branches). Node leakage to remote
earth is distributed with weight 1 + [edge column] + [edge row] (corner nodes leak most, as the
perimeter conductor dominates the earth-resistance distribution of a mesh) and normalised so the
leakages add to 1 / R_g with R_g = 0.8 ohm. The four risers sit at one of three layouts. Five joints
that touch no riser are open (failed exothermic or compression joints); every other branch keeps a
fraction s ~ U(0.95, 1.0) of its section (corrosion). The six riser-pair two-point resistances are
computed from the nodal model and given a relative instrument error uniform in +-0.6 of the stated
tolerance, so the true condition lies inside the measurement band.

Seeds, riser layouts and faulted risers are fixed in the tables below; running the script reproduces
every file byte for byte.
usage: python generate_cases.py TASK_ROOT
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

RHO = 1.724e-8         # annealed copper resistivity at 20 C, ohm m
AREA_M2 = 107.2e-6     # 4/0 AWG
PITCH = 10.0           # mesh spacing, m
RG = 0.8               # grid resistance to remote earth, ohm
TOL = 0.005            # relative two-point resistance tolerance (micro-ohmmeter class)
S_BOUNDS = (0.95, 1.0)
CURRENT_A = 10000.0    # grid current injected at the faulted riser (IEEE Std 80 I_G)

# (key, seed, riser layout, faulted riser index)
PUBLIC = [("substation_example", 105, "corners", 3)]
HELDOUT = [("substation_b", 125, "mixed", 2), ("substation_c", 113, "corners", 1), ("substation_a", 144, "mid", 0)]
HELDOUT_2 = [("substation_d", 110, "corners", 3)]


def build(seed, layout, fault_k, nx=5, ny=5, nbreak=5):
    rng = np.random.default_rng(seed)
    nodes = [(i, j) for j in range(ny) for i in range(nx)]
    idx = {p: k for k, p in enumerate(nodes)}
    edges = [(idx[(i, j)], idx[(i + 1, j)]) for j in range(ny) for i in range(nx - 1)]
    edges += [(idx[(i, j)], idx[(i, j + 1)]) for j in range(ny - 1) for i in range(nx)]
    E, N = len(edges), len(nodes)
    if layout == "corners":
        rs = [(0, 0), (nx - 1, 0), (0, ny - 1), (nx - 1, ny - 1)]
    elif layout == "mid":
        rs = [(nx // 2, 0), (nx - 1, ny // 2), (nx // 2, ny - 1), (0, ny // 2)]
    else:  # mixed
        rs = [(0, 0), (nx - 1, 1), (1, ny - 1), (nx - 1, ny - 1)]
    risers = [idx[p] for p in rs]
    w = np.array([1.0 + (i in (0, nx - 1)) + (j in (0, ny - 1)) for (i, j) in nodes])
    gl = w / w.sum() / RG
    away = [e for e in range(E) if not set(edges[e]) & set(risers)]
    opened = sorted(int(x) for x in rng.choice(away, nbreak, replace=False))
    s = rng.uniform(S_BOUNDS[0], S_BOUNDS[1], E)
    g = AREA_M2 / (RHO * PITCH) * s
    g[opened] = 0.0
    B = np.zeros((E, N))
    B[np.arange(E), [a for a, _ in edges]] = 1.0
    B[np.arange(E), [b for _, b in edges]] = -1.0
    Li = np.linalg.inv(B.T @ (g[:, None] * B) + np.diag(gl))
    meas = []
    for a, b in itertools.combinations(range(4), 2):
        i, j = risers[a], risers[b]
        R = Li[i, i] + Li[j, j] - 2 * Li[i, j]
        meas.append({"riser_a": a, "riser_b": b, "R_ohm": float(R * (1 + rng.uniform(-0.6, 0.6) * TOL))})
    case = {
        "conductor": {"resistivity_ohm_m": RHO, "area_mm2": AREA_M2 * 1e6},
        "nodes": [{"id": k, "x_m": i * PITCH, "y_m": j * PITCH} for k, (i, j) in enumerate(nodes)],
        "branches": [{"id": e, "node_a": a, "node_b": b, "length_m": PITCH} for e, (a, b) in enumerate(edges)],
        "leakage_S": [float(x) for x in gl],
        "risers": [int(r) for r in risers],
        "measurements": meas,
        "rel_tolerance": TOL,
        "area_fraction_bounds": list(S_BOUNDS),
        "fault": {"riser": int(fault_k), "current_A": CURRENT_A},
    }
    truth = {"seed": seed, "layout": layout, "open_branches": opened, "area_fraction": [float(x) for x in s]}
    return case, truth


def main():
    root = Path(sys.argv[1])
    truth = {}
    groups = {}
    for label, spec in (("public", PUBLIC), ("heldout", HELDOUT), ("heldout_2", HELDOUT_2)):
        groups[label] = {}
        for key, seed, layout, fk in spec:
            case, t = build(seed, layout, fk)
            groups[label][key] = case
            truth[key] = t
    pub = json.dumps(groups["public"], indent=1) + "\n"
    (root / "environment/data/ground_grid_records.json").write_text(pub, encoding="utf-8", newline="\n")
    ver = root / "tests/verification"
    (ver / "public.json").write_text(pub, encoding="utf-8", newline="\n")
    for label in ("heldout", "heldout_2"):
        (ver / f"{label}.json").write_text(json.dumps(groups[label], indent=1) + "\n", encoding="utf-8", newline="\n")
    (ver / "truth.json").write_text(json.dumps(truth, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
