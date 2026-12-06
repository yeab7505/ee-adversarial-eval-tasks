"""Structural check of the shipped fixtures, standard library only (no NumPy or SciPy needed).

usage: python check_fixtures.py TASK_ROOT

It checks:
 1. environment/data/ground_grid_records.json and tests/verification/public.json are byte-identical.
 2. Every grid of the public example, heldout.json and heldout_2.json has the disclosed shape: 5 x 5 nodes at
    10 m pitch, the 40 branches of the example in the same order, the example's conductor, leakage,
    rel_tolerance, area_fraction_bounds and fault current; four distinct risers on the outer edge; a fault
    riser index 0-3; all six riser pairs; measured resistances between 2.0 and 5.0 milliohm.
 3. heldout.json has three grids and heldout_2.json one, with no name shared with the public example.
 4. truth.json: every true condition is consistent with its grid's measurements.
 5. reference_bounds.json: one entry per branch of every private grid, each with a finite value; every
    witness keeps its branch intact, has area fractions inside the bounds, is consistent (band slack 1e-6)
    and reproduces its value within 1e-6 relative; every non-null open witness opens its branch, has area
    fractions inside the bounds and is consistent (band slack 1e-6).
The nodal equations are solved by a plain Cholesky factorisation written here.
"""
import json
import math
import sys
from pathlib import Path


def cholesky(Y):
    n = len(Y)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = Y[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                assert s > 0, "nodal matrix not positive definite"
                L[i][i] = math.sqrt(s)
            else:
                L[i][j] = s / L[j][j]
    return L


def chol_solve(L, b):
    n = len(L)
    y = [0.0] * n
    for i in range(n):
        y[i] = (b[i] - sum(L[i][k] * y[k] for k in range(i))) / L[i][i]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (y[i] - sum(L[k][i] * x[k] for k in range(i + 1, n))) / L[i][i]
    return x


class Grid:
    def __init__(self, c):
        self.c = c
        self.N, self.E = len(c["nodes"]), len(c["branches"])
        self.A = c["conductor"]["area_mm2"]
        self.g0 = [self.A * 1e-6 / (c["conductor"]["resistivity_ohm_m"] * b["length_m"]) for b in c["branches"]]
        self.r = c["risers"]

    def factor(self, opened, s):
        Y = [[0.0] * self.N for _ in range(self.N)]
        for n, G in enumerate(self.c["leakage_S"]):
            Y[n][n] = G
        g = [0.0] * self.E
        for k, b in enumerate(self.c["branches"]):
            if k in opened:
                continue
            g[k] = self.g0[k] * s[k]
            a, bb = b["node_a"], b["node_b"]
            Y[a][a] += g[k]
            Y[bb][bb] += g[k]
            Y[a][bb] -= g[k]
            Y[bb][a] -= g[k]
        return cholesky(Y), g

    def band_ratio(self, opened, s):
        L, _ = self.factor(opened, s)
        worst = 0.0
        for m in self.c["measurements"]:
            a, b = self.r[m["riser_a"]], self.r[m["riser_b"]]
            q = [0.0] * self.N
            q[a], q[b] = 1.0, -1.0
            v = chol_solve(L, q)
            worst = max(worst, abs(v[a] - v[b] - m["R_ohm"]) / (self.c["rel_tolerance"] * m["R_ohm"]))
        return worst

    def density(self, opened, s, e):
        L, g = self.factor(opened, s)
        q = [0.0] * self.N
        q[self.r[self.c["fault"]["riser"]]] = self.c["fault"]["current_A"]
        v = chol_solve(L, q)
        b = self.c["branches"][e]
        return abs(g[e] * (v[b["node_a"]] - v[b["node_b"]])) / (s[e] * self.A)


def check_shape(name, c, ex):
    for key in ("conductor", "leakage_S", "rel_tolerance", "area_fraction_bounds"):
        assert c[key] == ex[key], f"{name}: {key} differs from the public example"
    assert c["fault"]["current_A"] == ex["fault"]["current_A"], f"{name}: fault current differs"
    assert [(b["id"], b["node_a"], b["node_b"], b["length_m"]) for b in c["branches"]] == \
        [(b["id"], b["node_a"], b["node_b"], b["length_m"]) for b in ex["branches"]], f"{name}: branches differ"
    assert len(c["nodes"]) == 25 and all(
        n["id"] == i and n["x_m"] == 10.0 * (i % 5) and n["y_m"] == 10.0 * (i // 5) for i, n in enumerate(c["nodes"])
    ), f"{name}: nodes are not the 5 x 5 mesh at 10 m pitch"
    edge = {i for i in range(25) if i % 5 in (0, 4) or i // 5 in (0, 4)}
    r = c["risers"]
    assert len(r) == 4 and len(set(r)) == 4 and set(r) <= edge, f"{name}: risers {r} not four distinct edge nodes"
    assert c["fault"]["riser"] in (0, 1, 2, 3), f"{name}: fault riser index"
    pairs = sorted(tuple(sorted((m["riser_a"], m["riser_b"]))) for m in c["measurements"])
    assert pairs == [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], f"{name}: measurement pairs {pairs}"
    R = [m["R_ohm"] for m in c["measurements"]]
    assert all(2.0e-3 <= x <= 5.0e-3 for x in R), f"{name}: resistances {R} outside 2.0-5.0 milliohm"
    return min(R), max(R)


def main():
    root = Path(sys.argv[1])
    ver = root / "tests" / "verification"
    pub_bytes = (root / "environment" / "data" / "ground_grid_records.json").read_bytes()
    assert pub_bytes == (ver / "public.json").read_bytes(), "public copy differs from the agent's file"
    pub = json.loads(pub_bytes.decode("utf-8"))
    ex = next(iter(pub.values()))
    h1 = json.loads((ver / "heldout.json").read_text(encoding="utf-8"))
    h2 = json.loads((ver / "heldout_2.json").read_text(encoding="utf-8"))
    assert len(h1) == 3 and len(h2) == 1, "invocation sizes"
    private = dict(h1, **h2)
    assert len(private) == 4 and not set(private) & set(pub), "private names must be new and distinct"
    truth = json.loads((ver / "truth.json").read_text(encoding="utf-8"))
    ref = json.loads((ver / "reference_bounds.json").read_text(encoding="utf-8"))["grids"]
    assert sorted(ref) == sorted(private), "reference grids differ from the private grids"
    for name, c in list(pub.items()) + list(private.items()):
        lo, hi = check_shape(name, c, ex)
        G = Grid(c)
        t = truth[name]
        tr = G.band_ratio(set(t["open_branches"]), t["area_fraction"])
        assert tr <= 1.0, f"{name}: true condition band ratio {tr}"
        line = f"{name}: risers {c['risers']}, fault riser {c['fault']['riser']}, R {lo * 1e3:.3f}-{hi * 1e3:.3f} mOhm, truth band ratio {tr:.3f}"
        if name in private:
            s_lo, s_hi = c["area_fraction_bounds"]
            rows = ref[name]["branches"]
            assert len(rows) == G.E, f"{name}: {len(rows)} reference entries"
            worst_band, worst_val, n_open = 0.0, 0.0, 0
            for k, r in enumerate(rows):
                assert r["branch"] == k and math.isfinite(r["J_sup_A_per_mm2"]), (name, k)
                w = r["witness"]
                op, s = set(w["open_branches"]), w["area_fraction"]
                assert k not in op and len(s) == G.E and all(s_lo <= x <= s_hi for x in s), (name, k)
                br = G.band_ratio(op, s)
                assert br <= 1.0 + 1e-6, f"{name} branch {k}: reference witness band ratio {br}"
                jv = G.density(op, s, k)
                rel = abs(jv / r["J_sup_A_per_mm2"] - 1)
                assert rel <= 1e-6, f"{name} branch {k}: witness gives {jv}, stored {r['J_sup_A_per_mm2']}"
                worst_band, worst_val = max(worst_band, br), max(worst_val, rel)
                ow = r["open_witness"]
                if ow is not None:
                    op, s = set(ow["open_branches"]), ow["area_fraction"]
                    assert k in op and len(s) == G.E and all(s_lo <= x <= s_hi for x in s), (name, k)
                    br = G.band_ratio(op, s)
                    assert br <= 1.0 + 1e-6, f"{name} branch {k}: reference open witness band ratio {br}"
                    worst_band = max(worst_band, br)
                    n_open += 1
            line += f"; {n_open} branches with a reference open witness"
            line += f"; all reference witnesses consistent (max band ratio {worst_band:.9f}), values reproduced within {worst_val:.1e}"
        print(line)
    print("all fixture checks passed")


if __name__ == "__main__":
    main()
