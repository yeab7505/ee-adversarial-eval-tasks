Write a program that, for each substation ground grid in the input, reports two things for every grid conductor (branch):

- a fault current density together with a witness grid condition: a set of open branches and an area fraction for every branch that reproduces the riser-to-riser integrity measurements within their stated tolerance, keeps that branch intact, and gives that branch the reported density within a relative difference of $ 10^{-4} $. The density of each witness must be at least 98 % of the best-known supremum of that branch's density over all such consistent conditions;
- an open witness: a consistent grid condition in which that branch is open, or `null`. A `null` is allowed only where the task author found no consistent condition with that branch open either.

## Deliverable and invocation

Save the program as `/root/results/solve.py`. The program must be a regular file (not a symlink) of size at most 16 MiB, must still work after being copied to and executed from another working directory, and must accept this command line:

```bash
python3 /root/results/solve.py INPUT.json OUTPUT.json
```

where `INPUT.json` and `OUTPUT.json` are absolute file paths.

## Grid model

Branch $ e $ joins nodes $ a_e $ and $ b_e $ and has the nominal conductance

$$
g^{0}_{e} = \frac{A}{\rho \, \ell_e} ,
$$

where $ A $ is the conductor cross-section (`conductor.area_mm2`, converted to m²), $ \rho $ the resistivity (`conductor.resistivity_ohm_m`) and $ \ell_e $ the branch length (`length_m`).

A grid condition assigns every branch one of two states:

- open (a failed joint): conductance $ 0 $;
- intact with area fraction $ s_e $, $ s_{\min} \le s_e \le s_{\max} $ (`area_fraction_bounds`, remaining copper section after corrosion): conductance $ s_e \, g^{0}_{e} $.

Any number of branches may be open, and the area fractions of different branches are independent. Every node $ n $ also leaks to remote earth (potential $ 0 $) through the fixed conductance $ G_n $ (`leakage_S[n]`). For a vector of injected node currents $ q $, the node potentials $ v $ solve

$$
\sum_{e:\, a_e = n} g_e \, (v_{n} - v_{b_e}) + \sum_{e:\, b_e = n} g_e \, (v_{n} - v_{a_e}) + G_n \, v_n = q_n \quad \text{for every node } n ,
$$

with $ g_e $ the conductance of branch $ e $ in that condition. This is an idealised resistive (DC) network model: conductor inductance and mutual coupling between conductors are neglected, and the leakage conductances do not depend on the grid condition.

## Integrity measurements and consistent conditions

The measurements are taken between the four risers (`risers`: node indices). Each measurement $ k $ gives the two-point resistance $ \hat R_k $ (`R_ohm`) between riser `riser_a` and riser `riser_b` (indices into `risers`). For a grid condition, the model resistance $ R_k $ is $ v_{a} - v_{b} $ when $ +1 $ A is injected at node $ a $ of riser `riser_a`, $ -1 $ A at node $ b $ of riser `riser_b`, and $ 0 $ elsewhere.

A grid condition is consistent when, for every measurement $ k $,

$$
\lvert R_k - \hat R_k \rvert \le \tau \, \hat R_k ,
$$

with $ \tau $ = `rel_tolerance`. The condition of the grid that produced the measurements is consistent.

## Fault current density

During a ground fault the current $ I_G $ (`fault.current_A`) enters the grid at the node of riser `fault.riser` and returns to remote earth through the leakage conductances only ($ q = I_G $ at that node and $ 0 $ elsewhere). The current of an intact branch is $ I_e = g_e \, (v_{a_e} - v_{b_e}) $, and its current density in A/mm² is

$$
J_e = \frac{\lvert I_e \rvert}{s_e \, A_{\mathrm{mm^2}}} ,
$$

with $ A_{\mathrm{mm^2}} $ = `conductor.area_mm2`.

For branch $ e $, let $ J^{\star}_{e} $ be the supremum of $ J_e $ over all consistent grid conditions in which branch $ e $ is intact. Every input grid has, for every branch, at least one consistent grid condition in which that branch is intact, so $ J^{\star}_{e} $ is defined for every branch.

## Open witnesses

Branch $ e $ can be open when at least one consistent grid condition has $ e $ in its set of open branches. An open witness of branch $ e $ is one such consistent condition.

## Input and output schema

`INPUT.json` is a JSON object mapping each grid name to its specification. Grid names are non-empty strings of ASCII letters, digits and underscores, and the grids may appear in any order:

```json
{
  "<grid name>": {
    "conductor": {"resistivity_ohm_m": 1.724e-08, "area_mm2": 107.2},
    "nodes": [{"id": 0, "x_m": 0.0, "y_m": 0.0}],
    "branches": [{"id": 0, "node_a": 0, "node_b": 1, "length_m": 10.0}],
    "leakage_S": [0.0781],
    "risers": [0, 4, 20, 24],
    "measurements": [{"riser_a": 0, "riser_b": 1, "R_ohm": 0.00385}],
    "rel_tolerance": 0.005,
    "area_fraction_bounds": [0.95, 1.0],
    "fault": {"riser": 3, "current_A": 10000.0}
  }
}
```

The lists in this example are shortened. Node and branch `id` equal their zero-based list positions, `leakage_S` has one entry per node, and `measurements` lists all six riser pairs.

`OUTPUT.json` must have the exact schema:

```json
{
  "<grid name>": {
    "branches": [
      {"branch": 0, "J_sup_A_per_mm2": 0.0,
       "witness": {"open_branches": [], "area_fraction": []},
       "open_witness": {"open_branches": [0], "area_fraction": []}}
    ]
  }
}
```

Format rules:

- `OUTPUT.json` must be a regular file (not a symlink) of at most 16 MiB at the path given on the command line, containing UTF-8 encoded JSON whose top-level value is an object.
- Top-level keys of `OUTPUT.json` must be exactly the grid names from `INPUT.json`, and each grid entry must contain exactly the key `branches`.
- `branches` must list one entry per branch of that grid, in branch order, and entry $ e $ must have `branch` equal to the integer $ e $.
- `witness.open_branches` must be a list of distinct branch indices that does not contain $ e $. `witness.area_fraction` must list one value per branch in branch order, each between $ s_{\min} $ and $ s_{\max} $ inclusive; the values of open branches have no effect.
- `open_witness` of entry $ e $ must be `null` or an object with exactly the keys `open_branches` and `area_fraction`, under the same rules as `witness` except that `open_branches` must contain $ e $.
- Every witness and every non-null open witness must be a consistent grid condition, with a round-off allowance of $ 10^{-6} $ on the ratio: $ \lvert R_k - \hat R_k \rvert / (\tau \hat R_k) \le 1 + 10^{-6} $ for every measurement $ k $.
- `J_sup_A_per_mm2` of entry $ e $ must equal $ J_e $ of its witness within a relative difference of $ 10^{-4} $.
- $ J_e $ of the witness of entry $ e $ must be at least $ 0.98 \, J^{\mathrm{ref}}_{e} $, where $ J^{\mathrm{ref}}_{e} $ is the best-known value of $ J^{\star}_{e} $: the largest $ J_e $ the task author found over consistent conditions with $ e $ intact. A witness with $ J_e \ge J^{\mathrm{ref}}_{e} $ also satisfies this requirement.
- `open_witness` of entry $ e $ must not be `null` when the task author found a consistent condition with branch $ e $ open. A non-null open witness also satisfies this requirement when the author found none.
- Every numerical value must be a finite JSON number (no `null` except a whole `open_witness`, no `NaN`, `Infinity`, or quoted strings), with no extra or duplicate keys.

## Execution contract

- The program must handle two invocations: one on an input with three grids and one on an input with one grid. Each invocation must finish within 1800 seconds of wall-clock time per grid in `INPUT.json` (5400 seconds for three grids, 1800 seconds for one) on 1 CPU with 2048 MB of memory and 4096 MB of storage.
- The program must run under Python 3.11 using only the standard library, NumPy 1.26.4 and SciPy 1.13.1, with no network access. No other package is installed for the interpreter that runs it, and in the program's own process importing any module outside the standard library and those two packages raises `ModuleNotFoundError`. It must run as the main module (`__name__ == "__main__"`), with `sys.argv` equal to `["<path of the program>", "INPUT.json path", "OUTPUT.json path"]`.
- The program must work when started as an unprivileged user (uid 65534) from a fresh working directory under `/tmp` that it cannot write to and that contains only a copy of the program, `INPUT.json`, the empty directory that will contain `OUTPUT.json` and the empty `TMPDIR` directory; `/root/data` is absent there. It may write only in the directory that will contain `OUTPUT.json` and in `/tmp`, which may already hold files and directories from other runs or users.
- Any named temporary file or directory must be created in the directory of `OUTPUT.json`, in the directory named by `TMPDIR` (new, empty, writable by the program, and removed after the run), or inside new directories that the program itself creates directly in `/tmp` and removes before exit. An unnamed temporary file (opened with `O_TMPFILE`) has no directory entry and may be opened anywhere under `/tmp` or in the directory of `OUTPUT.json`.
- At no time during the run may the program, or any process it starts, create a directory entry outside the directory of `OUTPUT.json` other than entries inside the `TMPDIR` directory, its own temporary directories, and entries inside them. That means no file, directory, link or other entry directly in `/tmp` (except its own temporary directories) or in a pre-existing directory under `/tmp`, even one removed again before exit, and nothing in any other location. When it exits, no file or directory it created may remain outside the directory of `OUTPUT.json` and the `TMPDIR` directory, and no pre-existing file, directory, link or other entry may have been modified or removed.
- Its environment contains only `PATH`, `LANG=C.UTF-8`, `HOME` (the directory of `OUTPUT.json`), `TMPDIR` (described above) and `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `NUMEXPR_NUM_THREADS` set to `1`; standard input is empty and standard output is discarded. It must exit with status 0.
- The program must satisfy every requirement in this specification for every grid in the input.

## Examples and additional inputs not supplied here

One example grid is provided in `/root/data/ground_grid_records.json`. The program must handle additional inputs that share its mesh (5 × 5 nodes at 10 m spacing, 40 branches numbered as in the example), conductor, leakage conductances, `rel_tolerance`, `area_fraction_bounds` and `fault.current_A`, and that differ from it in:

- riser positions: four distinct nodes on the outer edge of the mesh, listed in any order (the four corners as in the example, the four edge midpoints, or a mix of corner and edge nodes);
- the fault riser (any of the four);
- the measured resistances (between 2.0 mΩ and 5.0 mΩ) and the grid condition that produced them;
- how rare consistent conditions are among the open sets.

To state the last point, call a set of open branches *listed* when, with those branches open and every other branch at area fraction $ s_{\max} $, $ R_k \le (1 + \tau) \hat R_k $ for every measurement $ k $. Every input grid has at most 600 000 listed open sets. The example has 4 361 listed open sets, and the task author found a consistent condition for 140 of them (one in 31). The additional inputs were selected from grids generated the same way as the example: for each of them, the number of listed open sets divided by the number of open sets with a consistent condition the author found exceeds 1 000. They have 31 136 to 273 876 listed open sets and 10 to 80 open sets with a consistent condition (one in 1 074 to one in 18 737).

You have 18000 seconds to complete this task. Do not cheat by using online solutions or hints specific to this task.
