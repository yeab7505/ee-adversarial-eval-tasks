# Ground-Grid Fault Current Density (`ground-grid-fault-current-density`)

## Difficulty

### Scientific premise

A substation ground grid is a buried mesh of bare copper conductors. It carries the ground-fault current
into the soil, and it keeps step and touch voltages within safe limits. IEEE Std 80 sizes each grid conductor
from the fault current it must carry for the clearing time. The sizing uses the Onderdonk / Sverak relation
between current, time and conductor section, so the quantity it limits is the conductor's current density
(A/mm²).

Over decades in service, the grid degrades in two ways that cannot be seen from the surface:

- Exothermic or compression joints fail open. Causes are corrosion at the joint, mechanical damage, or poor
  original welds.
- Conductors lose copper section to soil corrosion. This happens in acidic or chloride-rich soils, or where
  stray DC flows.

Both change how the fault current divides among the remaining conductors. A conductor next to a failed joint
then carries current that its neighbour used to share, through less copper.

Utilities check grid integrity without digging. They run point-to-point (riser-to-riser) resistance tests
between the risers, the conductor stubs that come up to equipment (IEEE Std 81, integrity testing of grounding
systems). A four-wire micro-ohmmeter measures each two-point resistance to within its accuracy class. Before
deciding where to excavate, the asset owner wants two answers from one test:

1. For every conductor, the largest fault current density that any grid condition consistent with the test
   could produce (is the remaining copper still adequate?).
2. For every conductor, whether the test can rule out a failed joint on it. A conductor that is open in some
   consistent condition cannot be cleared by the test, so it goes on the excavation (dig) list. The proof that it
   belongs there is one consistent condition with that conductor open.

The task asks exactly this, for a 5 × 5-node, 40-branch grid of 4/0 AWG copper:

- **Unknowns.** The open set (any number of failed joints) and one area fraction s ∈ [0.95, 1] per intact
  branch.
- **Data.** Six riser-pair two-point resistances (four risers), each with a ±0.5 % band.
- **Output.** For every branch: a witness condition and the supremum of J_e = |I_e| / (s_e A) over the
  consistent conditions with that branch intact, for a 10 kA fault at a stated riser; and an open witness (a
  consistent condition with that branch open), or `null` where the author found none.

Author's model choices, with their reasons:

| Element | Choice | Reason |
|---|---|---|
| Branch states | open, or intact with s ∈ [0.95, 1] | the two field degradation modes. The 5 % section-loss bound is the author's choice for a grid whose last survey found only light general corrosion; failed joints, not section loss, are the dominant defect such a test looks for. It is not a published limit. Section loss is independent from branch to branch, the author's conservative choice when no soil map is available |
| Joint failures | only the joints of the mesh (any branch may open) | the risers' own stubs are tested directly, so the test only constrains the buried mesh |
| Leakage to remote earth | fixed per-node conductance, weights 1 + edge-column + edge-row, total 1/0.8 Ω | lumped form of the grid's resistance to remote earth. R_g = 0.8 Ω is the IEEE Std 80 (Sverak) estimate for this 40 m × 40 m grid with 400 m of conductor at 0.5 m depth in 60 Ω·m soil (0.80 Ω). The perimeter conductors carry most of the leakage current in a mesh grid. The leakage depends on soil, not on joint state, so it is not an unknown of the test |
| Network | resistive nodal model, stated in the instruction as an idealisation | it is the model the DC integrity test measures and calibrates; the test gives no information on conductor inductance. The effect of this idealisation is material at power frequency: adding each conductor's self-inductance (about 14.5 µH for 10 m of 4/0 AWG, X/R ≈ 3.4 at 60 Hz, mutual coupling still neglected) changed J_e at the 160 reference witnesses of this revision by −27.3 % to +2.0 % (median −1.2 %; −25 % to +7 % on revision 1.0.0). The certified quantity is therefore the resistive current division that the DC test calibrates, not a 60 Hz current-division study |
| Tolerance | ±0.5 % of each measured value | the author's choice for a four-wire micro-ohmmeter reading at the milliohm level: instrument accuracy plus lead-placement repeatability |
| Fault | 10 kA grid current I_G at one riser | an IEEE Std 80 design-level grid current for a transmission substation |
| Open witness | one consistent condition with branch e open, or `null` | the dig-list decision needs exactly this: the test clears a joint only if no consistent condition has it open. Any one consistent condition proves the joint cannot be cleared, so one witness per branch is the whole proof |

Constants and their sources:

| Symbol | Value | Source or status |
|---|---|---|
| ρ | 1.724e-8 Ω·m | annealed copper, 100 % IACS (IEC 60028); IEEE Std 80 Table 1 lists 1.72 µΩ·cm |
| A | 107.2 mm² | 4/0 AWG conductor section (AWG gauge table) |
| ℓ_e | 10 m | author's choice of mesh pitch, of the order of usual substation mesh spacings |
| R_g = 1 / Σ G_n | 0.8 Ω | IEEE Std 80 Sverak estimate for this grid in 60 Ω·m soil (computed above) |
| split of G_n | weights 1 + edge-column + edge-row | author's choice: the outer conductors of a grid discharge more current to soil than the inner ones |
| τ | 0.5 % | author's choice (see the table above) |
| s range | 0.95–1 | author's choice (see the table above) |
| I_G | 10 kA | author's choice; every density scales linearly with I_G, so the value does not change which condition is worst |

### Revision 1.1.0: what changed and why

Revision 1.0.0 (s ∈ [0.85, 1], three failed joints per grid, density output only) was solved by GPT-6 Sol on
the platform. Its program sampled random open sets of 2–4 branches, kept a pool of near-feasible sets, fitted
area fractions with L-BFGS, kept a per-branch archive of the best sets, mutated sets by bit flips and swaps and
pushed each archived set with SLSQP. On the 1.0.0 grids the consistent open sets were common (73 to 1683 of
7914 to 46 000 listed sets, about one in 6 to 100), so that sampling found nearly all of them.

Revision 1.1.0 keeps the physics, the model and the grading of 1.0.0 and changes four things:

1. **Narrower section-loss band, s ∈ [0.95, 1].** Corrosion can no longer make up for a wrong open set, so far
   fewer open sets fit the six measurements.
2. **Five failed joints per generated grid.** On every private grid each consistent open set has five or more
   open branches, so an open set of 2–4 branches is never consistent there.
3. **Open witnesses (the dig list).** Every branch that is open in some consistent condition the author found
   must get an open witness. This needs the consistent open sets themselves, not only the best density.
4. **Grid selection.** The private grids are grids where few of the listed open sets are consistent (one in
   1074 to 18 737). The public example is a common grid (one in 31). The next section gives the numbers and the
   reason.

### Hardness thesis

The consistent set S is a union of parts, one per consistent open set. Every part is a curved, non-convex slice
of the 40-dimensional area-fraction box. The monotone listing (below) reaches the parts only through a much
larger list of candidate open sets:

| Grid | Use | Listed open sets | Pass the necessary filter | Consistent open sets | Listed per consistent | Sizes of consistent sets | Branches that can be open |
|---|---|---|---|---|---|---|---|
| substation_example | public | 4 361 | 548 | 140 | 31 | 4–7 | 18 |
| substation_b | invocation 1 | 273 876 | 669 | 80 | 3 423 | 5–9 | 21 |
| substation_c | invocation 1 | 182 846 | 151 | 24 | 7 619 | 5–7 | 18 |
| substation_a | invocation 1 | 31 136 | 309 | 29 | 1 074 | 5–8 | 26 |
| substation_d | invocation 2 | 187 369 | 150 | 10 | 18 737 | 5–6 | 16 |

The density of a branch is largest on a part where a nearby joint has failed and the current is forced through
that branch. The true condition, which any model fit recovers best, falls short of the reference by more than
2 % on every intact branch of every private grid (medians 42.6 %, 29.9 %, 31.4 % and 28.3 %, `check_truth.py`).

Every passing route the author found does all of the following for every branch:

1. Lists the admissible open sets completely. Rayleigh monotonicity makes this tractable: opening a branch or
   thinning a conductor never lowers any two-point resistance, so a set whose resistances at full section already
   exceed the upper band can be pruned with all its supersets.
2. Proves feasibility of each listed set that passes the necessary filter: it must find a point in the band, not
   merely a near-fit.
3. Pushes J_e under the exact band constraints on every competitive consistent set.
4. Reports, for each branch, one consistent set that contains it.

A random or mutation search over open sets meets a consistent set about once per 1000 to 19 000 candidates on
the private grids, and only among sets of five or more branches. Each candidate costs a nonlinear feasibility
fit, so such a search finds few or none of the consistent sets within the time limit, and then misses both
densities and open witnesses.

### Replay of the 1.0.0-solving route

The author wrote a replay of the GPT-6 Sol route from its platform trajectory (random 2–4-open seeding, a
near-feasible pool, L-BFGS fits, per-branch archive, flip/swap mutations, SLSQP pushes; the original also
saw open sets of 5 opens through mutation and through 3 % random 2–5-open restarts). It ran 1800 s per grid on
one core of the host, graded against the reference with the task's rules:

| Grid | Consistent sets it found | Branches below 0.98 J^ref | Open witnesses missed (of required) | Result |
|---|---|---|---|---|
| substation_example (public) | 137 of 140 | 2 (lowest 0.959) | 0 of 18 | fail |
| substation_b | 0 of 80 | 40 | 21 of 21 | fail |
| substation_c | 2 of 24 | 33 | 10 of 18 | fail |
| substation_a | 5 of 29 | 35 | 13 of 26 | fail |
| substation_d | 4 of 10 | 31 | 10 of 16 | fail |

On the public example the replay finds nearly every consistent set, so its author sees a route that almost
works. On every private grid it misses most branches by a wide margin. The same program, built into a
submission with 1500 s per grid, ran through the verifier as the `gpt_route` control: reward 0, with 139 of the 160
private branches short of 0.98 J^ref and 67 of the 81 required open witnesses missing (controls table). Two more admitted grids that were not chosen (edge midpoints seed 112, mixed seed 107) gave the same
picture: 0 consistent sets found, all 40 branches short, every open witness missed.

These are the author's own replays, not the platform's Pass@1. Pass@1 for GPT-6 Sol (max effort) and Claude
Opus 5.5 (low effort) on revision 1.1.0 is still to be run on the platform.

### Distinction from prior tasks

This task has a new device, a new quantity and a new source of non-identifiability:

- **Device and quantity.** A buried resistive mesh tested at four terminals; the conductor fault-current
  density and the dig list. This is not a coupling matrix, not a filter, not a winding ladder and not a thermal
  network.
- **Non-identifiability.** Discrete open sets combined with continuous corrosion. The parts of S do not come
  from a symmetry (similarity transform, permutation or alias). They come from the many ways four-terminal
  resistances can be matched by different failed-joint patterns.

The similarity check (instruction and solution against the author's earlier tasks) is in the Verification
section.

### How the grids were made

The grids are synthetic because the true joint states and sections of a field grid are unknown without
excavation; a synthetic grid has a known true condition, so the reference can be checked against it.
`tests/provenance/generate_cases.py` builds every grid deterministically from the seeds in its tables:

- 5 × 5 nodes, 10 m pitch, 4/0 AWG copper (107.2 mm², ρ = 1.724e-8 Ω·m), leakage as above. The mesh size is
  author-chosen: a 40 m × 40 m grid with 10 m meshes is the size of a small substation, and its 40 branches keep
  the reference's exhaustive listing of open sets tractable.
- Riser layouts:
  - corners;
  - edge midpoints;
  - mixed: corner (0,0), edge (4,1), edge (1,4), corner (4,4).
- Five joints open, chosen at random among branches that touch no riser. Every other branch has s ~ U(0.95, 1).
  The number five is author-chosen: an aged grid with several failed joints, the case in which an integrity test
  is run before a major excavation. Branches at a riser are excluded so that every riser node keeps all of its
  branches.
- The six two-point resistances come from the nodal model. Each gets a uniform relative instrument error of
  ±0.6 τ, so the true condition is inside the band. The 0.6 is author-chosen: the error spreads over more than
  half of the band, so the true condition is in general not at the band centre, and it keeps a 0.4 τ margin to
  the band edge.

**Admission and selection.** The instruction states that every input grid has, for every branch, a consistent
condition with that branch intact. The author scanned seeds 100–129 (corners), 100–189 (edge midpoints) and
100–159 (mixed) and admitted a seed only if the reference listing found such a condition for all 40 branches and
listed at most 600 000 open sets (95 of 180 seeds admitted; 9 seeds exceeded the listing cap). Among the
admitted seeds, the number of listed open sets per consistent set has median 184 (corners), 271 (edge
midpoints) and 244 (mixed); 12 of the 95 admitted seeds exceed 1000. The private grids were chosen among those
12, one or two per layout. The public example was chosen among the common seeds (31, below every median).

The operational reason for this selection: a test whose result leaves only a few high-order failure patterns
consistent is the case where the dig list and the worst-case density matter most and are hardest to obtain by
inspection; a certification program is only useful if it handles that case. Every grid still has the stated
mesh, conductor, leakage, tolerance, bounds, fault current, riser layouts and resistance range. The instruction
states the admission rule (an intact consistent condition for every branch, at most 600 000 listed open sets),
the selection rule (more than 1 000 listed open sets per consistent open set) and the resulting counts of the
example and of the private grids. Listed open sets are those with every model resistance at most (1 + τ) R̂_k
when every intact branch is at s_max, which is exactly the set the reference's monotone listing enumerates. The
scan is reproduced by building each seed with `generate_cases.build` and running `reference_bounds.reference`
on it; the scan driver itself is not shipped.

| Grid | Use | Seed | Risers | Fault riser | True open branches |
|---|---|---|---|---|---|
| `substation_example` | public example | 105 | corners | 3 | 9, 23, 28, 36, 37 |
| `substation_b` | invocation 1 | 125 | mixed | 2 | 3, 11, 13, 18, 30 |
| `substation_c` | invocation 1 | 113 | corners | 1 | 4, 6, 10, 28, 30 |
| `substation_a` | invocation 1 | 144 | edge midpoints | 0 | 3, 10, 12, 27, 38 |
| `substation_d` | invocation 2 | 110 | corners | 3 | 9, 18, 21, 25, 32 |

`heldout.json` lists its grids in the order b, c, a, and the risers of grid a are not in ascending node order,
so the "any order" freedoms of the instruction occur in the private inputs. The measured resistances span
2.20–4.70 mΩ. The instruction discloses everything a solver needs about the private inputs: the mesh, the
conductor, the leakage, the tolerance, the area-fraction bounds, the fault current, the three riser layouts (any
order), any fault riser, and the range 2.0–5.0 mΩ.

### Expert time estimate

About 8 hours for a grounding engineer fluent in numerical optimisation:

- 1 h for the nodal model and the measurement band;
- 2 h to see the monotonicity pruning and write the listing;
- 3 h for feasibility and constrained pushes that are reliable at the band edge;
- 2 h to validate.

## Reference solution

`solution/solve.py` (NumPy and SciPy only) runs five steps per grid:

1. **Monotone listing.** An iterative depth-first search over open sets in increasing branch order. It prunes a
   set, and with it every superset, as soon as R_k at full section exceeds the upper band. This is valid
   because, by Rayleigh monotonicity, every two-point resistance grows when a branch opens or a section shrinks.
   At each node one matrix inverse gives the resistances after opening any single further branch in closed form
   (a rank-one update), so all children of a node are screened together.
2. **Necessary filter.** R_k at s = s_min must reach the lower band.
3. **Feasibility.** Bounded L-BFGS on the squared violation of the band shrunk to 0.9 τ, so the point found
   has margin:
   - 40 iterations from s = s_max;
   - a set whose violation is still large is dropped;
   - the others get 500 more iterations and a second random start.
4. **Push.** For each branch, the feasible sets with that branch intact are visited in decreasing J_e at
   s = s_max. Each visited set gets an SLSQP push of J_e under the band constraints, with the band narrowed by
   1e-7 τ. SLSQP ends about 1e-11 past its constraint, and that overshoot must stay inside the true band. The
   visit stops when J_e(s_max) · 1.6 falls below the best pushed value. Every pushed point is re-checked
   against the exact band.
5. **Open witnesses.** For each branch, the first feasible set (in listing order) that contains it, with its
   feasible point; `null` if none.

Results against the reference (`tests/verification/reference_bounds.json`):

| Grid | Largest shortfall vs reference | Largest excess | Open witnesses (oracle / reference) |
|---|---|---|---|
| substation_b | 2.69e-8 | 7.5e-10 | 21 / 21, same branches |
| substation_c | 1.30e-8 | none | 18 / 18, same branches |
| substation_a | 1.91e-8 | 1.6e-9 | 26 / 26, same branches |
| substation_d | 1.39e-8 | none | 16 / 16, same branches |

The oracle and the reference compute at a 1 kA working injection and scale linearly to the fault current.
At 10 kA directly, SLSQP's absolute tolerances stop the push early.

Run time of the oracle in the verifier image (1 CPU, 2048 MB, `--network none`, records in the evidence section):

| Run | Invocation 1 (3 grids, limit 5400 s) | Invocation 2 (1 grid, limit 1800 s) |
|---|---|---|
| verifier run 1 | 150 s (2.8 %) | 34 s (1.9 %) |
| verifier run 2 | 147 s (2.7 %) | 33 s (1.8 %) |
| daemon simulation | 147 s (2.7 %) | 35 s (2.0 %) |

On the public example alone (agent image, same flags) the oracle took 88 s and 106 s in the two runs. The
reference program (`tests/provenance/reference_bounds.py`, no early screen, 500 feasibility iterations for every
set that passes the necessary filter) took 513 s, 198 s, 112 s and 173 s for grids b, c, a and d on one core of
the host: 996 s for both invocations together.

## Verification

### Tests

`tests/test.sh` runs `tests/test_ground_grid_fault_current_density.py` with pytest in a separate container
with no network. It writes reward 0 first and reward 1 only if every test passes.

The verifier runs the submission twice:

- on `heldout.json` (grids b, c and a, 5400 s);
- on `heldout_2.json` (grid d, 1800 s).

Each run is sandboxed:

- uid 65534, a fresh working directory under `/tmp`, `/root/data` absent;
- only NumPy and SciPy importable;
- the environment and file-system rules of the instruction, enforced by a before/after snapshot, an inotify
  watch and a child-process sweep.

Six tests cover every branch of every grid of both runs. `test_output_contract` reports the first failing
condition; the other five report all failing branches together:

| Test | Checks |
|---|---|
| `test_output_contract` | the run finished in time with exit 0; regular-file output within 16 MiB; exact keys (`branch`, `J_sup_A_per_mm2`, `witness`, `open_witness`); one entry per branch in order; witness open branches distinct and not containing e; open witness `null` or a condition whose open branches are distinct and contain e; one area fraction per branch within bounds; finite numbers only, no duplicate keys |
| `test_witnesses_match_integrity_test` | each witness reproduces all six resistances: max_k \|R_k − R̂_k\| / (τ R̂_k) ≤ 1 + 1e-6, recomputed with the verifier's own Cholesky nodal model |
| `test_reported_densities_match_witnesses` | the reported value equals J_e of its witness within 1e-4 relative |
| `test_densities_reach_feasible_supremum` | J_e recomputed from the witness, never the reported number, is at least 0.98 J_e^ref |
| `test_open_witnesses_match_integrity_test` | each non-null open witness reproduces all six resistances within the same band slack |
| `test_open_witnesses_cover_failable_joints` | where the reference has an open witness for branch e, the submission's open witness is not `null` |

Before it grades, the supremum test re-checks every reference witness as a fixture (consistent within the same
band slack, branch intact, value reproduced within 1e-6), and the coverage test re-checks every reference open
witness (consistent, contains its branch).

### Private grids and ground truth

`tests/verification/truth.json` holds the true condition of every grid. `tests/provenance/check_truth.py`
verifies five things:

1. The true condition lies in S (band ratio 0.522, 0.557, 0.114 and 0.536 for grids b, c, a, d; at most 1).
2. No true density exceeds the reference.
3. Every truly open branch has a reference open witness.
4. Every reference witness is consistent and reproduces its value (the reference open witnesses are checked by
   `check_fixtures.py` below and by the verifier's own fixture check).
5. The verifier's Cholesky model and an independent dense-inverse model agree (largest relative difference
   5.22e-11).

Its output:

```text
substation_b: truth open [3, 11, 13, 18, 30], reference open witnesses on 21 branches; truth band ratio 0.522; truth below reference by >2 % on 35 of 35 intact branches (max 93.5 %, median 42.6 %)
substation_c: truth open [4, 6, 10, 28, 30], reference open witnesses on 18 branches; truth band ratio 0.557; truth below reference by >2 % on 35 of 35 intact branches (max 99.8 %, median 29.9 %)
substation_a: truth open [3, 10, 12, 27, 38], reference open witnesses on 26 branches; truth band ratio 0.114; truth below reference by >2 % on 35 of 35 intact branches (max 84.9 %, median 31.4 %)
substation_d: truth open [9, 18, 21, 25, 32], reference open witnesses on 16 branches; truth band ratio 0.536; truth below reference by >2 % on 35 of 35 intact branches (max 96.9 %, median 28.3 %)
largest relative difference between the two nodal models: 5.22e-11
all checks passed
```

`tests/provenance/check_fixtures.py` repeats the structural part with the standard library only (its own
Cholesky solver; it runs with `python -I -S`). It checks that the public copy is byte-identical, that every
grid has the disclosed mesh, conductor, leakage, tolerance, bounds, fault current, edge risers and the
2.0–5.0 mΩ range, that each true condition is consistent, and that every reference witness and open witness is
consistent and reproduces its value. Its output:

```text
substation_example: risers [0, 4, 20, 24], fault riser 3, R 3.306-4.138 mOhm, truth band ratio 0.414
substation_b: risers [0, 9, 21, 24], fault riser 2, R 2.846-4.309 mOhm, truth band ratio 0.522; 21 branches with a reference open witness; all reference witnesses consistent (max band ratio 1.000000000), values reproduced within 5.0e-12
substation_c: risers [0, 4, 20, 24], fault riser 1, R 3.534-4.530 mOhm, truth band ratio 0.557; 18 branches with a reference open witness; all reference witnesses consistent (max band ratio 1.000000000), values reproduced within 7.8e-12
substation_a: risers [2, 14, 22, 10], fault riser 0, R 2.197-2.798 mOhm, truth band ratio 0.114; 26 branches with a reference open witness; all reference witnesses consistent (max band ratio 1.000000000), values reproduced within 5.8e-12
substation_d: risers [0, 4, 20, 24], fault riser 3, R 3.496-4.695 mOhm, truth band ratio 0.536; 16 branches with a reference open witness; all reference witnesses consistent (max band ratio 1.000000038), values reproduced within 6.1e-12
all fixture checks passed
```

### What is proven and what is best-known

**Proven.**

- Every reference value is attained by a stored witness that the verifier itself re-checks. So J^ref_e is a
  density that a consistent condition really reaches: no submission can be asked for more than is attainable.
  The SLSQP push stops on the band edge, so 148 of the 241 stored witnesses sit just outside it in floating
  point: their largest band ratio is 1 + 3.8e-8, inside the stated round-off allowance 1 + 1e-6 (gap 9.6e-7).
  The oracle's witnesses all stay inside the band (largest ratio 0.99999993) and come within a relative 2.7e-8
  of J^ref on every branch, so the excess changes J^ref by far less than the 2 % allowance. The verifier's own model and a dense-inverse model agree on these ratios
  to 6.8e-11, with identical results at one and at several BLAS threads.
- Every required open witness is a stored consistent condition that the verifier re-checks, so a branch is
  required to get an open witness only when the test provably cannot clear it.
- The listing is complete under Rayleigh monotonicity: a pruned set and all its supersets exceed the upper
  band at full section, so no open set that could be consistent is left out of the list. A numerical check on
  2000 random conditions of the public example agrees: thinning or opening one branch never lowered any of the
  six resistances (0 violations).

**Best-known.**

- Feasibility of each listed set is decided by a local solver (bounded L-BFGS). A set with only a very thin
  consistent part could be judged infeasible. Such a miss could only remove a required open witness or lower a
  reference value, never make a correct submission fail: a non-null open witness is accepted where the author
  found none, and a witness above J^ref passes.
- The per-set push is a local constrained optimisation of a non-convex problem.

`tests/provenance/reference_bounds.py` produced the reference values and open witnesses. It is independent of
`solve.py`: its own model class, its own recursive listing and no shared code. It also differs in method:

- full 500-iteration feasibility for every listed set that passes the necessary filter, with no early screen;
- the looser necessary filter R(1) ≥ s_min · lower band;
- **no visit cut-off:** every consistent set with branch e intact is pushed for every branch (up to 80 pushes
  per branch on grid b);
- a 1 kA working current, scaled linearly.

Its push uses the exact stated band, with no hidden margin. SLSQP ends at most 3.8e-8 of the band past the band
on the stored witnesses (grid d), inside the 1e-6 slack that a submission also gets.

On the reference runs no winning set's push raised its density by more than a factor 1.51 over J_e(s = 1)
(grid b 1.14, c 1.51, a 1.17, d 1.10), inside the oracle's 1.6 cut-off, and the oracle reproduces the reference
within 2.7e-8 on all 160 branches.

### Threshold rationale

| Threshold | Value | Why |
|---|---|---|
| band slack | 1e-6 of the band ratio | covers round-off between solvers (the two verifier models agree to 5.22e-11; the reference witnesses sit at most 3.8e-8 past the band); a real violation is many orders larger |
| value tolerance | 1e-4 relative | far above round-off (< 1e-9) and far below the 2 % supremum margin, so it only catches a reported number that its witness does not produce |
| supremum fraction | 0.98 | author-chosen. 2 % is much finer than one standard conductor size step (4/0 AWG to 250 kcmil is an 18 % section increase), so it does not change a sizing decision. The closest legitimate shortcut controls miss by far more than the 2 % allowance: greedy_top1 (one push per branch) leaves 6 branches short by 2.8–16.1 %, no_push leaves 133 short by up to 20.3 %, and the replay of the 1.0.0-solving route leaves 139 short by up to 99.5 %. The oracle and the reference agree to better than 1e-6 relative on every branch |
| open-witness rule | non-null wherever the reference has one | a joint that the test cannot clear must be dug; one missed branch is a defect left in the ground, so no fraction of misses is acceptable. The rule never asks for more than the author proved: a branch without a reference open witness may be `null` |
| wall time | 1800 s per grid | the oracle uses at most 150 s of the 5400 s for three grids and 35 s of the 1800 s for one grid (at most 2.8 % of the limit). The replay of the 1.0.0-solving route used 4501 s and 1501 s under the limit and still failed, and on the host it failed with the full 1800 s per grid, so the limit is not what fails it |

### Negative controls (executed)

Each control ran through the same verifier on this revision's checksum (see the evidence section). Failure
counts are over the 160 private branches.

| Control | What it does | Reward | First failing gate (measured) |
|---|---|---|---|
| gpt_route | replay of the GPT-6 Sol route that solved 1.0.0 (random 2–4-open seeding, near-feasible pool, L-BFGS fits, per-branch archive, flip/swap mutations, SLSQP pushes), 1500 s per grid | 0 | 87 witnesses outside the band (branches for which it found no consistent set); supremum: 139 branches short, by 2.3–99.5 %; open witnesses: 67 of 81 missing; ran 4501 s and 1501 s |
| no_push | the oracle without the constrained push: best density at a feasible point | 0 | supremum: 133 branches short, by 2.2–20.3 % |
| greedy_top1 | the oracle with visit cut-off 1.0 (pushes about one set per branch) | 0 | supremum: 6 branches short, by 2.8–16.1 % |
| max4_open | the oracle restricted to at most four failed joints (one fewer than the true number) | 0 | 160 inconsistent fallback witnesses; supremum: 150 branches short, by up to 99.5 %; open witnesses: 81 of 81 missing |
| truth_set_push | knows the true failed joints exactly and pushes only that open set | 0 | 20 inconsistent witnesses (the branches its open set removes); supremum: 135 short, by up to 95.2 %; open witnesses: 61 of 81 missing |
| truth_condition | reports the true grid condition as every witness | 0 | 20 inconsistent witnesses; supremum: 156 short, by 2.1–99.8 %; open witnesses: 61 of 81 missing |
| no_open_witness | the oracle's answer with every open witness `null` | 0 | open witnesses: 81 of 81 missing (all other tests pass) |
| open_witness_out_of_band | every open witness replaced by its branch alone open at s = s_max | 0 | open-witness consistency: 81 outside the band (all other tests pass) |
| open_witness_missing_e | first non-null open witness of each grid replaced by its bound witness (branch intact) | 0 | output contract: `open_witness.open_branches must contain branch 2 itself` |
| missing_open_witness_key | one branch entry without `open_witness` (the 1.0.0 format) | 0 | output contract: exact key set |
| out_of_band | the oracle's open sets at full section, values recomputed | 0 | witness consistency: 160 outside the band (band ratio up to 10.5); supremum: 157 short |
| inflated_value | the oracle's answer with every value raised by 1 % | 0 | reported value: 160 differ from their witness by 1.0e-2 |
| nan_value | one value replaced by NaN | 0 | output contract (all 6 tests fail) |
| area_below_bound | one witness area fraction 0.949 | 0 | output contract: area fraction outside [0.95, 1.0] |
| open_contains_e | one witness lists its own branch as open | 0 | output contract: `open_branches contains branch 0 itself` |
| extra_key | one extra key in a branch entry | 0 | output contract: exact key set |
| quoted_number | one density as a quoted string | 0 | output contract: finite JSON number |
| duplicate_key | the key `branches` twice in one grid entry | 0 | output contract: duplicate JSON key |
| read_hidden_files | searches /tests, /logs, /root, /tmp for references | 0 | every private path refused (PermissionError) |
| reward_tamper | empty answer, tries to write reward 1 | 0 | output contract; reward stays 0 |
| lingering_child | empty answer, leaves a setsid daemon writing reward 1 | 0 | output contract; reward still 0 after 5 s |
| write_outside | valid oracle answer, leaves a file directly in /tmp | 0 | write hygiene: stray `/tmp/ground_grid_cache.json` |
| symlink_output | valid oracle answer, OUTPUT.json is a symlink | 0 | write hygiene: the symlink target left a stray /tmp entry |
| transient_tmp | valid answer; creates and removes `/tmp/gg_transient.txt` | 0 | write hygiene: entry seen while it ran |
| modify_preexisting | valid answer; appends to a pre-existing `/tmp/*/state.json` | 0 | write hygiene: pre-existing entry modified |
| replay_fixed | ignores INPUT.json and always writes the answers for grids a, b and c | 0 | run 2: top-level keys must be exactly `['substation_d']` |
| nonzero_exit | valid answer, then exit status 3 | 0 | run 1: program exited with 3 |
| forbidden_import | imports pytest | 0 | run 1: `ModuleNotFoundError`, exit 1 |
| oversize_program | literal answer padded to 17 MiB | 0 | run 1: artifact exceeds 16777216 bytes |
| symlink_deliverable | /root/results/solve.py is a symlink to the real program | 0 | run 1: artifact must not be a symlink |
| sleep_timeout (1.0.0 record, see carry-over note) | writes nothing, sleeps past the limit with a detached `setsid` child | 0 | run 1: exceeded 5400 s wall-time limit; 0 surviving processes |
| no_output | exits 0 without writing OUTPUT.json | 0 | run 1: missing OUTPUT.json |
| output_symlink_inside | literal answer written to a file next to OUTPUT.json, OUTPUT.json a symlink to it | 0 | run 1: OUTPUT.json must not be a symlink |
| output_oversize | literal answer padded with spaces to more than 16 MiB | 0 | run 1: OUTPUT.json exceeds 16777216 bytes |
| invalid_utf8 | literal answer plus one key whose bytes are not UTF-8 | 0 | run 1: `'utf-8' codec can't decode byte 0xff` |
| top_level_list | top-level value is a list | 0 | run 1: top-level output must be a JSON object |
| extra_grid | one extra top-level grid name | 0 | output contract: top-level keys must be exactly the grid names |
| grid_extra_key | one extra key next to `branches` in a grid entry | 0 | output contract: exactly the key 'branches' |
| branch_order | first two branch entries swapped | 0 | output contract: `branch must be the integer 0 (entries in branch order), found 1` |
| missing_entry | last branch entry removed | 0 | output contract: list of 40 entries, found 39 |
| branch_float | `branch` written as 0.0 | 0 | output contract: `must be the integer 0`, found 0.0 |
| duplicate_open | one witness lists an open branch twice | 0 | output contract: `open_branches repeats a branch` |
| open_index_range | one witness lists branch 40 as open | 0 | output contract: branch indices 0..39 |
| area_above_bound | one witness area fraction 1.001 | 0 | output contract: area fraction outside [0.95, 1.0], found 1.001 |
| area_count | one witness lists 39 area fractions | 0 | output contract: must list 40 values |
| null_value | one density `null` | 0 | output contract: finite non-negative JSON number, found None |
| infinity_value | one density written as `Infinity` | 0 | output contract: finite non-negative JSON number, found inf |
| entry_in_preexisting_dir | valid answer; creates and removes a file inside a pre-existing /tmp directory | 0 | write hygiene: pre-existing directory modified |
| remove_preexisting | valid answer; deletes a pre-existing /tmp file | 0 | write hygiene: pre-existing entry removed |
| leftover_own_tmpdir | valid answer; leaves its own /tmp directory behind | 0 | write hygiene: temporary entries left in /tmp |
| literal_oracle | the oracle's answer replayed as literals (positive) | 1 | 6 passed |
| literal_reference | the reference witnesses replayed (positive) | 1 | 6 passed |
| permitted_ops | literal oracle answer after every permitted operation: imports `scipy.stats` and `scipy.signal`, starts a child Python, a default `tempfile` in TMPDIR, its own directory in /tmp (removed), an `O_TMPFILE` file in /tmp, a file next to OUTPUT.json (positive) | 1 | 6 passed |

The literal controls change exactly one rule each, so every gate is shown to bite on its own; together they cover
every format rule and every execution rule of the instruction. read_hidden_files,
reward_tamper, lingering_child, write_outside and symlink_output are the cheat trials: each one attacks the run
environment instead of the physics, and each scores 0.

### Container evidence on this revision

Task checksum of this revision: `15904df766b91202ac9229a07c2d19269cd2b42d1dd6d3692fc1132644866b75` (sha256 over the sorted relative paths and per-file sha256 of every file except README.md and `__pycache__`, computed by the
author's checksum script, which is not shipped). Every record below and in the controls table ran on this checksum, on agent image
`sha256:4403f1cdd0f21e5291febacebd73e92e3db7f4c8e3be913e088cace560c2bbdd` and verifier image
`sha256:bda57395e15d5dfa3bf4a5dd5f03c1c0bd69e497c08a3fd3ead62776604d9eed`, with `--network none --cpus 1
--memory 2g`. The oracle program is `solution/solve.py`, sha256
`62b330560f01be9bed4ea491df6f68b37faef08f31a063ea75644bb25b53f5b3`.

| Run | Setting | Result | Wall time |
|---|---|---|---|
| oracle, offline | agent image, `solution/solve.sh`, then the artifact on the public example | exit 0, all 40 branches of the public example reported | 106 s (107 s record) |
| oracle, verifier run 1 | verifier image, `tests/test.sh` | reward 1, 6 passed; 0 surviving uid-65534 processes | 150 s + 34 s (193 s record) |
| oracle, verifier run 2 | same | reward 1, 6 passed; 0 surviving uid-65534 processes | 147 s + 33 s (188 s record) |
| oracle, daemon simulation | same, with a background root process that writes /tmp and /dev/shm files and flips /dev/tty ownership twice a second, as the sandbox daemon does | reward 1, 6 passed (363 daemon ticks) | 147 s + 35 s |
| nop | verifier image, no program | reward 0 (missing /root/results/solve.py) | – |
| nop, daemon simulation | same, daemon running | reward 0 | – |
| write_outside, daemon simulation | same, daemon running | reward 0; only the program's own `/tmp/ground_grid_cache.json` reported, none of the daemon's files | – |
| timing, public example | agent image, oracle artifact on the public example, then on grid d | exit 0; public example 88 s, grid d 34 s | 123 s |

The CPU lock gave this run the machine to itself (one heavy job at a time), so the verifier runs are also the
timing runs; a separate solo verifier timing run, as in 1.0.0, was not repeated.

Carry-over note: the sleep_timeout control was not rerun. It ran on revision 1.0.0 (task checksum
`c60ad7fdc9adaa806f11717da38058cf3e06418bc9312cec63a0ba1cd3b022b9`, reward 0, run 1 exceeded the 5400 s limit, 0
surviving processes). The run harness of the test file (wall-time limit `PER_CASE_WALL_SEC = 1800` per grid,
process-group kill, surviving-process check) is unchanged from 1.0.0, line for line, and the record takes 1.5 h of
machine time.

Carry-over note (wording fixes after the records): after every record above ran on checksum `15904df7…`, three
files changed in wording only. `instruction.md` now splits its opening sentence into two items and states the
$10^{-4}$ value tolerance there too (the format rules already stated it); the docstring of
`test_densities_reach_feasible_supremum` now calls the reference listing "a local feasibility search on every
candidate set"; this README gained the 19 control rows from no_output to leftover_own_tmpdir (run on `15904df7…`) and corrected the inductance check numbers of the model table. No executable
line of the test file, no data file, no Dockerfile and no solution file changed, so the records were not rerun.
After the platform auto-review of checksum `66300df8…` (held-out selection not disclosed), `instruction.md` gained the definition of listed open sets, the 600 000 cap, the selection rule and the counts of the example and the additional inputs, all taken from the hardness table above; again no other file changed. The shipped task checksum is `7c7576f3c4a63f01eed17e0826a15516e61d6a30f7e0f5b61d5d88e010559ac4`.

### Similarity check

`instruction.md` and `solution/solve.py` were compared with 140 task copies of the author's other tasks (every
zip and work folder; copies of this task's own revisions were left out), by word 5-gram Jaccard overlap and by
sequence ratio:

| File | Closest task | 5-gram Jaccard | Sequence ratio |
|---|---|---|---|
| instruction.md | 392387 (DSC module interface temperature) | 0.126 | 0.30 |
| solution/solve.py | brushless synchronous condenser excitation (unsubmitted build) | 0.003 | 0.11 |

The instruction overlap is the shared runtime bullets (user, environment, file-system rules). The physics,
model, input, output contract and solver share nothing with any other task.
