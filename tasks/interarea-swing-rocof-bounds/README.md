# interarea-swing-rocof-bounds

The task: identify the 17 tie synchronising coefficients of an aggregated ten-area power system from a probing measurement (a power modulation in area 0, with the frequency recorded by a PMU in the neighbouring area 1: 491 complex readings from 0.05 to 2.5 Hz, each within 0.3 % + 2e-5 mHz/MW). Then report the peak 500 ms rate of change of frequency (RoCoF) of every area after a generator trip in a third area, and certify a lower and an upper bound on each area's peak RoCoF, with witnesses, over every coefficient vector that the measurement admits. It is filed under Engineering Sciences / Electrical Engineering / Power system dynamics and frequency stability.

| Author | Email | Organization | Expert time estimate |
|---|---|---|---|
| Yeabsira Tariku | - | independent | 16–20 hours |

## Difficulty

Loss-of-mains relays trip on the local RoCoF measured over a 500 ms window, with settings of 0.5–1 Hz/s. After a large generator trip, the local RoCoF of an area is the system-average (centre-of-inertia) RoCoF plus the inter-area swings, and the swings depend on the tie strengths. For a planned contingency the operator needs the lowest and the highest local RoCoF each area can see over every system its measurements cannot rule out: the highest decides whether relays in that area are at risk, the lowest whether a RoCoF-triggered fast frequency response there can be relied on. That is bounded-error (set-membership) estimation, and the probing measurement decides what "cannot rule out" means. Probing is how inter-area dynamics are measured in practice: in the WECC probing tests the Pacific DC Intertie modulates its power and PMUs elsewhere record the frequency.

The task requires, per system:

- the swing model of an aggregated multi-area system (weighted Laplacian of the ties, uniform damping per unit inertia), its probing transfer function between two different areas, and its step response to a trip with the windowed RoCoF;
- a rational fit of a response with nine lightly damped mode pairs (1.7–6.5 % damping), some of them weakly observed at the PMU;
- recognising, without being told how, what a transfer measurement between two areas cannot determine;
- enumerating the coefficient vectors that reproduce the measurement exactly, including those that random starts almost never reach;
- global optimisation of 20 peak-over-time functionals over a feasible set with 60–254 disjoint parts, with witnesses that survive an independent recomputation.

The scientific crux is in what a transfer measurement between two areas can see:

- **The response fixes only modal data, and fewer than a driving-point measurement would.** With uniform damping per unit inertia, $G(s) = 10^3 (s/2\pi) \sum_r \phi_r(a)\phi_r(b) / (s^2 + \alpha s + \lambda_r)$, where $\lambda_r$ and $\phi_r$ are the eigenvalues and mass-normalised modes of $M^{-1}\mathcal L(K)$. The measurement fixes the nine nonzero $\lambda_r$ and the nine products $\phi_r(a)\phi_r(b)$, one of which follows from the others because they sum to zero for $a \ne b$: 17 numbers for 17 coefficients. The participations $\phi_r(a)^2$ and $\phi_r(b)^2$ are not fixed separately, so the exact solutions are not the orbit of a matrix group and have no closed-form listing. The square matching equations have finitely many real solutions: exact twins, systems on the same ties with different coefficients and the same $G(F)$ at every frequency. Each one is a part of the feasible set $\mathcal S$ with exactly the slack of the true system.
- **The RoCoF depends on which twin is built.** The response from the trip area to the other areas is not fixed by the measurement. Across $\mathcal S$ the peak RoCoF of one area varies by a factor of up to 6.9, and the 20 extremes of a system sit on many different twins. The true system, offered as every witness, misses 19, 20 and 19 of the 20 extremes gates; even pushed inside its own part it falls short by 3.7–160 $\Delta$ (program (a) below).

  | Private system | Parts of $\mathcal S$ | Trip | Widest area: $Q_i$ over $\mathcal S$ (Hz/s) | True | Second widest | True | Rare extremes |
  |---|---|---|---|---|---|---|---|
  | ia_lot_14 | 60 | area 3, 1190 MW | area 7: [0.085, 0.297] | 0.098 | area 4: [0.082, 0.238] | 0.218 | 9 |
  | ia_lot_27 | 79 | area 2, 1730 MW | area 5: [0.073, 0.295] | 0.084 | area 6: [0.106, 0.419] | 0.125 | 13 |
  | ia_lot_33 | 254 | area 3, 1220 MW | area 4: [0.068, 0.465] | 0.082 | area 5: [0.079, 0.408] | 0.128 | 18 |

  (All ten areas of every system are in `tests/verification/reference_bounds.json`. "Rare extremes" counts the extremes reached by at most 0.03 % of each half of the 600 000-start search of the instruction.)

- **The extremal parts are rare.** In the 600 000-start search (300 000 log-uniform over 400–4000 MW/rad, 300 000 over 40–40 000 MW/rad), the rarest extremes are reached by (1, 3), (1, 16) and (0, 3) starts of the two halves on the three systems. A multistart that stops when it has "many" solutions misses them. Most of these parts lie close to other parts in log K and are reached by expanding from known solutions; the few isolated ones are reached more often from the stated range than from the range of the true values.
- **Weak modes.** Some modes reach the PMU with a modal product of only 2–7 % of the largest. The rational fit has to resolve all nine, because the coefficient vectors are matched to the nine fitted eigenvalues and products.
- **Generic searches fail.** Shortcuts measured on the shipped private data (verifier functions, shipped references; for every missed gate, the shortfall of the recomputed witness value in units of $\Delta$; v = lower, ^ = upper):

  | Program | ia_lot_14 | ia_lot_27 | ia_lot_33 |
  |---|---|---|---|
  | (a) The true system's own part only, every bound pushed inside it (no twins) | 17/20 missed, up to 82 | 20/20, up to 71 | 19/20, up to 160 |
  | (b) Batched Levenberg–Marquardt (200 starts per batch, 150 iterations), 20 000 log-uniform starts over 400–4000 MW/rad, every twin found pushed | 5/20 (0v 5.9, 1^ 3.0, 4v 3.1, 6v 2.7, 7v 4.8) | 4/20 (1v 1.0, 2^ 4.6, 3v 6.6, 5^ 3.8) | 9/20 (1v 18.8, 2v 16.0, 9v 8.0, …) |
  | (c) `scipy.optimize.least_squares` (trf) from 1500 log-uniform starts over 400–4000 MW/rad on the modal data, every twin found pushed | 9/20 (3v 17.8, 6v 10.5, 0v 6.7, …) | 13/20 (7^ 13.9, 8v 11.9, 3v 6.6, …) | 18/20 (1v 25.8, 5^ 22.1, 2v 20.0, …) |
  | (d) The reference census itself, 60 000 starts over 400–4000 MW/rad only, no expansion | 1/20 (0v 5.9) | 1/20 (5^ 1.2) | 7/20 (1v 18.8, 2v 16.0, 3^ 4.7, …) |

  Each program misses at least one gate and so gets reward 0.

The public example cannot be used to calibrate an answer. It has the same kind of twins (29 parts) but no published bounds, and its extremes are easier to reach by random starts than those of the private systems, which were selected by the rarity property.

**Physical premise.** Each area is one coherent machine group, and two areas interact only through the listed tie corridors; the classical aggregated model (Kundur, ch. 12; Chow, coherency-based reduction) has no coupling between areas without a corridor. Couplings on the 28 pairs without a corridor would show in the response: 1e-5 of the median tie coefficient (about 0.02 MW/rad) on every such pair changes $G$ by at most 0.16 of the error bound, 1e-4 by 1.6 and 1e-3 by 16 times the bound, so the measurement itself rules out unlisted corridors of more than about 1e-4 of a tie. The damping is a uniform rate per unit inertia (load and governor damping proportional to the committed inertia), the standard assumption that keeps the modal form exact. The trip is a step loss from rest, and the 3 s window ends before primary frequency response delivers a large share of its power.

The data are synthetic and generated from the stated equations, so the truth is known by construction while the identifiability and numerical difficulties of real probing identification remain. Inertias are 89–774 MW s²/rad (an area of 2.8–24 GVA at H = 5 s), true coefficients 483–3822 MW/rad (equivalent tie reactances of about 40–330 Ω at 400 kV, machine reactances included), modal frequencies 0.31–1.2 Hz with 1.7–6.5 % damping, |G| from 3.5e-4 to 0.49 mHz/MW, trips of 1190–1730 MW, and true peak RoCoF 0.08–0.49 Hz/s. The private systems are supplied under renamed keys and in a different order.

The expert estimate is 16–20 hours: model formulation (probing transfer function, windowed RoCoF), rational identification with weak modes, recognising that a transfer measurement fixes only eigenvalues and modal products, enumerating the exact solutions including the rare ones, set-membership formulation, global search of a peak-over-time functional, witnesses, and validation.

## Reference solution

`solution/solve.py`, per system:

1. **Rational fit.** With $u = s^2 + \alpha s$, $y = 2\pi G/(10^3 s) - \rho_0/u = \sum_{r \ge 1} \rho_r/(u + \lambda_r)$, $\rho_0 = 1/\sum M$. Vector fitting in $u$ with real poles, weighted by the error bound, then Levenberg–Marquardt on the normalised complex errors with $\sum_r \rho_r = 0$ imposed.
2. **Census.** Batched Levenberg–Marquardt on the 17 log-coefficients, matching the nine fitted eigenvalues and the nine products of the orthonormal modes (stalled starts dropped after 120 and 300 iterations). Each cycle runs 60 000 random log-uniform starts (a quarter over 400–4000 MW/rad, three quarters over the stated 40–40 000 MW/rad), then expands every new solution with 200 starts perturbed by normal steps of 0.5 and of 1.0 in log K, repeated until the expansion adds nothing. The census stops after a cycle that adds nothing (at least four cycles). Parts with tiny random-start basins mostly lie close to other parts in log K, so the expansion reaches them; the few isolated ones (for example the holder of the upper bound of area 2 on ia_lot_27, 1 and 16 starts of the two halves of 600 000) are reached more often from the stated range than from the narrower range of the true values.
3. **Feasibility.** Solutions are kept when their scaled modal residual is below 1e-4 (near a weakly observed mode the fitted modal data can be matched only to about 1e-5). Each one inside the range is moved, if needed, inside the error discs by minimax LP steps on the raw readings (discs replaced by inscribed polygons, exact check of every step); those that get there are members of $\mathcal S$.
4. **Extremes.** Peak RoCoF from the modal closed form of the step response; for every area and side, the three best twins are pushed further inside their part by sequential LP over log K, with every step checked against the exact discs and the range. The best value is the bound.

The program reads only the input named on its command line and accepts any area count, tie list, frequency list and report times. It takes 2580 s for the three private systems in the verifier container (1 CPU, 2 GB; 36 % of the 7200 s limit) and 420 s for the public example.

## Verification

- **Reading the program:** `/root/results/solve.py` must be a regular non-symlink file of at most 16 MiB (lstat, then open with O_NOFOLLOW|O_NONBLOCK and fstat), so a symlink or FIFO is rejected at once.
- **Running it:** once, in a fresh temporary directory holding only a copy of the program, `input.json` (the three private systems under the names `grid_a`, `grid_b`, `grid_c`, in a different order) and an empty `out/`; as uid/gid 65534 in a new session, with the stated environment, stdin from /dev/null, stdout discarded and a 4096-byte stderr tail kept; 7200 s wall limit, then the process group and every uid-65534 process are killed; a new uid-65534 process still alive 2 s after exit is a failure. A failed run is cached, so it costs one wall limit.
- **Write protection:** during the run, every entry outside /tmp, /proc, /sys and /dev (but including /dev/shm and /dev/mqueue) that uid 65534 could modify is handed to root with its group and world write bits cleared, and restored afterwards; a write anywhere else fails at once.
- **Reading the output:** a regular non-symlink file of at most 16 MiB, strict UTF-8 JSON (duplicate keys, NaN and Infinity rejected; booleans are not numbers).
- **Its own models:** $G(F)$ by a dense nodal solve at each frequency; the RoCoF from the state-space step response by the matrix exponential of the augmented system at every needed time. The solver uses modal closed forms for both.
- **Reward:** 1 only if all five tests pass.

The five tests: `test_output_contract`, `test_calibration_reproduction` (RMS ≤ 0.9, max ≤ 1.5), `test_rocof_peaks_are_self_consistent` (0.1 %), `test_witnesses_lie_in_feasible_set` (largest normalised error ≤ 1 + 1e-6, value within 0.1 %), `test_bounds_reach_feasible_extremes` (recomputed witness value within $\Delta$ of each reference extreme; 60 gates).

**Container checks** (`--network none`, 1 CPU, 2 GB; the images carried Python 3.11 with NumPy 1.26.4, SciPy 1.13.1, pytest 8.4.1 and pytest-json-ctrf 0.3.5, the pins of both Dockerfiles):

| Run | Reward | Failure reason |
|---|---|---|
| Oracle through `tests/test.sh` | 1 | 5/5 tests, program 2580 s |
| Known-good output (the reference witnesses written by a stub program) | 1 | 5/5 tests, 10 s |
| No-op program | 0 | missing OUTPUT.json |
| FIFO in place of the program | 0 | not a regular file, rejected at once |
| Output with a duplicate key | 0 | strict JSON |
| Output with NaN | 0 | strict JSON |
| Program writing `/var/tmp/leak.txt` | 0 | write refused, nonzero exit |
| Program creating and deleting a file in `/var/tmp` | 0 | write refused, nonzero exit |
| Program leaving a detached `sleep 600` | 0 | child alive 2 s after exit |

The offline run of `solution/solve.sh` in the agent image (`--network none`) exits 0 on the public example.

## Reference extremes and provenance

- `tests/provenance/generate_cases.py`: deterministic construction (seeds from 20261112) and the acceptance rules, each disclosed in the instruction as a property; errors of uniform magnitude up to 0.97 of the bound with uniform phase. `--search` lists accepted seeds; the default run re-evaluates the shipped seeds under every rule and writes the data. The shipped seeds were taken from draws with a rich prescreen; each meets every rule.
- `tests/provenance/swing_core.py`: the shared model, the batched census and the sequential-LP push used by the generator and the reference script.
- `tests/provenance/reference_bounds.py`: independent of `solve.py`. A second census of 400 000 starts with different seeds, united with the first (it added no part inside the range on any system); every twin within 5 % of an extreme is pushed by sequential LP (32-gon discs, exact check at 0.9995 of the bound); every reference witness is re-checked with the verifier's own functions.
- `tests/provenance/check_truth.py`: the truth is in $\mathcal S$ (largest normalised error 0.970, RMS 0.569–0.577); every recorded twin is in $\mathcal S$ and inside the reference intervals; the verifier's models agree with the modal forms (response 1.8e-14, RoCoF 3.3e-15, relative); the truth as every witness misses 19, 20 and 19 gates.

## Threshold rationale and measured results

| Program | Reward | Wall time | Largest fraction of $\Delta$ used | Gates beyond the reference |
|---|---|---|---|---|
| Oracle, seed 20261112, verifier container | 1 | 2580 s | (output not kept) | — |
| Oracle, seed 777 (only the random-number seed changed), scored with the verifier's functions | 1 | 2560 s | 0.123 | 11 of 60, each by at most 0.006 $\Delta$ |
| Known-good output (reference witnesses) | 1 | 10 s | 0 | — |
| Truth as every witness | 0 | — | — | misses 19, 20 and 19 of 20 gates |

The reference is the best value known to within 0.006 $\Delta$ (push precision). Scoring the same saved output twice gives identical values and reward. Identification stress on 20 fresh noise draws per private system (fit, exact matching near the truth's part, minimax step on the raw readings): every draw gives a point in $\mathcal S$ (60/60), with RMS normalised error 0.54–0.58.

- **Calibration RMS 0.9, max 1.5:** the true system's normalised errors are the measurement errors themselves (largest 0.970, RMS 0.57), and every twin has the same. The limits leave room for a least-squares point estimate while rejecting a fit that misses a mode.
- **Self-consistency and witness value 0.1 %:** a twentieth of the 2 % extreme tolerance; the solver's modal closed form and the verifier's matrix exponential agree to 3e-15.
- **Witness tolerance 1e-6 of the bound:** rounding only; witnesses must be in $\mathcal S$.
- **Extreme tolerance $\Delta = \max(\min(0.02\,q, 0.2\,(q_{\max}-q_{\min})), 0.001\ \mathrm{Hz/s})$:** 2 % (0.002–0.01 Hz/s here) is at or below the 0.01 Hz/s steady-state RoCoF error limit of IEEE C37.118.1; the cap at a fifth of the interval width stops a value from the middle of the interval from passing; the 0.001 Hz/s floor is a tenth of the 0.01 Hz/s setting step of RoCoF relays and applies only to intervals narrower than 0.005 Hz/s.
- **Measurement error 0.3 % + 2e-5 mHz/MW:** a long multisine probing record averaged over many periods; the absolute term is 0.7–6 % of the smallest response magnitude in the band.

### References

- P. Kundur, *Power System Stability and Control*, McGraw-Hill, 1994, ch. 3 and 12 (inertia constants, synchronising coefficient, inter-area modes and their damping).
- J. F. Hauer, W. A. Mittelstadt, K. E. Martin, J. W. Burns, H. Lee, J. W. Pierre, D. J. Trudnowski, "Use of the WECC WAMS in wide-area probing tests for validation of system performance and modeling," *IEEE Trans. Power Systems*, 24(1), 2009.
- J. H. Chow (ed.), *Power System Coherency and Model Reduction*, Springer, 2013.
- ENTSO-E, "Rate of Change of Frequency (RoCoF) withstand capability," 2018 (500 ms measurement window).
- IEEE Std C37.118.1-2011, synchrophasor measurements for power systems (frequency and RoCoF).
- M. Milanese and A. Vicino, "Optimal estimation theory for dynamic systems with set membership uncertainty: an overview," *Automatica*, 27(6), 1991.

## Difficulty check (pass@1)

To be run on the platform (GPT-6 Sol at max effort, Claude Opus 5.5 at low effort).

## Resources

- **Oracle:** 2580 s for the three private systems in the verifier container (1 CPU, 2 GB), within the stated 7200 s, 2048 MB of memory and 4096 MB of storage.
- **Verifier:** about 10 s of its own computation (60 witnesses and 3 point estimates: one 10 × 10 solve per probing frequency and 502 matrix exponentials each) plus the program's run time, within its 9000 s timeout.
- No GPU or network is needed.
