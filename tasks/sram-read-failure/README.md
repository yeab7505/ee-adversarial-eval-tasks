# sram-read-failure

The task: for one bitline pair of a 6T SRAM array at the hot sensing corner, with every relevant transistor carrying
random threshold mismatch, compute the exact probability of a read-access failure at three sense times and of a
read upset, each to 0.01 in equivalent sigma, and give for each event its design point: the minimum-norm point of
the failure set in standardised mismatch space, with a witness that lies in the set. The column has 256–512 cells,
so each event lives in 260–520 dimensions, and the probabilities lie between 1e-11 and 1e-7, where plain Monte
Carlo would need 1e10–1e13 samples. It is filed under Engineering Sciences / Electrical Engineering / Memory circuit
design and statistical yield analysis.

| Author | Email | Organization | Expert time estimate |
|---|---|---|---|
| Yeabsira Tariku | - | independent | 14–18 hours |

## Difficulty

A memory designer signs off a bit cell, a bitline length and a sense timing on the bit-level read failure rate at
the hot corner: a 1 Mb array at 99 % yield needs a bit failure probability below about 1e-8, so the analysis lives
at 5.5–6.5 sigma. The standard tools for this regime are mean-shift importance sampling around the most probable
failure point, mixture importance sampling (Kanj, Joshi and Nassif), first- and second-order reliability
approximations and norm-minimisation methods (Dolecek et al.).

The task requires, per column:

- three read-access probabilities and one read-upset probability, each within 0.01 sigma of the exact value;
- four design points, each inside its failure set and within 0.2 % of the smallest norm over that set.

The scientific content is in how the failure set of one read is built:

- **Two competing mechanisms.** A read fails either because the selected cell is weak and the sense-amplifier offset
  points the wrong way, or because one unselected cell holding the opposite bit leaks so strongly that line R
  droops as fast as line D. The first needs moderate shifts in a few variables; the second needs one access
  transistor 6–7 sigma leaky. Which one dominates moves with the sense time.
- **Many exchangeable outlier modes.** Any of the 100–260 opposite-data cells can be the leaky one, so the second
  mechanism is a family of that many disjoint failure modes, each individually rarer than the first mechanism but
  together larger. The design point and the probability mass disagree: at the middle sense time the minimum-norm
  point is a no-outlier point in one column, while 74–99.9 % of the probability sits in the outlier modes.
- **Lognormal leakage sums.** Subthreshold leakage is exponential in the threshold, so the bitline leakage is a sum
  of 100–260 lognormal factors with log-sigma 1.0–1.4. Its deep tail is set by its largest term, and moment-matched
  lognormal or Gaussian models of the sum are wrong there by orders of magnitude.
- **Nonlinear bitline dynamics.** DIBL makes both the cell current and the leakage depend on the bitline voltage, so
  the differential at the sense time comes from two nonlinear bitline ODEs, one of them with a quasi-static internal node.

Reference values of the three columns of the invocation (`truth.json`; share = probability with some
opposite-data access transistor below z = -3.5, divided by the event probability):

| Column | Event | t (ns) | P | beta_eq | beta* | design-point family | other family | outlier share |
|---|---|---|---|---|---|---|---|---|
| col_lot_01 | access 1 | 0.438 | 1.65e-08 | 5.525 | 5.550 | no outlier | none | 6.8% |
| col_lot_01 | access 2 | 0.596 | 8.46e-11 | 6.387 | 6.614 | no outlier | none | 73.9% |
| col_lot_01 | access 3 | 0.840 | 2.84e-11 | 6.552 | 7.245 | one outlier | 7.714 | 100.0% |
| col_lot_01 | upset | – | 7.42e-10 | 6.046 | 6.105 | – | – | – |
| col_lot_02 | access 1 | 0.477 | 6.55e-09 | 5.685 | 5.532 | no outlier | none | 45.7% |
| col_lot_02 | access 2 | 0.642 | 1.37e-09 | 5.946 | 6.644 | one outlier | 6.722 | 99.9% |
| col_lot_02 | access 3 | 0.908 | 7.87e-10 | 6.037 | 6.723 | one outlier | 8.041 | 100.0% |
| col_lot_02 | upset | – | 3.13e-10 | 6.184 | 6.233 | – | – | – |
| col_lot_03 | access 1 | 0.478 | 2.35e-08 | 5.462 | 5.526 | no outlier | none | 16.0% |
| col_lot_03 | access 2 | 0.690 | 4.51e-10 | 6.126 | 6.915 | one outlier | 7.019 | 99.6% |
| col_lot_03 | access 3 | 0.945 | 2.22e-10 | 6.237 | 7.005 | one outlier | 8.252 | 100.0% |
| col_lot_03 | upset | – | 4.46e-10 | 6.128 | 6.190 | – | – | – |

Shortcut programs (each copies a route a strong model is likely to take; none is shipped). A miss is the largest
`|beta_eq(P_hat) - beta_eq(P)|` over the gates it misses, in sigma, or the design-point excess:

| Program | What it does | Worst miss per column (lot_01 / lot_02 / lot_03) |
|---|---|---|
| (a) Design point from z = 0 | gradient search started at nominal stays in the exchange-symmetric subspace and returns the no-outlier point | norm 6.5 % / 19.6 % / 17.8 % above the minimum (limit 0.2 %) |
| (b) FORM at that point | P = Phi(-beta) | 1.16 / 2.01 / 2.01 sigma |
| (c) FORM at the true minimum | P = Phi(-beta*) | 0.69 / 0.70 / 0.79 sigma |
| (d) Mean-shift importance sampling | 1e5 samples centred on the point of (a), 3 seeds | 1.10 / 2.22 / 1.82 sigma |
| (e) Fenton-Wilkinson leakage sums | exact everything else, lognormal moment match for S_same and S_opp | 1.10 / 2.28 / 1.85 sigma |
| (f) Gaussian leakage sums | same with a normal model of the sums | 1.10 / 2.28 / 1.85 sigma |
| (g) Mixture importance sampling, per-time minima | one component at each interior local minimum found at that sense time, the outlier one copied onto every opposite-data cell, 10 % defensive, 1e5 samples | 0.19 / 0.088 / 0.012 sigma (passes on lot_03 only) |
| (h) Mixture importance sampling, outlier component carried to every time | as (g), but the outlier component found at the last sense time is used at all three | 1e5 samples: up to 0.033 sigma on the first sense time (no seed within 0.01 on every gate); 1e6 samples: within 0.008 sigma on every gate |

Programs (a)–(g), and (h) at 1e5 samples, each miss at least one requirement and so get reward 0. Program (h) at 1e6 samples does not: a mixture with one outlier component per opposite-data cell, carried to every sense time, reaches every probability within 0.008 sigma (about one minute per event), and with a multistart search it also reaches the design points. The task relies on a solver not building that mixture; see the pass@1 section.

The public example cannot be used to calibrate an answer: its column, bit pattern and sense times differ from every
column of the invocation, and no reference value is shipped with it.

**Physical premise.** Every effect in the model is one a memory designer includes in a sensing-margin analysis:

| Effect | Why it is there |
|---|---|
| Bitline leakage with a stated data pattern | Unselected cells holding the opposite bit droop the reference line; the worst-case data pattern sets the bitline length at the hot corner |
| DIBL | Makes leakage and read current depend on bitline voltage; it is the main reason leakage rises at short channel |
| Sense-amplifier offset | Sets the smallest differential that can be sensed; it is the main limit at early sense times |
| Read upset | Fails during the same read operation, through the same access and pull-down devices |

The left-out transistors carry no current during the read (stated in the instruction). An optimised array is sized so
that no single mechanism dominates the failure budget: bitline length, sense-amplifier area and timing are traded
until offset-limited and leakage-limited failures are of the same order, which is the regime of these columns.

**Parameter ranges and their sources.** These are the ranges of `generate_cases.py`, describing a 28 nm-class bulk
6T cell with low-threshold devices at the 100–125 °C sensing corner:

| Input | Range | Source / basis |
|---|---|---|
| V_DD, T | 0.80–0.95 V, 373.15–398.15 K | Low-voltage read at the hot corner, where leakage-limited sensing is signed off (Mukhopadhyay et al. 2005) |
| n, eta | 1.2–1.4, 0.05–0.10 V/V | EKV slope factor of bulk short-channel devices (Enz et al. 1995); DIBL of a minimum-length cell device |
| V_th0,n, V_th0,p | 0.24–0.29 V, 0.28–0.34 V | Low-threshold cell devices at 100–125 °C (the threshold falls about 1 mV/K from its room-temperature value) |
| beta_pd/beta_ax, beta_pu/beta_ax | 1.6–2.2, 0.4–0.6 | Cell ratio and pull-up ratio of a read-stable 6T cell (Seevinck et al. 1987; Mukhopadhyay et al. 2005) |
| sigma_ax, sigma_pd, sigma_pu | 50–60, 40–55, 40–55 mV | Pelgrom A_VT of 2–2.5 mV·µm over the sqrt(W L) of 28 nm-class cell devices (Pelgrom et al. 1989) |
| C_BL | 0.12–0.25 fF per cell + 5–15 fF | Drain junction and wire capacitance per cell, plus sense-amplifier and column-mux load |
| N | 256–512 cells | Bitline lengths of high-density arrays |
| c_k, sigma_SA,k | input pair 1.0–1.3, cross-coupled 0.3–0.6, load 0.2–0.4; 6–10 mV | Input-referred offset of a latch-type sense amplifier as a linear combination of device mismatches (Wicht et al. 2004) |
| V_res | 5–20 mV | Residual differential the latch needs to resolve within the sense window (Wicht et al. 2004) |

At these values, the nominal read current is 15–29 µA, the read-disturb node voltage 110–122 mV against an
inverter trip point of 341–380 mV, the off current 2–11 nA per cell at z = 0, and the ratio of read current to
total opposite-line leakage 8–16 (verifier model, public example and the three columns of the invocation).

The data are synthetic and generated from the stated equations, so the exact probabilities are defined by the
model and computed by two independent numerical routes. Expert time: 3–4 h to set up the model and bitline solver,
5–7 h for an exact or certified rare-event method in 260–520 dimensions, 3–4 h for the design-point search and its
global check, 2–3 h for validation.

## Reference solution

`solution/solve.py`:

1. Reduce each read-access event to the selected cell's two variables, the two leakage sums `S_same` and `S_opp`
   and the scalar offset `s_D V_os`; integrate the offset in closed form.
2. Solve both bitlines as one-dimensional autonomous ODEs by quadrature of dt/dV; the cell current comes from a
   bisection of the series KCL for the internal node.
3. Compute the law of the logarithm of each leakage sum by binary doubling of pairwise convolutions on a uniform log
   grid (step 0.008), covering every factor down to z = -9.5.
4. Integrate over the selected cell's variables by the trapezoidal rule (step 0.1 on [-6.5, 9.5]) and over `S_same`
   by interpolation between 33 nodes.
5. Read upset: integrate over the selected cell's 0-side pair, solving for the pull-down-1 boundary value at each
   pull-up-1 node.
6. Design points: the Lagrange condition of min sum z_k^2 subject to sum exp(-a z_k) = r allows at most two
   distinct values, so the search runs over k = 0..4 opposite-data cells at one value and the rest at another,
   with L-BFGS-B and Nelder-Mead polish; the sense-amplifier part is closed-form. Read upset by multistart SLSQP.
7. Every witness is moved 2 microvolts inside its failure set and re-checked by a per-cell RK4 solve.

It accepts the whole stated input domain. Container time on one idle CPU: 811 s for the three columns (sandbox CPU, single thread). Discretisation
convergence (halving the z step, doubling the voltage grid and the S_same nodes, halving the log-grid step): every
probability changes by less than 2e-4 sigma.

## Verification

- **Reading the program:** `lstat`, regular-file check, `O_NOFOLLOW|O_NONBLOCK` open, `fstat`, bounded read of at
  most 16 MiB.
- **Running it:** once, on the three columns renamed (`column_k`, `column_t`, `column_m`) and reordered, in a fresh
  directory holding only the copy, the input and an empty output directory, with the stated environment, as uid
  65534 in its own session, standard input and output closed, a 3600 s wall limit and a 2 s check for leftover
  processes. A failed run is cached so that every check reports it.
- **Write protection:** during the run every path outside `/tmp`, `/proc`, `/sys` and `/dev` (but including
  `/dev/shm` and `/dev/mqueue`) that uid 65534 could modify is made root-owned and not group/other writable, and
  restored afterwards.
- **Reading the output:** the output directory must contain only `OUTPUT.json`; strict JSON with duplicate keys,
  `NaN` and infinities rejected and booleans not counted as numbers.
- **Its own models:** every design point is re-evaluated with per-cell leakage sums, DOP853 on both lines
  (rtol 1e-11) and a Brent solve for the internal node and the inverter threshold. Nothing is sampled.
- **Reward:** 1 only if all five checks pass.

The five checks: `test_output_contract`, `test_design_points_lie_in_failure_sets`,
`test_design_points_have_minimum_norm`, `test_read_access_probabilities`, `test_read_upset_probabilities`.

**Container checks (Docker 28.5.1, both images built from this folder, every container `--network none --cpus 1 -m 2g`):**

| Run | Result | Wall time |
|---|---|---|
| Image builds (`environment/`, `tests/`) | both built | under 10 s with cached layers |
| Offline `solve.sh` in the agent image (public example) | exit 0 | 438 s |
| Oracle through `tests/test.sh` in the tests image, as root dropping the program to uid 65534 with write protection | 5 passed, reward 1 | 1392 s on a host loaded with another job (822 s and 912 s outside Docker on an idle CPU) |
| Nop (no `/root/results/solve.py`) | 5 failed, reward 0 | 4 s |

Earlier runs of the real verifier outside Docker, as root dropping the program to uid 65534 with write protection
active, gave reward 0 in under 5 s for each of: FIFO, symlink, `NaN`, duplicate key, write to `/var/tmp`, detached
`sleep 600`, extra file in the output directory.

## Reference extremes and provenance

- `tests/provenance/generate_cases.py`: seed 20261112; draws every input from the ranges in its docstring;
  sense times from nominal-differential targets; acceptance rules 1 (all four probabilities in [1e-11, 1e-7]) and 2
  (for every read-access event, every other local minimum at least 1 % above the smallest norm), both stated in the
  instruction and applied to the public example as well; prints every rejection reason. Rule 2 is checked for the
  read-access events only, and the instruction states it for those events only. Ten candidates were drawn and four accepted.
- `tests/provenance/reference_bounds.py`: independent of `solve.py` at every stage: batch DOP853 in time for line D
  with a Newton internal-node solve; DOP853 for line R; leakage sums split into a bulk of factors with z >= -5.5,
  convolved by FFT on a linear grid, plus zero, one or two factors below -5.5 integrated by Gauss-Legendre
  quadrature (more than two has probability below 1e-15); Gauss-Legendre panels in the selected cell's
  variables; PCHIP in log `S_same` at quantile-placed nodes; read upset with the inner solve on the other variable;
  design points by SLSQP on the explicit margin constraint for k = 0..4 with the outlier value bounded below
  -2.5, so that an outlier family counts only if its minimum is interior.
- `tests/provenance/check_truth.py`: verifier model against the reference model; DOP853 against a 20 000-step RK4;
  plain Monte Carlo over every variable at a resolution margin that brings the probability near 0.2, against the
  reduced reference; refinement of the reference discretisation. Results over the four columns: V_Q and V_M
  agree within 1.2e-15 V, the read-access margin within 1.8e-11 V, DOP853 and RK4 within 3.5e-12 V; Monte Carlo
  (40 000 samples over 265–519 variables) agrees with the reduced reference within 0.91 standard errors; refining
  the reference changes no equivalent sigma by more than 5e-6.

## Threshold rationale and measured results

| Program | Largest \|beta_eq error\| | Largest design-point norm excess | Real-verifier reward | Wall time (3 columns) |
|---|---|---|---|---|
| Oracle (`solve.py`) | 0.0017 sigma | 1.7e-5 relative | 1 | 811 s |
| Reference (`reference_bounds.py`, other route at every stage) | – | – | – | about 10 min per column |

- **0.01 sigma on probabilities.** This is the accuracy to which high-sigma yield methods are judged. The two
  reference routes agree within 0.0017 sigma and the oracle within 0.0017 sigma of the reference, so the tolerance is
  about three times the measured disagreement. At beta = 6 it is about +-6 % in probability. Programs (a)–(g) miss by
  at least 0.012 sigma on some gate of every run.
- **0.2 % on the design-point norm.** The oracle and the reference minima agree within 1e-5 relative. Acceptance
  rule 2 keeps every other local minimum of a read-access event at least 1 % above the smallest, five times the tolerance, so a point in
  the wrong family cannot pass.
- **1 microvolt on the failure-set margin.** The verifier's DOP853 and the reference integrators agree within
  2e-11 V; witnesses are placed 2 microvolts inside.
- **1e-6 relative on beta.** `beta` is defined as the norm of the reported point; the tolerance only absorbs
  rounding.
- **Program randomness.** The oracle uses no random numbers except a fixed-seed multistart; reruns are identical.

## Difficulty check (pass@1)

To be run on the platform (GPT-6 Sol at max effort, Claude Opus 5.5 at low effort). Shortcut (h) above passes,
so a reward of 0 depends on the solver not combining an outlier component per opposite-data cell with the
no-outlier component at every sense time.

## Resources

Oracle 811 s for the three columns (sandbox CPU, single thread) on one CPU; verifier about 10 s after the program ends; no GPU; no network in
either phase.

### References

- S. Mukhopadhyay, H. Mahmoodi, K. Roy, "Modeling of failure probability and statistical design of SRAM array for
  yield enhancement in nanoscaled CMOS", IEEE Trans. CAD 24(12), 2005: read-access and read failure definitions,
  read-upset criterion V_READ > V_TRIP.
- E. Seevinck, F. List, J. Lohstroh, "Static-noise margin analysis of MOS SRAM cells", IEEE JSSC 22(5), 1987.
- M. Pelgrom, A. Duinmaijer, A. Welbers, "Matching properties of MOS transistors", IEEE JSSC 24(5), 1989: sigma
  of the threshold as A_VT / sqrt(W L).
- C. Enz, F. Krummenacher, E. Vittoz, "An analytical MOS transistor model valid in all regions of operation...",
  Analog Integrated Circuits and Signal Processing 8, 1995: the EKV current and its weak-inversion limit.
- B. Wicht, T. Nirschl, D. Schmitt-Landsiedel, "Yield and speed optimization of a latch-type voltage sense
  amplifier", IEEE JSSC 39(7), 2004: input-referred offset as a linear combination of device mismatches.
- R. Kanj, R. Joshi, S. Nassif, "Mixture importance sampling and its application to the analysis of SRAM designs
  in the presence of rare failure events", DAC 2006.
- L. Dolecek, M. Qazi, D. Shah, A. Chandrakasan, "Breaking the simulation barrier: SRAM evaluation through norm
  minimization", ICCAD 2008.
- L. Fenton, "The sum of log-normal probability distributions in scatter transmission systems", IRE Trans.
  Communications Systems 8(1), 1960; S. Asmussen, L. Rojas-Nandayapa, "Asymptotics of sums of lognormal random
  variables with Gaussian copula", Statistics & Probability Letters 78, 2008.
- K. Breitung, "Asymptotic approximations for multinormal integrals", J. Eng. Mech. 110(3), 1984.
