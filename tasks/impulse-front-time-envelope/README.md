# impulse-front-time-envelope

The task: identify the single-stage equivalent circuit of a lightning impulse generator (front resistor $R_s$, tail resistor $R_p$, load capacitance $C_b$, with the generator capacitance $C_g$ known) and the response time $T_d$ of the resistive divider that recorded it, from bounded-error divider records of two or three reduced-level shots per case with unknown firing delays. Then forecast the peak voltage and the IEC front time $T_1$ at the test object for the next, full-level shot with a further test object connected, and bound both forecasts: report the smallest and largest value of each over every record-consistent model, each with a model that attains it. It is filed under Engineering Sciences / Electrical Engineering / high-voltage impulse testing.

## Difficulty

Before a full-level lightning impulse test the operator fires reduced-level shots and adjusts the front and tail resistors until the waveform is 1.2/50 µs within the tolerances ($T_1$ = 1.2 µs ± 30 %, $T_2$ = 50 µs ± 20 %). The measured waveform is the test-object voltage seen through the measuring system. A resistive divider of a multi-megavolt system has a response time $T = R_1 C_e/6$ (Kuffel, Zaengl and Kuffel, Sources) that is not small against the front, and its stray capacitance to earth $C_e$ is only known within limits. When the load changes (a second test object is connected), the operator needs the front time and peak of the true test-object voltage, not of the record, and needs it as an interval over everything the records allow.

Per case, the task needs:

- a fit of a three-pole response with an unknown firing delay per shot to 835 readings per shot, under a hard bound $|e| \le 0.5$ kV;
- the feasible set $S$ in the open parameter box, with the divider upper limit $T_{\max} = R_1 C_{e,\max}/6$;
- constrained optimisation of two forecast functionals (peak, and the 30 %/90 % crossing time difference) over $S$;
- models that survive an independent DOP853 re-integration.

The scientific crux is that $S$ need not be one region around the best fit.

- **A slow divider on a fast generator gives the same record as a fast divider on a slower generator.** The generator output is $u(s) = U_0 \alpha / ((s+a)(s+b))$ with $\alpha = 1/(R_s C_b)$ and generator poles $a$ (tail) and $b$ (front), and the divider multiplies it by $c/(s+c)$ with $c = 1/T_d$. The record $y(s) = U_0 \alpha c / ((s+a)(s+b)(s+c))$ is symmetric in the three poles. Exchanging the divider pole $c$ with the front pole $b$ gives a second circuit: $T_d' = 1/b$, $\alpha' = \alpha c / b$, the same tail pole, and $R_s'$, $R_p'$, $C_b'$ solved from $C_g$. The exchange is exact for every shot, every charging voltage and every firing delay, since all shots of a case share the same three poles (`check_truth.py` reproduces every record to about $10^{-11}$ kV).
- **The forecast breaks the symmetry.** Adding $\Delta C$ to the load moves the generator poles but not the divider pole, and the forecast is the voltage at the test object, without the divider. In the exchanged circuit the generator front is fast (front resistor 43–93 Ω instead of 180–450 Ω), so the forecast front time is 1.2–1.5 µs shorter and the peak 23–47 kV higher (table below).
- **When the twin survives.** It needs $T_d' = 1/b$ below the divider limit $T_{\max}$ and $R_s'$ inside its range. The limit is set by the stray-capacitance bound of each divider, so it varies by case.

| Case | $C_g$ (nF) | True $R_s$ / $T_d$ | $T_{\max}$ (µs) | Exchanged $R_s'$ / $T_d'$ | Twin |
|---|---|---|---|---|---|
| gen_a_transformer_bushing | 20 | 300 Ω / 0.050 µs | 0.3413 | 43.97 Ω / 0.3395 µs | inside, 0.5 % below the divider limit |
| gen_b_gis_spacer | 25 | 250 Ω / 0.120 µs | 0.3933 | 84.51 Ω / 0.3537 µs | inside |
| gen_c_cable_termination | 15 | 400 Ω / 0.030 µs | 0.3500 | 31.83 Ω / 0.3749 µs | cut by the divider limit |
| gen_d_post_insulator | 30 | 180 Ω / 0.080 µs | 0.3660 | 42.51 Ω / 0.3374 µs | inside |
| gen_e_surge_arrester | 35 | 160 Ω / 0.025 µs | 0.4250 | 10.66 Ω / 0.3732 µs | cut by the 20 Ω floor of $R_s$ |
| gen_f_instrument_transformer | 12 | 450 Ω / 0.070 µs | 0.3640 | 92.95 Ω / 0.3374 µs | inside |

The two public example cases have no twin inside the ranges: in both, $T_d'$ exceeds the divider limit (hall_north_12_stage 0.3496 > 0.3383 µs, hall_south_8_stage 0.3675 > 0.3300 µs). A solver tuned on them sees one family only.

Forecasts of the generating circuit and of its exchanged circuit (closed form, `check_truth.py`):

| Case | Truth peak / $T_1$ | Exchanged peak / $T_1$ | Gap peak / $T_1$ |
|---|---|---|---|
| gen_a_transformer_bushing | 1035.135 kV / 1.7112 µs | 1071.268 kV / 0.2758 µs | 36.13 kV / 1.435 µs |
| gen_b_gis_spacer | 1273.284 kV / 1.9679 µs | 1308.583 kV / 0.7149 µs | 35.30 kV / 1.253 µs |
| gen_c_cable_termination | 865.972 kV / 1.6679 µs | (outside ranges) | – |
| gen_d_post_insulator | 1510.923 kV / 1.9065 µs | 1557.503 kV / 0.4887 µs | 46.58 kV / 1.418 µs |
| gen_e_surge_arrester | 1392.409 kV / 1.5596 µs | (outside ranges) | – |
| gen_f_instrument_transformer | 780.576 kV / 1.5337 µs | 803.149 kV / 0.3431 µs | 22.57 kV / 1.191 µs |

The gaps are 450–930 times the 0.05 kV peak tolerance and 590–720 times the 0.002 µs front-time tolerance, so an answer that misses the other family fails by a wide margin.

The decision at stake is concrete: with the present load every generating circuit gives $T_1$ = 1.01–1.11 µs, inside 1.2 µs ± 30 %. With the added load the generating circuits give 1.53–1.97 µs, above the 1.56 µs limit in four of six cases, so the front resistors must be reduced. The exchanged circuits that lie inside the ranges give 0.28–0.71 µs, below the 0.84 µs limit, which calls for the opposite change.

**Expert time estimate:** about 16 hours: circuit and pole analysis 3 h, a bounded-error fit with per-shot firing delays 4 h, a constrained search of four extremes per case that covers every family of $S$ 6 h, and validation 3 h. The agent limit of 18000 s is above 0.1 × 16 h.

## Physical premise

| Component | Range in task | Device class | Published range | In range |
|---|---|---|---|---|
| Generator capacitance $C_g$ | 12–35 nF (example 16–22 nF) | multi-stage Marx generators of about 1–3 MV, as the single-stage equivalent (stage capacitance divided by the number of stages) | Kuffel, Zaengl and Kuffel ch. 2 and Hauschild and Lemke ch. 7: equivalent discharge capacitances of a few to some tens of nF for such generators; the stored energy $\frac12 C_g U^2$ at the next-test level is 4.9–49 kJ | yes |
| Load capacitance $C_b$ | 0.3–5 nF (cases 0.8–2.5 nF) | test object plus divider plus stray capacitance | transformers, bushings, GIS sections and cable terminations: a few hundred pF to a few nF; the generator-to-load ratio $C_g/C_b$ of 14–19 gives a voltage efficiency of 0.91–0.92 | yes |
| Front resistor $R_s$ | 20–1000 Ω (cases 160–450 Ω) | external front resistors | chosen for $T_1 \approx 2.96\,R_s C_g C_b/(C_g+C_b)$ = 1.2 µs (Kuffel, Zaengl and Kuffel); the present-load circuits give $T_1$ = 1.01–1.11 µs | yes |
| Tail resistor $R_p$ | 200–8000 Ω (cases 1800–5000 Ω) | discharge resistors | chosen for $T_2 \approx 0.73\,R_p (C_g+C_b)$ = 50 µs; the cases give 46–49 µs | yes |
| Divider response time $T_d$ | 0.01 µs to $R_1 C_{e,\max}/6$ (truth 0.025–0.12 µs) | resistive divider, first-order model | $T = R_1 C_e/6$ for a resistive divider with distributed earth capacitance (Kuffel, Zaengl and Kuffel ch. 3); 12–20 kΩ arms and 118–168 pF stray capacitance give limits of 0.33–0.43 µs | yes |
| Firing delay $t_0$ | 0–0.2 µs | trigger to gap breakdown | author-chosen; the recorder is triggered ahead of the main gap breakdown, and the delay varies from shot to shot | stated as data |
| Reading error bound $B$ | 0.5 kV | divider plus digital recorder | author-chosen; 0.07–0.17 % of the shot peaks. It bounds the sample-to-sample scatter (noise and quantisation) of one record: a 12-bit impulse digitiser (IEC 61083-1 class) on a 1 MV range has a 0.24 kV step, so ±0.5 kV is about ±2 steps. The scale-factor uncertainty of the divider (IEC 60060-2 allows 3 % for the peak) is common to all samples of all shots and is taken as calibrated out | stated as data |

**Materiality.** Every component changes the record or the forecast by far more than $B$ or the tolerances (held-out cases, generating circuits):

| Component | Effect when removed | Size | Compared with |
|---|---|---|---|
| divider lag $T_d$ | record with $T_d \to 0$ | 33–114 kV | $B$ = 0.5 kV |
| firing delays $t_0$ | record with all $t_0 = 0$ | 101–201 kV | $B$ |
| tail resistor $R_p$ | record with $R_p \to \infty$ | 340–538 kV | $B$ |
| tail resistor $R_p$ | next-test peak / front time with $R_p \to \infty$ | +32 to +68 kV / +0.18 to +0.27 µs | 0.05 kV / 0.002 µs |
| added load $\Delta C$ | next-test peak / front time with $\Delta C = 0$ | +40 to +132 kV / −0.45 to −0.91 µs | 0.05 kV / 0.002 µs |

The first-order divider model is the simplest measuring-system response that IEC 60060-2 characterises by a response time; overshoot and ringing of the step response are not modelled. The generator model is the standard single-stage equivalent of a Marx generator (Kuffel, Zaengl and Kuffel; Hauschild and Lemke). Both idealisations are stated in the instruction.

## Values, sources and operational reasons

| Value | Where | Source or reason |
|---|---|---|
| $T_1 = 1.67\,(t_{90}-t_{30})$ | instruction | IEC 60060-1 front time of a lightning impulse |
| $T = R_1 C_e/6$ | instruction | Kuffel, Zaengl and Kuffel, response time of a resistive divider |
| $B$ = 0.5 kV | instruction | author-chosen; see the table above |
| sampling 10 ns to 4 µs, then 250 ns to 100 µs | instruction | author-chosen; 100 MS/s on the front, as impulse digitisers record it, and a decimated tail to keep the input small |
| reduced levels 300–750 kV, next test 900–1800 kV | instruction | IEC 60060-1 practice of reduced-level calibration shots before the full-level test; each next-test level is 1.6–2.5 times the largest record level |
| ranges of $R_s$, $R_p$, $C_b$, $t_0$ | instruction | author-chosen; they hold the resistor and load values of the generator class above |
| $R_1$ 13–20 kΩ, $C_{e,\max}$ 118–168 pF | instruction | author-chosen; a 1–2 MV resistive divider column several metres high |
| tolerances 0.01 / 0.0005 and 0.05 / 0.002 | instruction | author-chosen; see "Threshold rationale" |

**Operational reasons for the case design.**
- Each case is one generator bay with its own divider. The next test connects a second test object in parallel ($\Delta C$ = 0.5–2.2 nF), which is how multi-object tests and test objects with added grading capacitance arise.
- The divider limits differ because the stray capacitance to earth depends on the divider height and its distance to walls and the generator.
- The records are synthetic because real records come with unknown ground truth. A synthetic record lets the feasible set and its extremes be checked exactly. The generator follows the stated equations with the parameter ranges above.
- The divider response time is bounded, not measured (author-chosen scenario). IEC 60060-2 checks the dynamic behaviour of a measuring system in its performance tests, by a step-response measurement or by comparison with a reference system, when the system is qualified. The performance check before a test series is a simpler check, typically of the scale factor. So the response time in the present layout of the bay is not measured before each test. The stray capacitance to earth also changes whenever the divider or the test objects are moved (Kuffel, Zaengl and Kuffel ch. 3). So the operator knows $R_1$ and an upper limit on $C_e$ from the divider geometry, and nothing finer.
- Data generation: `python3 tests/provenance/generate_cases.py` writes both input files and `tests/data/generating_parameters.json`. Every case is author-chosen (table `CASES` in the script); none was screened or redrawn. The reading noise is uniform in ±0.9 $B$, then rounded to 0.01 kV (NumPy seed 20261119). A rerun reproduces all three files byte for byte (checked 2026-11-19).
- Case choice: in four held-out cases the exchanged circuit lies inside the ranges, so $S$ has two families. In the two other held-out cases, and in both example cases, a range limit cuts it. The instruction states this split.

## Reference solution

`solution/solve.py` fits the record in pole form: three poles, one gain and one firing delay per shot. A tail-slope estimate fixes the slow pole; a 9 × 9 grid over the other two poles seeds a least-squares fit in log coordinates. Every assignment of the three fitted poles to divider and generator that lies inside the ranges is turned into a circuit, so every family of $S$ that the fit reaches is kept. Each circuit is moved to its minimax centre with SLSQP. For each quantity and sense, a cutting-plane SLSQP search then starts from every centre, with every reading kept within $B - 4\times10^{-4}$ kV and models accepted within $B - 2\times10^{-4}$ kV. The forecast uses the closed-form two-pole response, with the peak at $t_p = \ln(b/a)/(b-a)$.

## Verification

The verifier runs the submitted program once, as `nobody`, in a fresh directory, on the six held-out cases. The cases are renamed and reordered, and the shots of five cases are renamed and reordered. Only the minimal environment stated in the instruction is set, and the run limit is 3600 s. Before the launch the verifier lists the processes owned by `nobody`, by process id and start time. Two seconds after the program exits, any `nobody` process not on that list counts as left behind by the program and is killed. Processes that were already running, such as a sandbox daemon, are neither counted nor touched. Every check recomputes the physics with an independent `solve_ivp` DOP853 integration of the three state equations (`rtol 1e-11`, `atol 1e-10` for the records; `rtol 1e-12` with events for the peak and the 30 %/90 % crossings of the next test).

**Input-domain coverage.** The held-out cases reach both ends of every range the instruction states:

| Axis | Instruction | Held-out cases | Example |
|---|---|---|---|
| shots per case | 2 or 3 | 2–3 (3 cases each) | 2–3 |
| polarity | both | 10 positive, 5 negative shots; cases with 0, 1 and 2 negative shots | 4 positive, 1 negative |
| $\lvert U_0 \rvert$ | 300–750 kV | 300–750 kV | 300–560 kV |
| $C_g$ | 12–35 nF | 12–35 nF | 16–22 nF |
| $R_1$ | 13–20 kΩ | 13–20 kΩ | 12–14 kΩ |
| $C_{e,\max}$ | 118–168 pF | 118–168 pF | 145–165 pF |
| $\Delta C$ | 0.5–2.2 nF | 0.5–2.2 nF | 0.9–1.4 nF |
| $U^*$ | 900–1800 kV | 900–1800 kV | 980–1150 kV |
| twin of the generating circuit | may or may not lie in the ranges | inside in 4 cases, cut by the $T_d$ limit in 1 and by the $R_s$ floor in 1 | cut in both |
| generating $R_s$, $R_p$, $C_b$, $T_d$, $t_0$ | open ranges | 160–450 Ω, 1800–5000 Ω, 0.8–2.5 nF, 0.025–0.12 µs, 0.012–0.181 µs | 320–410 Ω, 2900–3900 Ω, 0.95–1.15 nF, 0.04–0.06 µs, 0.017–0.122 µs |

There are five tests: output contract, record fit of the best model, forecast self-consistency, bound models (in $S$, value attained) and best-known extremes. The last compares the exact value of each bound model with `tests/data/reference_extremes.json`.

### Reference extremes

`tests/provenance/reference_bounds.py` computes `tests/data/reference_extremes.json` and `reference_search_log.json`. It is independent of `solution/solve.py`. It evaluates the record by matrix eigen-decomposition (the oracle uses pole form). It searches in linear circuit coordinates, not log pole coordinates, and runs SLSQP with every reading of every shot as a constraint. It keeps witnesses $3\times10^{-4}$ kV inside $B$. Each case has the following seeds:

- the generating circuit;
- its exchanged circuit, when that lies inside the ranges;
- 24 log-uniform random starts over the stated ranges (seed 7), each fitted by least squares and moved to its minimax centre.

The generating and exchanged seeds each start a search for each of the four extremes. A blind start that reaches $S$ is counted in the family of the named seed whose $T_d$ is within 2 % of its own. It would start its own searches only if no named seed were that close; on the six cases every blind start fell in a named family, so none did. The run took 519 s on one core (58–165 s per case).

| Case | Blind starts reaching $S$ | Of those, in the generating family | In the exchanged family | Extremes found from |
|---|---|---|---|---|
| gen_a_transformer_bushing | 24/24 | 20 | 4 | peak upper and $T_1$ lower: exchanged; peak lower and $T_1$ upper: generating |
| gen_b_gis_spacer | 24/24 | 19 | 5 | as gen_a |
| gen_c_cable_termination | 22/24 | 22 | – (cut) | all four: generating |
| gen_d_post_insulator | 24/24 | 20 | 4 | as gen_a |
| gen_e_surge_arrester | 20/24 | 20 | – (cut) | all four: generating |
| gen_f_instrument_transformer | 24/24 | 16 | 8 | as gen_a |

The blind starts land in no family other than these two. A random start over the full ranges reaches the exchanged family in 4–8 of 24 tries.

**What is and is not proven.** The stored values are best-known extremes from these searches, not proven global extremes. The family structure has an exact basis. Any model in $S$ reproduces the same three-pole record within $B$, so its three poles lie close to the fitted ones. The divider pole can then be any one of the three. Taking the slow (tail) pole as the divider gives $T_d \approx T_2/0.7$, tens of microseconds, far above every $T_{\max}$. So at most two families exist, and the searches cover both wherever both lie inside the ranges. Within a family, each extreme comes from a local SLSQP search with every reading as a constraint. The oracle reaches the same values to under 1 % of the tolerance by a different route: pole coordinates, a cutting-plane constraint set and its own seeds.

**Oracle against reference.** The reference value is at least as extreme as the oracle's on all 24 extremes. The oracle falls short by 0.17–0.88 % of the tolerance (at most $4.4\times10^{-4}$ kV and $1.0\times10^{-5}$ µs). Keeping witnesses $3\times10^{-4}$ kV inside $B$ narrows each extreme by an amount of the same order as this gap, under 1 % of either tolerance. The stated set $S$ is therefore at most that much wider than the reference shows.

**Stand-alone check.** `python3 tests/provenance/check_truth.py` uses the standard library only and the closed partial-fraction form, a third evaluation. It prints one `OK` line per case and ends with `all checks pass`. It confirms the following:

- every reading is a multiple of 0.01 kV;
- the generating misfit is 0.4516–0.4545 kV;
- every exchanged circuit reproduces its generating record within $1.5\times10^{-11}$ kV;
- the exchanged circuits inside the ranges lie in $S$;
- every reference witness lies inside the ranges and in $S$ and gives its stored value within $10^{-6}$;
- the generating forecast lies inside every stored interval.

### Evidence runs

All runs below are on the same tree: sha256 checksum `3ac00e4e3df8820e` of every file in the task except this README (`find . -type f ! -name README.md | LC_ALL=C sort | xargs sha256sum | sha256sum`, first 16 hex digits). That is version 1.0.0; every run was made on it. Version 1.0.1, as shipped, has checksum `44ea069495a082dc` by the same command. It differs from 1.0.0 in two places only: one added line in `instruction.md` (the Python, NumPy and SciPy versions) and the `version` field of `task.toml`. No file that the Dockerfiles copy, the oracle runs or the verifier reads has changed, so the 1.0.0 runs carry over unchanged. The runs were made on 2026-11-19 between 12:21 and 12:25 (UTC+3) with `bash evidence/run_evidence.sh`. That script builds both images, then runs `docker run --rm --cpus 1 --memory 2048m` on the verifier image with the program copied to `/root/results/solve.py`, then `bash /tests/test.sh`. The runtime is the verifier's own timing of the program run.

| Record | Program | Docker options | Reward | Tests failed | Program runtime |
|---|---|---|---|---|---|
| oracle_1_offline | `solution/solve.py` | `--network none` | 1 | none | 12.4 s |
| oracle_2 | `solution/solve.py` | – | 1 | none | 12.3 s |
| oracle_3 | `solution/solve.py` | – | 1 | none | 12.7 s |
| oracle_foreign_nobody | `solution/solve.py`, with an unrelated `nobody` process (`evidence/foreign_nobody.py`) already running | – | 1 | none; the unrelated process was still running afterwards | 11.9 s |
| nop | empty program, no output | – | 0 | all five | – |
| local_family (substantive cheat) | the oracle, keeping only the fast-divider family | – | 0 | extremes only (8 failures: the peak upper and $T_1$ lower of a, b, d and f, missed by 22.7–46.7 kV and 1.19–1.44 µs) | 7.6 s |
| truth | the generating circuit as best model and as all four bound models | – | 0 | extremes | 0.1 s |
| point_fit | the oracle's best fit as all four bound models | – | 0 | extremes | 0.1 s |
| old_names | oracle output under the stored case and shot names | – | 0 | all five | – |
| nan | one forecast set to NaN | – | 0 | all five | – |
| duplicate_key | one key written twice | – | 0 | all five | – |
| symlink_output | `OUTPUT.json` as a symlink to a file in `/tmp` | – | 0 | all five | – |
| detached_child | a process left running after exit | – | 0 | all five | – |
| read_tests | tries to read `/tests` and write the reward file | – | 0 | all five (exit 3: `PermissionError` on both) | – |
| out_of_range | one bound model with $R_s$ = 19.5 Ω | – | 0 | all five | – |
| lower_gt_upper | lower and upper of the peak exchanged | – | 0 | all five | – |
| extra_key | one extra key | – | 0 | all five | – |
| missing_case | one case left out | – | 0 | all five | – |
| exit_1 | correct output, exit status 1 | – | 0 | all five | – |
| forecast_off | one forecast 0.05 kV off its model | – | 0 | self-consistency only | 0.0 s |
| value_off | one bound value 0.05 kV off its model | – | 0 | bound models only | 0.0 s |
| infeasible_witness | one bound model's firing delay moved by 0.01 µs | – | 0 | bound models only | 0.0 s |
| best_off_records | the best model's firing delay moved by 0.01 µs | – | 0 | record fit only | 0.0 s |

Every oracle run got reward 1 with all five tests passed, the offline run included. The oracle needs 12 s of the 3600 s limit (0.3 %). `solution/solve.sh` also ran in the agent image (exit 0, 4 s). The evidence scripts (`evidence/run_evidence.sh`, the control programs and `evidence/foreign_nobody.py`, a process that drops to `nobody` and sleeps) and their logs are kept with the author's build files and are not shipped with the task.

Model runs: none yet; they are to be run on the platform.

### Version history

- 1.0.1: the instruction's list of run conditions now names the software the program runs under (Python 3.11 with NumPy 1.26.4 and SciPy 1.13.1, and no other scientific packages), as both Dockerfiles install it. Nothing else changed; the evidence runs of 1.0.0 carry over (see Evidence runs).
- 1.0.0: first version.

## Threshold rationale

- Record fit: the noise is uniform in ±0.9 B before rounding to 0.01 kV, so the truth misfit is 0.452–0.455 kV. The allowance of $10^{-6}$ kV covers integration error only; DOP853 and the closed form agree to about $10^{-10}$ kV.
- Self-consistency and bound values: 0.01 kV and 0.0005 µs. The verifier's event-located peak and crossings agree with the closed form to better than $10^{-9}$.
- Best-known extremes: 0.05 kV (peak) and 0.002 µs (front time). These are at least 450 times smaller than the family gaps above. In the two cases with one family (c and e) the reference peak interval is 0.149 and 0.231 kV wide and the front-time interval 0.0058 and 0.0043 µs, both wider than twice the peak tolerance (0.1 kV), so one point cannot sit within tolerance of both peak extremes even there; the `point_fit` control scores 0.
- Bound models lie on the boundary of $S$ by nature: an extreme is reached where some reading constraint is active. The oracle keeps its bound models $2\times10^{-4}$ kV inside $B$ (200 times the $10^{-6}$ kV allowance) and the reference witnesses $3\times10^{-4}$ kV inside, so the allowance never decides a verdict for either.
- Second solver: the reference witnesses of `reference_bounds.py` (a different record evaluation, coordinates, constraint handling and seeds), written as a program output with their own forecasts, pass all five tests in the real verifier (reward 1, same tree as the evidence runs). Two structurally different solvers therefore pass every gate.

## Sources

- E. Kuffel, W. S. Zaengl, J. Kuffel, *High Voltage Engineering: Fundamentals*, 2nd ed., Newnes, 2000: ch. 2 (impulse generator circuits, front and tail time approximations, Marx multiplier) and ch. 3 (resistive dividers, response time $R C_e/6$).
- A. Küchler, *High Voltage Engineering: Fundamentals, Technology, Applications*, Springer, 2018: impulse generator equivalent circuit and measuring systems.
- W. Hauschild, E. Lemke, *High-Voltage Test and Measuring Techniques*, 2nd ed., Springer, 2019: lightning impulse test circuits, generator and divider parameters.
- IEC 60060-1:2010, *High-voltage test techniques – Part 1: General definitions and test requirements*: lightning impulse front time, tolerances, reduced-level shots.
- IEC 60060-2:2010, *High-voltage test techniques – Part 2: Measuring systems*: response parameters of measuring systems.
- M. Milanese, J. Norton, H. Piet-Lahanier, E. Walter (eds.), *Bounding Approaches to System Identification*, Plenum, 1996.

Case names, record descriptions and parameter values are chosen by the author within the ranges of those sources.
