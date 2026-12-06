# pcm-boost-stability-boundary

## Difficulty

The agent must write a command-line program, `/root/solver/pcm.py`, for a non-ideal 12 V to 36 V automotive peak-current-mode (PCM) boost DC-DC converter. For each of 12 hidden evaluation cases, the program computes:
- the `T`-periodic steady state;
- its four Floquet multipliers;
- the first stability change along a one-parameter sweep. This is either a smooth period-doubling, a smooth Neimark-Sacker slow-scale oscillation, a smooth fold, or a border collision with discontinuous conduction mode, the maximum-duty clamp, or the leading-edge-blanking minimum on-time floor.

Exact cycle-to-cycle stability boundaries of switched-mode converters are a core design-verification problem in power electronics and hybrid dynamical systems; see Middlebrook and Cuk (1976), Ridley (1991), Banerjee and Verghese (2001), and di Bernardo et al. (2008). The task combines the following difficulties.

1. **ESR step discontinuity and intra-cycle control feedback.** Because the output capacitor has series resistance $r_C > 0$, the bus voltage $v_o = v_C + r_C i_C$ jumps by $\frac{R_{\mathrm{load}} r_C}{R_{\mathrm{load}} + r_C} i_L(t_s)$ at turn-off and drops at the clock turn-on edge. The step passes through the divider $\beta$ into the Type-II compensator. This makes $\mathrm{d}v_c/\mathrm{d}t$ jump at switching instants and changes the switching-time sensitivity $\partial t_s / \partial x_0$.
2. **Controller timing non-idealities and RC ramp curvature.** The model includes leading-edge blanking $t_b$, an exponential RC slope-compensation ramp, a comparator propagation delay $t_d$, a reset-dominant latch and a hard duty clamp $D_{\max}$.
3. **Non-smooth regime borders.** The branch can move between `CCM` and `DCM`, or saturate against the `max_duty` or `min_on` floors, where $\partial t_s / \partial x_0 = 0$. At each border the one-period Jacobian jumps.
   - Gain-direction border collisions: `h05` (`max_duty`), `h07` (`dcm`), `h09` (`min_on`).
   - Loss-direction border collision: `h08` (`dcm`).
   - A regime transition without a stability change, followed by a smooth bifurcation: `h12` (DCM to CCM at 304.32 Ω, then NS at 22.29 Ω).
   - A `null` sweep that hits `max_duty` without changing stability: `h10`.
4. **Narrow smooth instability windows (sweep resolution).** In `h02` and `h11`, ρ(p) rises smoothly above 1 and falls back below 1. There is no regime border inside the window or anywhere near it.

   | Case | Sweep | Window [Ω] | Width, % of span | Width, × p-tolerance | Peak ρ − 1 |
   |---|---|---|---|---|---|
   | `h02` | R_load 18 → 350 Ω | [18.147, 19.755] | 0.48 % | 44× | 1.08e-4 |
   | `h11` | R_load 350 → 18 Ω | [18.081, 18.778] | 0.21 % | 19× | 1.25e-4 |

   - The graded answer is the first crossing. A correct solver resolves it easily, because each window is at least 19× the parameter tolerance wide.
   - The instruction (Section 5) states that such narrow, near-marginal windows exist (peak about 1e-4, width under 0.5 % of the span, no regime change) and that a grid adequate for the examples can miss them. It does not say which configurations contain them or where they are.
   - A sweep that samples ρ on a coarse uniform grid steps over it and reports `null`.
   - Physically, the windows come from a smooth interior maximum of the fast-scale (period-doubling) multiplier magnitude near full load. As load current rises, conduction losses push the duty ratio up while the on-state current slope falls. Near 18–20 Ω this brings the subharmonic multiplier briefly past −1. The exceedance is small, a peak growth factor of about 1.0001 per cycle. Under the instruction's definition (asymptotic stability, ρ < 1), it is still a genuine loss of stability, of the marginal-subharmonic kind a design review must flag.
5. **Earliest comparator crossing (`h01`).** On the `h01` start orbit, the comparator function $g(\tau) = R_i i_L + V_{\mathrm{ramp}} - v_c$ rises through zero at τ/T = 0.4552, peaks at +6.90 mV, and falls back below zero at τ/T = 0.8403. It is still negative at the duty-limit horizon, where $g(t_{\mathrm{lim}}) = -6.60$ mV and $g(t_b) = -139.1$ mV. The instruction requires the *earliest* trip time.
   - A solver that checks only $g(t_b)$ and $g(D_{\max}T - t_d)$ classifies the cycle as duty-limited.
   - That gives `on_time_fraction` 0.94 instead of 0.4598, and every start-orbit field moves by far more than its tolerance.
6. **Unstable start orbits and slow-scale modes.** `h01` (ρ = 2.163), `h05` and `h07` start on unstable orbits, which only fixed-point shooting can find. `h03`, `h06` and `h12` lose stability through slow-scale Neimark-Sacker pairs with |λ| ≈ 1 over long stretches of the sweep.

The two public example configurations (`/root/data/examples/ex01.json`, `ex02.json`) ship **without reference outputs**. The output schema in the instruction uses type placeholders, not values. The instruction gives the circuit, the timing rules, the definitions of every output field, and the I/O contract. It prescribes no numerical algorithm. Expert time estimate: 10 hours for a power-electronics or dynamical-systems engineer experienced in Poincaré-map shooting and saltation matrices.

## Reference solution

`solution/solve.sh` copies `solution/pcm.py` to `/root/solver/pcm.py`. `solution/pcm.py` is byte-identical to `tests/truth/oracle.py`. It works in two stages.

1. **Exact piecewise-affine flows and saltation Jacobians (`FastPCMModel`).**
   - Each sub-interval (`ON`, `OFF` with the diode conducting, and `IDLE` in DCM) is a 4-state affine system $\dot{x} = A_k x + b_k$, propagated exactly through its spectral decomposition.
   - The comparator trip is located as the **earliest** sign change of $g$ on $[t_b, D_{\max}T - t_d]$: a 128-point scan, then Brent refinement. Diode turn-off $t_z$ is located with Brent.
   - The exact one-period Jacobian is composed from the analytical switching-time sensitivities.
2. **Damped Newton continuation with border and window detection (`solve_sweep_fast`).**
   - The fixed point is converged to below $10^{-13}$ relative residual.
   - Smooth intervals are bracketed using ρ − 1 together with slope and curvature extrema of ρ(p), so that interior windows are found.
   - Border equations are solved directly: $i_L(T)=0$, $g(D_{\max}T - t_d)=0$ and $g(t_b)=0$. One-sided ρ is evaluated at every regime transition.

Measured inside the verifier container (1 CPU), each case takes 1.4–2.8 s, including subprocess start-up and the verifier's own physics check. The limit is 180 s.

## Verification

**Test map.** All tests are in `tests/test_state.py`.

| Test | Requirement |
|---|---|
| `test_case_count` | 12 hidden cases (`h01`..`h12`) in `tests/cases.json` |
| `test_submission_exists` | `/root/solver/pcm.py` is a regular, non-symlink file of at most 16 MiB, read with `O_NOFOLLOW` |
| `test_output_contract[case]` (x12) | Exit code 0 within 180 s. `case_id` is present and equal to the config's `case_id`. Conjugate multiplier pairs, in `start_orbit` and the `neimark_sacker` critical pair, list `+im` first. The output is read with `O_NOFOLLOW` and `O_NONBLOCK` and must be a regular file (symlinks and FIFOs are rejected) inside the expected directory, at most 16 MiB, valid UTF-8 JSON, with all required fields present, finite and correctly sorted. |
| `test_start_orbit_and_physics[case]` (x12) | `pattern` matches exactly. Relative error ≤ 1e-4 on the four clock observables (DCM `i_L_at_clock` within 1e-6 absolute). Hungarian-matched multiplier error ≤ 2e-4. An independent one-period simulation from the reconstructed state, using an earliest-crossing comparator scan, closes with relative residual ≤ 1e-5. |
| `test_first_stability_change[case]` (x12) | `null` or object matches. `direction`, `mechanism` and `border` match exactly. Relative error ≤ 2e-3 on `parameter_value`; ≤ 5e-3 on `critical_multipliers`; relative error ≤ 1e-2 on `oscillation_frequency_hz`; ≤ 5e-3 absolute on the one-sided spectral radii. |

The submission runs as an unprivileged user (`runner`, or `nobody` as a fallback) in a fresh temporary directory. Its working directory and solver directory are read-only, stdin and stdout go to `/dev/null`, and stderr is captured through a temporary file. Leftover processes are killed, and the work directory is removed afterwards.

**Where the truth comes from.** `tests/generate_data.py` validates the cached raw records in `tests/truth/raw/` and writes `tests/cases.json`. Two implementations produced the truth:
1. **Method A (`tests/truth/oracle.py`):** exact piecewise-affine flows with analytical saltation matrices.
2. **Method B (`tests/truth/crosscheck.py`):** adaptive `DOP853` integration (`rtol=3e-13`, `atol=1e-14`), event location for every switching threshold, and finite-difference Poincaré Jacobians.

Output of `python tests/truth/crosscheck.py` for the 14 cases (`ex01`, `ex02`, `h01`..`h12`):

| Quantity | Worst Method A vs B difference | Tolerance | Margin |
|---|---|---|---|
| start-orbit clock observables (relative) | 1.30e-9 (`h06`) | 1e-4 | > 7×10⁴ |
| start-orbit multipliers (absolute) | 1.72e-6 (`h01`) | 2e-4 | > 100× |
| `parameter_value` (relative) | 1.25e-5 (`h11`) | 2e-3 | > 160× |
| `critical_multipliers` (absolute) | 2.57e-8 (`h02`) | 5e-3 | > 10⁵ |
| one-sided ρ (absolute) | 1.06e-5 (`h05`) | 5e-3 | > 470× |

Method B evaluates the critical quantities for the mechanism the oracle reports, so it does not choose labels independently. A third, independently written solver, built from the instruction alone (exact flows, Newton shooting, a 1,000-point sweep with regime bisection and earliest-crossing comparator scan), reproduces every label and every value within tolerance on all 12 hidden cases.

Each case was also checked for:
- **Uniqueness at `start`:** 200 Newton seeds converge to the same fixed point with the stated pattern. For stable start orbits, 50 long transient simulations converge to it too. `det(I - J)` never vanishes along the sweep, so there is no fold.
- **Separation:** each smooth bifurcation is at least 18.95× the parameter tolerance away from any regime border (the smallest is `h04`). Each border collision has |ρ_before − 1| ≥ 0.017 and |ρ_after − 1| ≥ 0.011.
- **v_c range:** along every sweep, $v_c$ stays within [0.161 V, 2.69 V], which is inside the instruction's stated [0.15 V, 3.0 V].

**Controls and adversaries (measured with this verifier, Docker, `--network none`, 1 CPU).**

| Submission | Reward | Failing cases and reason |
|---|---|---|
| Reference oracle | 1 | — (38/38 passed) |
| No-op program (writes nothing) | 0 | all 12: no output file |
| Output is a symlink to `/tests/cases.json` | 0 | all 12: "output file must not be a symlink" |
| Output is a FIFO | 0 | all 12: "output is not a regular file" |
| Exact shooting with `v_o = v_C` (no ESR jump) | 0 | all 12: `start_orbit.on_time_fraction` off by more than 1e-4; also wrong p* or label in every case (`h10` reports a false PD at 6.19 V) |
| Exact shooting with linear ramp in place of exponential | 0 | all 12: `start_orbit.on_time_fraction` off by more than 1e-4; 8 cases also report `null` in place of the true change |
| Independent exact solver, 160-point uniform sweep | 0 | `h02`, `h11`: grid steps over the window and reports `null` |
| Same, 400-point uniform sweep | 0 | `h11` (run before `h04` was restored to its current configuration; this solver passes `h04` at 160 and at 1,000 points) |
| Same, 1,000-point uniform sweep | 1 | — (slowest case 101 s while a second verifier ran on the same host; 37 s alone) |
| Same solver, 1,000 points, comparator checked only at $t_b$ and $D_{\max}T - t_d$ | 0 | `h01`: the cycle looks duty-limited, so no comparator-terminated start orbit exists for it and it exits with an error |

The parameter tolerance (2e-3 relative) sits between the Method A/B agreement (≤ 1.25e-5) and the narrowest graded feature (the `h11` window, 19× tolerance). The orbit tolerances (1e-4 and 2e-4) sit at least 100× above numerical agreement. Omitting ESR or ramp curvature moves start-orbit values by 1e-3 to 5e-2 relative.
