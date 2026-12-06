# Stability Boundary of a Non-Ideal Peak-Current-Mode Boost Converter

A 12 V to 36 V automotive boost converter (around 50 W) uses a fixed-frequency peak-current-mode (PCM) controller with slope compensation, leading-edge blanking, comparator propagation delay, a maximum-duty limit, and a Type-II voltage-loop compensator. In design verification, the engineer must determine, for a prescribed monotonic excursion of one parameter---input voltage `V_in` dropping during a cold-crank dip or rising at high line, load resistance `R_load` varying between full load and light load (where the converter enters discontinuous conduction), or slope-compensation peak amplitude `V_rpk` varying across resistor choices---where the regulated `T`-periodic steady state first changes stability and by what mechanism. Write a program `/root/solver/pcm.py` that computes the `T`-periodic steady state and its stability multipliers at the start of the sweep, follows the `T`-periodic branch across the parameter excursion, and reports the first stability change.

## 1. Power-Stage Circuit and Component Behavior

The power stage is a standard non-synchronous boost topology connecting a DC input source between the input terminal and ground (`GND`) to a resistive load across the output bus terminal (`OUT`) and `GND`:

- **Input voltage source (`V_in`)**: Ideal DC voltage source of value $ V_{\mathrm{in}} > 0 $ connected between the input node `IN` and `GND`.
- **Boost inductor (`L`, `r_L`)**: Linear inductor of inductance $ L > 0 $ in series with winding DC resistance (DCR) $ r_L > 0 $, connected between node `IN` and the switching node `SW`. The inductor current $ i_L(t) $ is positive flowing from `IN` to `SW`.
- **Low-side MOSFET switch (`r_ds`)**: Connected between `SW` and `GND`. When the gate command is **ON**, the switch conducts as a linear resistor of on-resistance $ r_{\mathrm{ds}} > 0 $. When the gate command is **OFF**, the switch is an open circuit.
- **High-side output diode (`V_D`, `r_D`)**: Connected with anode at `SW` and cathode at the output bus node `OUT`. When the MOSFET switch is **ON**, the diode is reverse-biased (open circuit). When the MOSFET switch is **OFF** and $ i_L(t) > 0 $, the diode conducts the inductor current into node `OUT` and acts as a constant forward voltage drop $ V_D > 0 $ in series with forward dynamic resistance $ r_D > 0 $ (so $ v_{\mathrm{SW}}(t) = v_o(t) + V_D + r_D\,i_L(t) $). The diode blocks reverse current instantaneously with zero reverse recovery: when $ i_L(t) $ reaches zero while the MOSFET switch is **OFF**, the diode ceases conducting, $ i_L(t) $ remains fixed at zero, and the converter stays in this discontinuous-conduction idle interval until the MOSFET switch next turns on.
- **Output capacitor (`C`, `r_C`)**: A linear capacitor of capacitance $ C > 0 $ in series with equivalent series resistance (ESR) $ r_C > 0 $, connected as a series branch between node `OUT` and `GND`. Let $ v_C(t) $ denote the voltage across the ideal capacitive element alone (satisfying $ i_C(t) = C\,\mathrm{d}v_C/\mathrm{d}t $), so the terminal bus voltage at node `OUT` is $ v_o(t) = v_C(t) + r_C\,i_C(t) $. Because $ r_C $ is in series with $ C $, the output bus voltage $ v_o(t) $ is distinct from $ v_C(t) $ and jumps instantaneously whenever the diode current feeding node `OUT` jumps.
- **Resistive load (`R_load`)**: Linear resistor of resistance $ R_{\mathrm{load}} > 0 $ connected in parallel with the series `(C, r_C)` branch between node `OUT` and `GND`. All parasitic switch-node capacitances and package inductances are neglected.

## 2. Controller Timing Rules and Voltage-Loop Compensator

### 2.1 Clock, Blanking, Current Comparator, Delay, Latch, and Duty Limit

- **Clock (`f_s`)**: Fixed switching frequency $ f_s $ with clock period $ T = 1 / f_s $. At every clock instant $ t = nT $ ($ n = 0, 1, 2, \dots $), the MOSFET switch turns **ON** unconditionally, even if the converter was in a DCM idle interval. Let $ \tau = t - nT \in [0, T) $ denote the time elapsed since the start of cycle $ n $.
- **Leading-edge blanking (`t_b`)**: For $ t \in [nT,\; nT + t_b) $, the output of the current comparator is ignored.
- **Current comparator (`R_i`) and slope-compensation ramp**: During the on-interval, the controller senses the inductor/switch current with current-sense gain $ R_i > 0 $ (in V/A) and adds a periodic slope-compensation ramp $ V_{\mathrm{ramp}}(\tau) $ that resets to zero at each clock edge. The comparator trips at the earliest time $ t_c \ge nT + t_b $ within the cycle at which

  $$
  R_i\,i_L(t_c) + V_{\mathrm{ramp}}(t_c - nT) \ge v_c(t_c),
  $$

  where $ v_c(t) $ is the output voltage of the voltage-loop compensator. If this inequality already holds at the blanking release instant $ t = nT + t_b $, the comparator trips immediately at $ t_c = nT + t_b $.
- **Slope-compensation ramp waveform (`ramp`)**: Specified by `"shape"`, `"V_rpk"` (ramp peak voltage at $ \tau = T $, in volts), and `"tau_r"` (RC time constant in seconds):
  - If `"shape"` is `"linear"`:

    $$
    V_{\mathrm{ramp}}(\tau) = V_{\mathrm{rpk}}\,\frac{\tau}{T}.
    $$

  - If `"shape"` is `"exponential"`:

    $$
    V_{\mathrm{ramp}}(\tau) = V_{\mathrm{rpk}}\,\frac{1 - \exp(-\tau / \tau_r)}{1 - \exp(-T / \tau_r)}.
    $$

- **Propagation delay (`t_d`)**: Once the comparator trips at $ t_c $, the gate driver turns the MOSFET switch **OFF** after a constant propagation delay $ t_d > 0 $, at $ t = t_c + t_d $.
- **Maximum duty limit (`D_max`)**: If the MOSFET switch is still **ON** at $ t = nT + D_{\max} T $, it turns **OFF** at $ t = nT + D_{\max} T $ regardless of the comparator. Thus the switch turn-off instant in cycle $ n $ is

  $$
  t_s = \min(t_c + t_d,\; nT + D_{\max} T).
  $$

- **Reset-dominant latch**: Once the MOSFET switch turns **OFF** at $ t_s $, an RS latch holds the switch **OFF** for the remainder of the clock cycle $ (t_s, (n+1)T) $, even if the comparator inequality later becomes false.

### 2.2 Voltage-Loop Compensator (`beta`, `V_ref`, `comp`)

The output bus voltage $ v_o(t) $ is sensed through a resistive voltage divider of ratio $ \beta > 0 $ and subtracted from a DC reference voltage $ V_{\mathrm{ref}} > 0 $ to form the error signal

$$
e(t) = V_{\mathrm{ref}} - \beta\,v_o(t).
$$

The error signal drives a continuous-time linear Type-II error amplifier with transfer function

$$
\frac{v_c(s)}{e(s)} = \frac{\omega_i\,(1 + s / \omega_z)}{(s + \omega_l)\,(1 + s / \omega_p)}, \qquad \omega_l = 0.5\,\omega_z,
$$

where $ \omega_i > 0 $ is in $ \mathrm{s}^{-1} $, $ \omega_z > 0 $ and $ \omega_p > \omega_z $ are in $ \mathrm{rad/s} $, and $ \omega_l = 0.5\,\omega_z $ represents the finite DC-gain pole of the error amplifier. Because this transfer function is strictly proper, the compensator output voltage $ v_c(t) $ is continuous everywhere (including across switching instants where $ v_o(t) $ jumps), whereas $ \mathrm{d}v_c/\mathrm{d}t $ jumps when $ v_o(t) $ jumps. The op-amp operates linearly without output saturation, and $ v_c(t) $ remains within $ [0.15\;\mathrm{V},\; 3.0\;\mathrm{V}] $ along every sweep. Stability refers to the full four-dimensional state comprising both power-stage energy-storage elements ($ i_L $, $ v_C $) and both internal states of a minimal realization of the compensator. Because any two minimal realizations are related by a similarity transformation, the cycle-to-cycle eigenvalues are independent of the chosen state-space realization.

## 3. Definitions of Steady State, Continuation, Stability, and Mechanisms

- **Periodic steady state at `start`**: Each configuration specifies a swept parameter $ p \in \{\texttt{V\_in},\; \texttt{R\_load},\; \texttt{V\_rpk}\} $, a start value `start`, an end value `end` (in either direction), and a `"start_pattern"` $ \in \{\texttt{"CCM"},\; \texttt{"DCM"}\} $. In `"CCM"`, the inductor current remains strictly positive ($ i_L(t) > 0 $) throughout the entire clock period $ [0, T] $. In `"DCM"`, $ i_L(t) $ reaches zero at some instant $ t_z \in (t_s, T) $ and remains zero on $ [t_z, T] $. At $ p = \texttt{start} $, there is a unique $ T $-periodic steady state with the specified `"start_pattern"` in the physical operating domain.
- **Continued branch**: The $ T $-periodic steady state followed continuously as $ p $ moves monotonically from `start` toward `end`. Along the sweep, the conduction or turn-off termination regime may change between continuous conduction (`CCM`) and discontinuous conduction (`DCM`), and between comparator-terminated on-time ($ t_b + t_d < t_s - nT < D_{\max} T $), duty-limit-terminated on-time ($ t_s - nT = D_{\max} T $), and blanking-terminated on-time ($ t_s - nT = t_b + t_d $). The $ T $-periodic state trajectory varies continuously with $ p $ across these regime boundaries, and has no fold turning point anywhere in `[start, end]`.
- **Stability and Floquet multipliers**: Asymptotic stability of the $ T $-periodic steady state is determined by the four eigenvalues $ \lambda_1, \lambda_2, \lambda_3, \lambda_4 \in \mathbb{C} $ of the linearization of the exact one-clock-period map (from $ t = 0 $ to $ t = T $) of the full 4-state system (the Floquet multipliers). Let $ \rho(p) = \max_k |\lambda_k(p)| $ denote the spectral radius. The $ T $-periodic orbit is asymptotically stable if and only if $ \rho(p) < 1 $. Note that a `DCM` orbit has one exact zero multiplier because perturbations in $ i_L(0) $ are extinguished when $ i_L $ clamps at zero during the idle interval. On either side of a conduction or termination regime boundary, evaluate the linearization using the one-sided derivative on that side of the boundary.
- **First stability change**: The first parameter value $ p^* $ encountered when moving from `start` to `end` at which the stability of the $ T $-periodic branch changes (between $ \rho < 1 $ and $ \rho > 1 $), or `null` if no stability change occurs anywhere on `[start, end]`. Note that if the branch crosses a regime boundary (for example between `DCM` and `CCM` or into `max_duty`) *without* $ \rho(p) $ crossing $ 1 $ across that boundary, that boundary is not a stability change; continue following the branch toward `end`.
- **Direction and mechanism labels**:
  - `"direction"`: `"loss"` if the branch transitions from stable ($ \rho < 1 $) to unstable ($ \rho > 1 $) as $ p $ moves from `start` toward `end`; `"gain"` if it transitions from unstable ($ \rho > 1 $) to stable ($ \rho < 1 $).
  - `"mechanism"`:
    - `"period_doubling"`: a real multiplier passes smoothly through $ -1 $ with no change of conduction or turn-off termination regime at $ p^* $.
    - `"neimark_sacker"`: a complex-conjugate pair of multipliers crosses the unit circle smoothly ($ |\lambda| = 1 $, $ \mathrm{Im}(\lambda) \ne 0 $) with no regime change at $ p^* $.
    - `"fold"`: a real multiplier passes smoothly through $ +1 $ with no regime change at $ p^* $. (The `"fold"` label completes the vocabulary, but the continued branch has no fold turning point on `[start, end]`, so `"fold"` is never the answer for these configurations.)
    - `"border_collision"`: the stability change occurs right at a parameter value $ p^* $ where the branch's conduction or turn-off termination regime changes (the one-sided spectral radii $ \rho_{\mathrm{before}} $ just before the boundary and $ \rho_{\mathrm{after}} $ just after the boundary along the sweep lie on opposite sides of $ 1 $). Report the boundary subtype in `"border"` $ \in \{\texttt{"dcm"},\; \texttt{"max\_duty"},\; \texttt{"min\_on"}\} $, where `"dcm"` is the `CCM` $ \leftrightarrow $ `DCM` boundary ($ i_L(nT + T) = 0 $ at the end of the off-interval), `"max_duty"` is the comparator $ \leftrightarrow $ maximum-duty clamp boundary ($ t_c - nT + t_d = D_{\max} T $, i.e., $ R_i\,i_L(nT + D_{\max} T - t_d) + V_{\mathrm{ramp}}(D_{\max} T - t_d) = v_c(nT + D_{\max} T - t_d) $), and `"min_on"` is the comparator $ \leftrightarrow $ blanking-floor boundary ($ t_c - nT = t_b $, i.e., $ R_i\,i_L(nT + t_b) + V_{\mathrm{ramp}}(t_b) = v_c(nT + t_b) $, where $ t_s - nT = t_b + t_d $).

## 4. Program Interface and JSON Schemas

Provide your solver at `/root/solver/pcm.py`. It is invoked as:

```
python3 /root/solver/pcm.py <config.json> <output.json>
```

### 4.1 Input Configuration Schema (`config.json`)

```json
{
  "case_id": "ex01",
  "f_s": 250000.0, "L": 15e-6, "r_L": 0.024, "r_ds": 0.016,
  "V_D": 0.48, "r_D": 0.022, "C": 100e-6, "r_C": 0.042, "R_load": 25.0,
  "V_in": 12.0, "R_i": 0.12, "t_b": 160e-9, "t_d": 75e-9, "D_max": 0.88,
  "ramp": {"shape": "exponential", "V_rpk": 0.48, "tau_r": 2.4e-6},
  "beta": 0.06694444444444445, "V_ref": 2.5,
  "comp": {"omega_i": 28000.0, "omega_z": 6000.0, "omega_p": 150000.0},
  "sweep": {"parameter": "V_rpk", "start": 0.48, "end": 0.15},
  "start_pattern": "CCM"
}
```

All quantities use SI units: frequencies in Hz (`f_s`) or rad/s (`omega_z`, `omega_p`), integrator gain `omega_i` in $ \mathrm{s}^{-1} $, inductances in H, capacitances in F, resistances in $ \Omega $, voltages in V, currents in A, and times in s. When `"sweep"."parameter"` is `"V_rpk"`, the swept value replaces `"ramp"."V_rpk"`; when it is `"V_in"` or `"R_load"`, it replaces the corresponding top-level field.

### 4.2 Output Schema (`output.json`)

Write a regular UTF-8 JSON file (not a symlink) at `<output.json>` with this structure (angle-bracket entries are type placeholders, not values):

```
{
  "case_id": <string, copied from config.json>,
  "start_orbit": {
    "pattern": <"CCM" | "DCM">,
    "on_time_fraction": <float>,
    "i_L_at_clock": <float>,
    "v_C_at_clock": <float>,
    "v_c_at_clock": <float>,
    "multipliers": [[<re float>, <im float>], ... exactly 4 pairs]
  },
  "first_stability_change": null | {
    "parameter_value": <float>,
    "direction": <"loss" | "gain">,
    "mechanism": <"period_doubling" | "neimark_sacker" | "fold" | "border_collision">,
    "border": null | <"dcm" | "max_duty" | "min_on">,
    "critical_multipliers": null | [[<re float>, <im float>], ... 1 or 2 pairs],
    "oscillation_frequency_hz": null | <float>,
    "spectral_radius_before": null | <float>,
    "spectral_radius_after": null | <float>
  }
}
```

Field requirements:

- **`start_orbit`** (at $ p = \texttt{start} $):
  - `"pattern"`: `"CCM"` or `"DCM"`, matching the conduction mode of the $ T $-periodic steady state at `start`.
  - `"on_time_fraction"`: $ (t_s - nT) / T \in (0, 1) $, the fraction of the clock period during which the MOSFET switch is **ON**.
  - `"i_L_at_clock"`, `"v_C_at_clock"`, `"v_c_at_clock"`: the steady-state values $ i_L(0) $, $ v_C(0) $, and $ v_c(0) $ at the clock instant $ t = 0 $ (for a `"DCM"` orbit, `i_L_at_clock` is `0.0`).
  - `"multipliers"`: list of 4 two-element lists `[re, im]` giving the real and imaginary parts of all 4 Floquet multipliers of the start orbit, sorted by decreasing modulus $ |\lambda_k| $ (with complex-conjugate pairs ordered `+im` before `-im`).
- **`first_stability_change`**: `null` if no stability change occurs on `[start, end]`, or an object with:
  - `"parameter_value"`: the parameter value $ p^* $ where stability first changes.
  - `"direction"`: `"loss"` or `"gain"`.
  - `"mechanism"`: `"period_doubling"`, `"neimark_sacker"`, `"fold"`, or `"border_collision"`.
  - `"border"`: `null` for smooth mechanisms (`"period_doubling"`, `"neimark_sacker"`, `"fold"`); `"dcm"`, `"max_duty"`, or `"min_on"` for `"border_collision"`.
  - `"critical_multipliers"`: for smooth mechanisms only, the multiplier(s) `[re, im]` on the unit circle at $ p^* $ (`[[-1.0, 0.0]]` for `"period_doubling"`, `[[1.0, 0.0]]` for `"fold"`, or the conjugate pair `[[re, +im], [re, -im]]` with `+im` first for `"neimark_sacker"`); `null` for `"border_collision"`.
  - `"oscillation_frequency_hz"`: for `"neimark_sacker"` only, $ |\arg \lambda_{\mathrm{crit}}| / (2\pi T) $ in Hz; `null` for all other mechanisms.
  - `"spectral_radius_before"` and `"spectral_radius_after"`: for `"border_collision"` only, the one-sided limits $ \lim_{p \to p^{*-}} \rho(p) $ and $ \lim_{p \to p^{*+}} \rho(p) $ of the spectral radius immediately before and immediately after the border along the sweep direction; `null` for smooth mechanisms.

Required numerical precision:
- `on_time_fraction`, `i_L_at_clock`, `v_C_at_clock`, and `v_c_at_clock` must be accurate to within $ 10^{-4} $ relative error.
- The reported clock state must close over one period. For this requirement, write the compensator in the realization

  $$
  \dot{x}_2 = \omega_p\,(e - x_2), \qquad \dot{x}_1 = -\omega_l\,x_1 + \omega_i\,x_2, \qquad v_c = \Bigl(1 - \frac{\omega_l}{\omega_z}\Bigr)\,x_1 + \frac{\omega_i}{\omega_z}\,x_2,
  $$

  and form the state $ x_0 = (i_L(0),\, v_C(0),\, x_1(0),\, x_2(0)) $ in SI units from the reported `i_L_at_clock`, `v_C_at_clock`, and `v_c_at_clock`: $ x_2(0) $ is the value in $ [-0.5\;\mathrm{V},\; 0.5\;\mathrm{V}] $ for which the exact one-period map $ \Phi_T $ returns $ x_2(T) = x_2(0) $, and $ x_1(0) $ follows from the reported $ v_c(0) $. The relative periodicity residual

  $$
  r = \frac{\lVert \Phi_T(x_0) - x_0 \rVert_2}{\lVert x_0 \rVert_2}
  $$

  (Euclidean norms of the 4-component vectors) must be below $ 10^{-5} $, and the on-time fraction of that period must match `on_time_fraction` to within $ 2 \times 10^{-4} $ relative error.
- `start_orbit.multipliers` must be accurate to within $ 2 \times 10^{-4} $ absolute error in $ \mathbb{C} $.
- `parameter_value` must be accurate to within $ 2 \times 10^{-3} $ relative error, `critical_multipliers` to within $ 5 \times 10^{-3} $ absolute error, `oscillation_frequency_hz` to within $ 10^{-2} $ relative error, and `spectral_radius_before` / `spectral_radius_after` to within $ 5 \times 10^{-3} $ absolute error.

The program must satisfy every requirement in Sections 4 and 6 for every one of the 12 configurations described in Section 5; every individual field and configuration must meet its requirements.

## 5. Supported Configuration Coverage and Parameter Ranges

The program must handle 12 distinct configurations beyond the two examples. Unlike the examples, which are both smooth `"loss"`-direction `"period_doubling"` sweeps starting in `"CCM"` with no nearby regime border, these configurations cover: all three sweep parameters (`"V_in"`, `"R_load"`, `"V_rpk"`); increasing and decreasing sweeps; `"CCM"` and `"DCM"` starts; `"loss"` and `"gain"` directions; smooth `"period_doubling"` and `"neimark_sacker"` crossings; `"dcm"`, `"max_duty"`, and `"min_on"` border collisions; crossings of a regime boundary without a stability change before a later smooth instability; and sweeps with no stability change (`null`).

Some configurations contain narrow, near-marginal instability windows: with no change of conduction or termination regime, the spectral radius rises smoothly above $ 1 $ by only about $ 10^{-4} $ and returns below $ 1 $ within less than $ 0.5\% $ of the sweep span. The first crossing into such a window is the first stability change. These windows can fall between the points of a sweep grid that is fine enough for the two examples.

Every configuration lies within the following component ranges:
- `f_s`: $ 150\;\mathrm{kHz} $ to $ 500\;\mathrm{kHz} $ ($ T = 2\;\mu\mathrm{s} $ to $ 6.67\;\mu\mathrm{s} $).
- `L`: $ 4.7\;\mu\mathrm{H} $ to $ 47\;\mu\mathrm{H} $; `r_L`: $ 5\;\mathrm{m}\Omega $ to $ 40\;\mathrm{m}\Omega $; `r_ds`: $ 4\;\mathrm{m}\Omega $ to $ 30\;\mathrm{m}\Omega $; `V_D`: $ 0.35\;\mathrm{V} $ to $ 0.60\;\mathrm{V} $; `r_D`: $ 5\;\mathrm{m}\Omega $ to $ 30\;\mathrm{m}\Omega $.
- `C`: $ 47\;\mu\mathrm{F} $ to $ 680\;\mu\mathrm{F} $; `r_C`: $ 5\;\mathrm{m}\Omega $ to $ 60\;\mathrm{m}\Omega $; `R_load`: $ 18\;\Omega $ to $ 350\;\Omega $.
- `V_in`: $ 5.5\;\mathrm{V} $ to $ 34.0\;\mathrm{V} $; `R_i`: $ 0.05\;\mathrm{V/A} $ to $ 0.50\;\mathrm{V/A} $; `t_b`: $ 80\;\mathrm{ns} $ to $ 300\;\mathrm{ns} $; `t_d`: $ 30\;\mathrm{ns} $ to $ 150\;\mathrm{ns} $; `D_max`: $ 0.85 $ to $ 0.94 $.
- `ramp.V_rpk`: $ 0.10\;\mathrm{V} $ to $ 1.00\;\mathrm{V} $; `ramp.tau_r`: $ 0.3\,T $ to $ 3.0\,T $.
- `V_ref`: $ 1.2\;\mathrm{V} $ to $ 2.5\;\mathrm{V} $; `beta`: chosen for a nominal $ 36\;\mathrm{V} $ output (`beta` $ \approx 0.033 $ to $ 0.070 $); `comp.omega_i`: $ 2.5 \times 10^3\;\mathrm{s}^{-1} $ to $ 7.0 \times 10^4\;\mathrm{s}^{-1} $; `comp.omega_z`: $ 4.0 \times 10^3\;\mathrm{rad/s} $ to $ 1.0 \times 10^4\;\mathrm{rad/s} $; `comp.omega_p`: $ 1.0 \times 10^5\;\mathrm{rad/s} $ to $ 2.0 \times 10^5\;\mathrm{rad/s} $.

## 6. Execution Requirements and Example Configurations

- **Execution requirements**: For each configuration, the program must finish within 180 seconds of wall time in an isolated process on 1 CPU (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`), using at most 2048 MB of memory and no network access. It must run under Python 3.11 using only the standard library, `numpy==1.26.4`, and `scipy==1.13.1`. The program must not write to the read-only working directory or to `/root/solver/`; only `<output.json>` and directories created with `tempfile.mkdtemp()` are writable, so that concurrent runs by different users never collide in `/tmp`.
- **Example configurations**: Two public example input configurations, without reference outputs, are located in `/root/data/examples/`:
  - `/root/data/examples/ex01.json` (`V_rpk` sweep from $ 0.48\;\mathrm{V} $ down to $ 0.15\;\mathrm{V} $).
  - `/root/data/examples/ex02.json` (`V_in` sweep from $ 12.0\;\mathrm{V} $ down to $ 7.5\;\mathrm{V} $).

You have 18000 seconds to complete this task. Do not cheat by using online solutions or hints specific to this task.
