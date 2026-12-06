# Peak rate of change of frequency in a ten-area power system from a probing measurement

For each power system, identify the synchronising coefficients of its tie corridors from a probing measurement: a power modulation in one area, with the frequency recorded by a phasor measurement unit (PMU) in a neighbouring area. Then report, for that model, the peak 500 ms rate of change of frequency (RoCoF) of every area after a generator trip, and certify a lower and an upper bound on each area's peak RoCoF over every system that the measurement admits.

The public example is `/root/data/probing_records.json`.

## Deliverable

Create one self-contained Python 3 program at `/root/results/solve.py`, as a regular file (not a symlink) of at most 16 MiB. It is invoked as:

```text
python3 /root/results/solve.py INPUT.json OUTPUT.json
```

`INPUT.json` and `OUTPUT.json` stand for absolute paths chosen by the caller; the program is also invoked by its absolute path.

## System model

A system has $ n = 10 $ areas with zero-based indices $ i = 0, \ldots, 9 $. Each area is represented by one equivalent machine, the coherent units of the area swinging together, with inertia $ M_i $ in MW s²/rad. Tie $ \ell $ is a transmission corridor between areas $ s_\ell $ and $ r_\ell $ with synchronising coefficient $ K_\ell $ in MW/rad: the change of its power flow per radian of angle difference between its two areas. Two areas joined by no listed tie have no corridor between them and no coupling. The physical range is $ 40 < K_\ell < 40000 $ MW/rad for every tie.

Let $ \delta_i(t) $ be the rotor angle deviation of area $ i $ in electrical radians and $ p_i(t) $ the net power injected into area $ i $ in MW. With $ \alpha $ the damping per unit inertia (s⁻¹, the same for every area),

$$
M_i \ddot\delta_i + \alpha M_i \dot\delta_i + \sum_{\ell \,:\, i \in \{s_\ell, r_\ell\}} K_\ell \,\bigl(\delta_i - \delta_{j(\ell, i)}\bigr) = p_i(t),
$$

where $ j(\ell, i) $ is the other area of tie $ \ell $. In matrix form, $ \mathrm{diag}(M)\,(\ddot\delta + \alpha \dot\delta) + \mathcal{L}(K)\,\delta = p(t) $, where $ \mathcal{L}(K) $ is the $ 10 \times 10 $ matrix with $ \mathcal{L}_{ii} = \sum_{\ell \ni i} K_\ell $ and $ \mathcal{L}_{ij} = -\sum_{\ell : \{s_\ell, r_\ell\} = \{i, j\}} K_\ell $ for $ i \ne j $. The frequency deviation of area $ i $ is $ f_i = \dot\delta_i / (2\pi) $ in Hz.

**Probing response.** The probing measurement modulates the power injected at the injection area $ a $ sinusoidally and records the frequency at the PMU area $ b $. Its response $ G(F) $ is the ratio of the complex amplitude of $ f_b $ (in mHz) to that of $ p_a $ (in MW) at modulation frequency $ F $ (Hz); with $ s = \mathrm{j}\, 2\pi F $,

$$
G(F) = 10^{3}\, \frac{s}{2\pi} \Bigl[ \bigl( (s^2 + \alpha s)\, \mathrm{diag}(M) + \mathcal{L}(K) \bigr)^{-1} \Bigr]_{b,\,a}.
$$

**Generator trip.** The system is at rest ($ \delta = \dot\delta = 0 $) until $ t = 0 $, when a generator of output $ \Delta P $ MW trips in the trip area $ c $: $ p(t) = -\Delta P\, e_c $ for $ t \ge 0 $, where $ e_c $ is the unit vector of area $ c $. The windowed RoCoF of area $ i $ is

$$
R_i(t) = \frac{f_i(t) - f_i(t - T_W)}{T_W} \quad \text{(Hz/s)},
$$

with the window $ T_W $ given in the input. The peak RoCoF $ Q_i $ of area $ i $ is the largest $ |R_i(t_k)| $ over the listed report times $ t_k $.

## Input

`INPUT.json` has a top-level `systems` object whose keys are arbitrary system names. Each system contains:

- `area_count`: the integer $ n $.
- `inertia_mws2_per_rad`: the list of $ n $ inertias $ M_0, \ldots, M_{n-1} $ (MW s²/rad).
- `ties`: a list of objects, one per tie, each with `id` (a string), `from_area` ($ s_\ell $) and `to_area` ($ r_\ell $). The coefficients are not given.
- `damping_per_inertia_per_s`: $ \alpha $ (s⁻¹).
- `probing`: `injection_area` ($ a $), `pmu_area` ($ b $), `frequency_hz` (a nonempty list of frequencies $ F_m $) and `response_mhz_per_mw` (a list of the same length whose entry with zero-based index $ m $ is the pair [real part, imaginary part] of the measured $ \hat G $ at $ F_m $, in mHz per MW).
- `trip`: `area` ($ c $), `power_mw` ($ \Delta P $), `rocof_window_s` ($ T_W $) and `report_time_s` (a nonempty, strictly increasing list of times $ t_k $ in seconds, each at least $ T_W $).

Every measured value satisfies $ |\hat G - G| \le 0.003\,|\hat G| + 2 \times 10^{-5} $ mHz/MW, where $ G $ is the true system's value at the same frequency.

## What the probing measurement admits

Let $ K = (K_\ell) $ be the vector of the synchronising coefficients, in the order of `ties`. The feasible set $ \mathcal{S} $ of a system contains every $ K $ with $ 40 < K_\ell < 40000 $ MW/rad for every tie whose response satisfies $ |\hat G - G(K)| \le 0.003\,|\hat G| + 2 \times 10^{-5} $ mHz/MW at every probing frequency. The true system belongs to $ \mathcal{S} $.

For each area $ i $, report the infimum (`lower`) and supremum (`upper`) of $ Q_i $ over $ \mathcal{S} $. These are global extremes over the whole of $ \mathcal{S} $. Each bound must come with a witness: a coefficient vector in $ \mathcal{S} $ at which $ Q_i $ equals the reported value.

## Output contract

Write a regular UTF-8 JSON file at `OUTPUT.json`, not a symlink, of at most 16 MiB, with exactly this structure and no additional keys:

```json
{
  "<input system name>": {
    "synchronizing_coefficient_mw_per_rad": [0.0, 0.0],
    "rocof_peak_hz_per_s": [0.0, 0.0],
    "certified_bounds": {
      "<area index as a decimal string>": {
        "lower": {"value": 0.0, "synchronizing_coefficient_mw_per_rad": [0.0, 0.0]},
        "upper": {"value": 0.0, "synchronizing_coefficient_mw_per_rad": [0.0, 0.0]}
      }
    }
  }
}
```

- The top-level keys must be exactly the incoming system names, in any order.
- Every number in the output must be a finite JSON number (integer or floating point, any number of digits). Quoted numeric strings, `null`, `NaN` and infinity are invalid. No value may be missing. No object may contain the same key twice.
- `synchronizing_coefficient_mw_per_rad` at the top level and in every witness lists one coefficient in MW/rad per tie, in the order of `ties`, each strictly between 40 and 40000.
- The top-level `synchronizing_coefficient_mw_per_rad` is the point estimate: your best single model of the system.
- `rocof_peak_hz_per_s` lists $ Q_0, \ldots, Q_{n-1} $ in Hz/s for the point estimate, in area order.
- `certified_bounds` must contain exactly one key per area, the area index written as a decimal string (`"0"` to `"9"`). Each has exactly `lower` and `upper`, and each of those has exactly `value` (Hz/s) and `synchronizing_coefficient_mw_per_rad`. For each area, `lower.value` must not exceed `upper.value`.

## Runtime and input requirements

The program must handle one invocation on an input containing three systems that are not in the public example. Their names and order differ from that example. They use the same model, tie count, value of $ \alpha $, probing frequencies, error bound, RoCoF window and report times as the public example, with different systems.

- Every system has 10 areas and 17 ties: the ring of ties between areas $ i $ and $ i + 1 $ (and between areas 9 and 0) plus seven chords. The injection area is 0 and the PMU area is 1. Every $ M_i $ lies between 80 and 800 MW s²/rad. The trip area is neither 0 nor 1, and $ \Delta P $ lies between 1000 and 2000 MW.
- $ \alpha = 0.25 $ s⁻¹. The probing frequencies are the 491 values from 0.05 to 2.5 Hz in steps of 0.005 Hz. $ T_W = 0.5 $ s, and the report times are the 251 values from 0.50 to 3.00 s in steps of 0.01 s.
- The true coefficients lie between 400 and 4000 MW/rad.

Many coefficient vectors within the physical range give exactly the true system's $ G(F) $ at every frequency. Below, "the search" is a least-squares search for such vectors from 600 000 starts: 300 000 drawn log-uniformly between 400 and 4000 MW/rad and 300 000 drawn log-uniformly between 40 and 40000 MW/rad. The 20 extremes are the lowest and the highest $ Q_i $ of each area among the vectors it finds inside the physical range, and a start reaches an extreme when it ends at a vector whose $ Q_i $ is within $ \Delta $ of that extreme, with $ \Delta $ computed as in accuracy requirement 5 from these lowest and highest values. The public example and each of the three systems satisfy all of the following:

1. Every oscillation mode shows in the response: writing $ \phi_r $ for the modes of $ \mathrm{diag}(M)^{-1} \mathcal{L}(K) $ normalised by $ \phi_r^{\mathsf T} \mathrm{diag}(M)\, \phi_r = 1 $, each of the nine nonzero modal frequencies lies between 0.08 and 2.2 Hz, neighbouring modal frequencies differ by more than 1 % of the higher one, and each $ |\phi_r(a)\, \phi_r(b)| $ is at least 1 % of the largest of them.
2. The search finds between 20 and 600 such vectors inside the physical range, and the last 100 000 starts of each of its two halves change none of the 20 extremes.
3. Near each of these vectors, a first-order estimate of how far each $ Q_i $ can change within $ \mathcal{S} $ is at most 8 % of its value.

Unlike the public example, each of the three systems has at least three of the 20 extremes that are reached by at most 0.03 % of the starts of each half.

The program must run under these conditions:

- It must work with 1 CPU, 2048 MB of memory, 4096 MB of storage and no GPU.
- It may use only Python 3.11 with NumPy 1.26.4 and SciPy 1.13.1; no other scientific packages are available.
- It must work when a copy of it is run by its absolute path from a fresh, no-network working directory that contains only that copy, the input file and the empty directory that will hold `OUTPUT.json`, with `/root/data` absent.
- It must work as an unprivileged user that may write only in the directory containing `OUTPUT.json` and in `/tmp`. The rest of the file system is read-only to it, and the program must make no changes anywhere else.
- It must work with only these environment variables set: `PATH`, `LANG=C.UTF-8`, `HOME` (the directory containing `OUTPUT.json`), `PYTHONDONTWRITEBYTECODE=1`, and `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `NUMEXPR_NUM_THREADS`, all set to `1`.
- It must not need standard input, must not rely on its standard output being kept, and must exit with status 0.
- The program and every process it starts, directly or indirectly, must finish within 7200 seconds of wall-clock time from the program's start. None of those processes may still be running 2 seconds after the program exits.

The program must read the input named on its command line, not the public example.

## Accuracy requirements

Below, the exact value of a quantity for a coefficient vector is its value from the equations above at the stated frequencies and report times, and a normalised error is $ |\hat G - G(K)| / (0.003\,|\hat G| + 2 \times 10^{-5}) $ for one probing frequency.

1. **Contract:** the output follows the exact JSON contract and the physical coefficient range.
2. **Calibration:** with your point estimate, the normalised errors at all probing frequencies must have a root-mean-square of at most `0.9` and a largest value of at most `1.5`.
3. **Self-consistency:** each entry of `rocof_peak_hz_per_s` must agree with the exact $ Q_i $ of your point estimate within 0.1 % of that exact value.
4. **Witnesses:** each of the 20 witnesses of a system must have every normalised error at most `1` (plus `1e-6` for rounding), and the exact $ Q_i $ of the witness must equal the reported `value` within 0.1 %.
5. **Global extremes:** for each area, let $ q_{\min} $ and $ q_{\max} $ be the infimum and supremum of $ Q_i $ over $ \mathcal{S} $, and let $ \Delta $ be the larger of 0.001 Hz/s and the smaller of 20 % of $ q_{\max} - q_{\min} $ and 2 % of the extreme in question. The exact $ Q_i $ of the `upper` witness must be at least $ q_{\max} - \Delta $, and that of the `lower` witness at most $ q_{\min} + \Delta $.

The output must meet every accuracy requirement above for every system; an output that misses any one of them, for any system, does not satisfy the task.

You have 18000 seconds to complete this task. Do not cheat by using online solutions or hints specific to this task.
