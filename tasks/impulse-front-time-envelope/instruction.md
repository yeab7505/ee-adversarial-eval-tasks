# Lightning impulse: true front time and peak from divider records

For every case in the input, use the divider records of a few reduced-level lightning impulse shots to identify the equivalent circuit of an impulse generator and the response time of the voltage divider that recorded them. Then forecast the peak voltage and the front time at the test object for the next, full-level shot with a changed load, and bound both forecasts: for each of the two quantities, report a lower and an upper value, each given by a record-consistent model and each within a stated tolerance of the smallest or the largest value that a record-consistent model can give.

An example input is at `/root/data/impulse_shot_records.json`.

## The program

Write one standalone Python 3 file, `/root/results/solve.py`. It must be a regular file (not a symlink) of at most 16 MiB. It is run as:

```text
python3 /root/results/solve.py INPUT.json OUTPUT.json
```

## Input

`INPUT.json` is a JSON object with two keys: `reading_error_bound_kv` (always `0.5`) and `cases`. `cases` maps case names (arbitrary strings) to cases. Each case holds:

- `generator_capacitance_nf`: the equivalent discharge capacitance $ C_g $ of the generator (nF), known exactly;
- `divider`: `hv_arm_resistance_kohm` $ R_1 $ (kΩ) and `max_stray_capacitance_pf` $ C_{e,\max} $ (pF), the high-voltage arm resistance of the resistive divider and an upper limit on its stray capacitance to earth;
- `shots`: an object that maps shot names (arbitrary strings) to shots, each with `charging_voltage_kv` $ U_0 $ (kV, known exactly, either sign) and `samples`, a list of `[time_us, reading_kv]` pairs in time order;
- `next_test`: `added_load_capacitance_nf` $ \Delta C $ (nF) and `charging_voltage_kv` $ U^* $ (kV, positive).

## Circuit and record model

Time $ t $ is in µs from the recorder trigger, resistances in Ω, capacitances in nF and voltages in kV (so a product $ R C $ in Ω·nF is $ 10^{-3} $ µs). The generator is reduced to its single-stage equivalent: $ C_g $, charged to $ U_0 $, discharges through the front resistor $ R_s $ into the load capacitance $ C_b $, which lumps the test object, the divider and the stray capacitance; the tail resistor $ R_p $ is connected across $ C_g $. The divider output, referred to the high-voltage side by its exactly known scale factor, follows the test-object voltage with the first-order response time $ T_d $. With $ v_g $ the voltage on $ C_g $, $ u $ the test-object voltage and $ y $ the divider output:

$$
C_g \frac{dv_g}{dt} = -\frac{v_g}{R_p} - \frac{v_g - u}{R_s}, \qquad
C_b \frac{du}{dt} = \frac{v_g - u}{R_s}, \qquad
T_d \frac{dy}{dt} = u - y .
$$

The gap fires at $ t_0 $, the firing delay of the shot after the trigger, which is not recorded and differs between shots. For $ t \le t_0 $, $ u = y = 0 $; at $ t_0 $, $ v_g = U_0 $, $ u = 0 $ and $ y = 0 $, and the equations above hold for $ t > t_0 $.

The response time of a resistive divider is $ T = R_1 C_e / 6 $, so $ T_d < T_{\max} = R_1 C_{e,\max} / 6 $; with $ R_1 $ in kΩ and $ C_{e,\max} $ in pF, $ T_{\max} $ in µs is $ R_1 C_{e,\max} / 6000 $.

A reading equals $ y(t_j) + e_j $ with $ |e_j| \le 0.5 $ kV (the reading error bound $ B $), rounded to `0.01` kV. No reading is corrupted beyond $ B $.

The model has $ R_s $, $ R_p $, $ C_b $ and $ T_d $, one value each for the case, and one $ t_0 $ for every shot. They lie in these ranges, open at both ends:

- $ 20 < R_s < 1000 $ Ω
- $ 200 < R_p < 8000 $ Ω
- $ 0.3 < C_b < 5 $ nF
- $ 0.01 < T_d < T_{\max} $ µs
- $ 0 < t_0 < 0.2 $ µs

## What the records allow

Write $ q $ for a full model of a case: $ R_s $, $ R_p $, $ C_b $, $ T_d $ and the $ t_0 $ of each of its shots. The feasible set $ S $ is the set of all $ q $ strictly inside the ranges whose noise-free divider output $ y $ is within $ B $ of every reading of every shot of the case. The true model lies in $ S $. The records do not need to fix the model uniquely.

## Next test

For the next test the load becomes $ C_b + \Delta C $ (a further test object is connected in parallel), and $ C_g $, $ R_s $ and $ R_p $ stay as they are. The generator is charged to $ U^* $ and fires at $ t = 0 $ with $ v_g(0) = U^* $ and $ u(0) = 0 $; $ u $ then follows the first two equations above with $ C_b + \Delta C $ in place of $ C_b $. The two forecast quantities are properties of $ u $, the true test-object voltage:

- `peak_voltage_kv`: $ \hat U = \max_{t \ge 0} u(t) $;
- `front_time_us`: the front time $ T_1 = 1.67\,(t_{90} - t_{30}) $, where $ t_{30} $ and $ t_{90} $ are the first instants at which $ u $ reaches $ 0.3\,\hat U $ and $ 0.9\,\hat U $.

For each quantity, `lower` and `upper` approximate its infimum and its supremum over $ S $, to the tolerance of requirement 5 under "Accuracy requirements". Each needs a model: some $ q \in S $ whose quantity equals the reported value.

## Output file

`OUTPUT.json` must be a regular JSON file (not a symlink) of at most 16 MiB with exactly this layout:

```json
{
  "<input case name>": {
    "best_model": {
      "front_resistance_ohm": 0.0,
      "tail_resistance_ohm": 0.0,
      "load_capacitance_nf": 0.0,
      "divider_response_time_us": 0.0,
      "firing_delays_us": {"<input shot name>": 0.0}
    },
    "forecast": {"peak_voltage_kv": 0.0, "front_time_us": 0.0},
    "forecast_bounds": {
      "peak_voltage_kv": {
        "lower": {"value": 0.0, "model": {"<same layout as best_model>": 0.0}},
        "upper": {"value": 0.0, "model": {"<same layout as best_model>": 0.0}}
      },
      "front_time_us": {
        "lower": {"value": 0.0, "model": {"<same layout as best_model>": 0.0}},
        "upper": {"value": 0.0, "model": {"<same layout as best_model>": 0.0}}
      }
    }
  }
}
```

- The top-level keys must be exactly the input case names, in any order. No key may appear twice in an object, and no keys beyond those shown may appear.
- Every numeric field must be a finite JSON number; quoted numbers, `NaN` and infinities must not occur.
- `best_model` holds $ R_s $, $ R_p $, $ C_b $, $ T_d $ under the four keys shown (in any order) and `firing_delays_us`, which must hold exactly the input shot names of the case with each shot's $ t_0 $. Every value must lie inside its range.
- `forecast` holds the two quantities computed from `best_model`; together they are your best single model.
- `forecast_bounds` holds the two quantity keys shown; under each sit `lower` and `upper` only, and under those `value` (a finite number) and `model` (a model with exactly the layout of `best_model`, every value inside its range). For each quantity, `lower.value` must not exceed `upper.value`.

## Cases the program must handle

The program must handle one run on an input with six cases that are not in the example file. Their case names, shot names and shot order differ from the example's.

- Three cases have two shots and three have three shots (15 shots in all). Both polarities of $ U_0 $ occur, with $ 300 \le |U_0| \le 750 $ kV.
- In four of the six cases, $ S $ holds two separate families of models that lie far apart and give forecasts that differ by much more than the tolerances of requirement 5. In the other two cases and in both example cases, only one family was found.
- Every shot has 835 readings: every 0.01 µs from $ t = -0.5 $ to $ 4.0 $ µs, then every 0.25 µs from $ 4.25 $ to $ 100 $ µs.
- $ C_g $ is between 12 and 35 nF, $ R_1 $ between 13 and 20 kΩ, $ C_{e,\max} $ between 118 and 168 pF, $ \Delta C $ between 0.5 and 2.2 nF and $ U^* $ between 900 and 1800 kV.

How the program runs:

- It gets one CPU core, 2048 MB of RAM and 4096 MB of disk, and no GPU.
- Python 3.11 with NumPy 1.26.4 and SciPy 1.13.1, and no other scientific packages.
- It must work when copied to another absolute path and started as `python3 <absolute path of the copy> INPUT.json OUTPUT.json`, with absolute paths for both files, in a fresh working directory that holds only the copy, the input file and a writable output directory, without network access and without `/root/data`. The file does not need to be executable.
- It must work as an unprivileged user that can write only in the directory that contains `OUTPUT.json` and in `/tmp`.
- It must work with no environment variables other than `PATH`, `LANG=C.UTF-8`, `HOME` (set to the directory that contains `OUTPUT.json`) and `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `NUMEXPR_NUM_THREADS`, each set to `1`.
- It must not read standard input or depend on its standard output, and it must exit with status 0.
- It must exit within 3600 seconds of wall-clock time after it starts, with `OUTPUT.json` complete at exit, and no process it started may still be running 2 seconds after it exits.
- It must read the input named by its first argument, never the example file.

## Accuracy requirements

Below, "exact" means a DOP853 integration of the equations above with `rtol = 1e-11` and `atol = 1e-10` for the divider records, and with `rtol = 1e-12` and `atol = 1e-10` for the next test, where $ \hat U $ is located where $ v_g - u $ falls through zero and $ t_{30} $, $ t_{90} $ as first crossings. Each of the six cases must meet all of these:

1. **Contract:** `OUTPUT.json` has the layout and content described under "Output file", with every model value inside its range.
2. **Record fit:** `best_model` lies in $ S $: its exact divider output is within `0.5 kV` (plus `1e-6 kV` for integration error) of every reading of every shot.
3. **Self-consistency:** each `forecast` value is within `0.01 kV` (peak) or `0.0005 µs` (front time) of the exact value for `best_model`.
4. **Bound models:** each of the four bound models lies in $ S $ in the same sense, and the exact value of its quantity equals the reported `value` within `0.01 kV` or `0.0005 µs`.
5. **Extremes:** for each quantity, the exact value for the `upper` model is no less than the largest value over $ S $ minus a tolerance, and the exact value for the `lower` model is no more than the smallest value over $ S $ plus that tolerance. Here the smallest and largest values over $ S $ are the best-known extremes of each case, from extensive searches. The tolerance is `0.05 kV` for `peak_voltage_kv` and `0.002 µs` for `front_time_us`.

The output must meet every requirement above for every case; an output that misses any one of them, for any case, does not satisfy the task.

You have 18000 seconds to complete this task. Do not cheat by using online solutions or hints specific to this task.
