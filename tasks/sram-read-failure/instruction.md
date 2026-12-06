# Read-failure probabilities of an SRAM column under transistor mismatch

For each SRAM column in the input, compute the exact probability of a read-access failure at each of three sense times and the exact probability of a read upset, and give for each of these four events its design point: the point of the failure set closest to nominal in standardised mismatch space, with its norm.

The public example is `/root/data/sram_column_records.json`.

## Deliverable

Create one self-contained Python 3 program at `/root/results/solve.py`, as a regular file (not a symlink) of at most 16 MiB. It is invoked as:

```text
python3 /root/results/solve.py INPUT.json OUTPUT.json
```

`INPUT.json` and `OUTPUT.json` stand for absolute paths chosen by the caller; the program is also invoked by its absolute path.

## Column model

A column has $ N $ six-transistor cells on one bitline pair, lines A and B, and one latch-type sense amplifier. Cells are numbered $ 0 \ldots N-1 $ (zero-based). Cell $ j $ stores bit $ b_j $; its 0-node faces line A if $ b_j = 0 $ and line B if $ b_j = 1 $. Cell $ i $ is read. At $ t = 0 $ both lines are at $ V_{DD} $ and the word line of cell $ i $ steps from 0 to $ V_{DD} $; every other word line stays at 0 V. Line D is the line facing the 0-node of cell $ i $ and line R is the other line; $ s_D = +1 $ if D is line A and $ s_D = -1 $ if D is line B.

The thermal voltage is $ v_T = k_B T / q $ with $ k_B = 1.380649 \times 10^{-23} $ J/K and $ q = 1.602176634 \times 10^{-19} $ C. The slope factor $ n $ and the DIBL coefficient $ \eta $ are common to all transistors.

**Mismatch.** Every transistor $ m $ that enters the model has a threshold shift $ \Delta V_{th,m} = \sigma_m z_m $, where the $ z_m $ are independent standard normal variables and $ \sigma_m $ is given in the input. A positive $ z_m $ raises the threshold magnitude of an NMOS or PMOS transistor. The variables are:

- for cell $ i $: its access transistor on the 0-node side (`access_0`), the pull-down on the 0-node side (`pull_down_0`), the pull-up on the 1-node side (`pull_up_1`) and the pull-down on the 1-node side (`pull_down_1`);
- for every other cell $ j $: its access transistor on the 0-node side, $ z_j $;
- for the sense amplifier: one variable per listed device, $ z_{SA,k} $, $ k = 0 \ldots K-1 $.

The remaining transistors are left out. During the read, the pull-up on the 0-node side of every cell is off with its gate at $ V_{DD} $, the access transistor on the 1-node side of cell $ i $ has its gate–source voltage below threshold because line R stays within a few hundred millivolts of $ V_{DD} $, and the access transistor on the 1-node side of every other cell has a gate–source voltage of minus the line voltage. Their currents are neglected.

**On-state current** (simplified EKV model with DIBL). For an NMOS transistor with gate–source voltage $ V_{GS} $ and drain–source voltage $ V_{DS} \ge 0 $:

$$
I_D = 2 n \beta v_T^2 \left[ \ln^2\!\left(1 + e^{(V_{GS} - V_{th})/(2 n v_T)}\right) - \ln^2\!\left(1 + e^{(V_{GS} - V_{th} - n V_{DS})/(2 n v_T)}\right) \right], \qquad V_{th} = V_{th0,n} + \Delta V_{th} - \eta V_{DS}.
$$

A PMOS transistor uses the same expression with $ V_{SG} $, $ V_{SD} $, $ V_{th0,p} $ and its own $ \beta $. All access and pull-down transistors share $ \beta_{ax} $ or $ \beta_{pd} $ and $ \sigma_{ax} $ or $ \sigma_{pd} $; the pull-ups share $ \beta_{pu} $ and $ \sigma_{pu} $. There is no body effect.

**Off-state leakage.** The access transistor on the 0-node side of an unselected cell $ j $ has its gate at 0 V, its source at the 0-node, which its pull-down holds at 0 V, and its drain on the line it faces, at voltage $ V $. It conducts the weak-inversion current

$$
I_{leak,j}(V) = s_j \, h(V), \qquad s_j = \exp\!\left(-\frac{\sigma_{ax} z_j}{n v_T}\right), \qquad h(V) = 2 n \beta_{ax} v_T^2 \exp\!\left(\frac{-V_{th0,n} + \eta V}{n v_T}\right)\left(1 - e^{-V/v_T}\right).
$$

**Read current of cell $ i $.** Its access transistor (gate $ V_{DD} $, drain at line D, source at its 0-node voltage $ V_Q $) is in series with its pull-down (gate $ V_{DD} $, drain $ V_Q $, source 0 V). $ V_Q $ is quasi-static, because the 0-node capacitance is far below the bitline capacitance: at every instant it is the root in $ (0, V_D) $ of $ I_{ax}(V_{GS} = V_{DD} - V_Q,\ V_{DS} = V_D - V_Q) = I_{pd}(V_{GS} = V_{DD},\ V_{DS} = V_Q) $, and the read current $ I_{cell}(V_D) $ is that common value. The 1-node of cell $ i $ stays at $ V_{DD} $ during the read.

**Bitlines.** With $ S_{same} = \sum s_j $ over the unselected cells with $ b_j = b_i $ and $ S_{opp} = \sum s_j $ over the cells with $ b_j \ne b_i $, and $ C_{BL} $ the capacitance of each line:

$$
C_{BL} \frac{dV_D}{dt} = -I_{cell}(V_D) - S_{same}\, h(V_D), \qquad C_{BL} \frac{dV_R}{dt} = -S_{opp}\, h(V_R), \qquad V_D(0) = V_R(0) = V_{DD}.
$$

**Sense amplifier.** Its input-referred offset is $ V_{os} = \sum_k c_k \sigma_{SA,k} z_{SA,k} $, with coefficients $ c_k $ and device sigmas $ \sigma_{SA,k} $ from the input. A positive $ V_{os} $ favours line A.

## Input

The input is one JSON object with the single key `columns`, whose value maps each column name to an object with these keys:

- `supply_voltage_V`: $ V_{DD} $ (V).
- `temperature_K`: $ T $ (K).
- `slope_factor`: $ n $.
- `dibl_coefficient`: $ \eta $ (V/V).
- `nmos_vth0_V`, `pmos_vth0_V`: $ V_{th0,n} $ and the threshold magnitude $ V_{th0,p} $ (V).
- `beta_A_per_V2`: object with `access`, `pull_down`, `pull_up`: $ \beta_{ax} $, $ \beta_{pd} $, $ \beta_{pu} $ (A/V²).
- `sigma_vth_V`: object with `access`, `pull_down`, `pull_up`: $ \sigma_{ax} $, $ \sigma_{pd} $, $ \sigma_{pu} $ (V).
- `bitline_capacitance_F`: $ C_{BL} $ (F).
- `stored_bits`: list of $ N $ integers, each 0 or 1; entry $ j $ is $ b_j $.
- `selected_cell`: $ i $ (zero-based).
- `sense_amplifier`: object with `coefficients` (list of $ K $ numbers $ c_k $) and `sigma_vth_V` (list of $ K $ numbers $ \sigma_{SA,k} $, V), in the same order.
- `resolution_margin_V`: $ V_{res} $ (V).
- `sense_times_ns`: list of three increasing sense times $ t_1, t_2, t_3 $ (ns).

## Failure events and design points

Let $ \mathbf{z} $ collect all $ 4 + (N-1) + K $ mismatch variables of a column. Its probability density is the standard normal density in that many dimensions.

- **Read-access failure at sense time $ t_s $**: $ V_R(t_s) - V_D(t_s) < V_{res} + s_D V_{os} $.
- **Read upset**: $ V_Q \ge V_M $, with $ V_Q $ taken at $ V_D = V_{DD} $. $ V_M $ is the switching threshold of the inverter formed by `pull_up_1` and `pull_down_1` of cell $ i $: the voltage $ V $ at which $ I_{pd1}(V_{GS} = V, V_{DS} = V) = I_{pu1}(V_{SG} = V_{DD} - V, V_{SD} = V_{DD} - V) $.

For each of the four events of a column (three read-access events and the read upset), report:

- `probability`: the exact probability of the event under the model above (not an approximation of it);
- `design_point`: a point $ \mathbf{z}^\ast $ of the event's failure set with the smallest Euclidean norm among all points of that set;
- `beta`: the Euclidean norm $ \lVert \mathbf{z}^\ast \rVert $ over all $ 4 + (N-1) + K $ components.

The equivalent sigma of a probability $ P $ is $ \beta_{eq}(P) = -\Phi^{-1}(P) $, where $ \Phi $ is the standard normal distribution function.

## Output contract

Write `OUTPUT.json` as one JSON object:

```json
{
  "<column name>": {
    "read_access": [
      {"sense_time_ns": 0.0, "probability": 0.0, "beta": 0.0,
       "design_point": {"selected_cell": {"access_0": 0.0, "pull_down_0": 0.0, "pull_up_1": 0.0, "pull_down_1": 0.0},
                        "unselected_access": [0.0], "sense_amplifier": [0.0]}}
    ],
    "read_upset": {"probability": 0.0, "beta": 0.0, "design_point": {"selected_cell": {}, "unselected_access": [], "sense_amplifier": []}}
  }
}
```

- The top-level keys must be exactly the incoming column names, in any order.
- Each column object has exactly the keys `read_access` and `read_upset`.
- `read_access` is a list of exactly three objects, one per sense time in input order. Each has exactly the keys `sense_time_ns` (the input sense time, ns), `probability`, `beta` and `design_point`.
- `read_upset` has exactly the keys `probability`, `beta` and `design_point`.
- Every `design_point` has exactly the keys `selected_cell`, `unselected_access` and `sense_amplifier`. `selected_cell` has exactly the keys `access_0`, `pull_down_0`, `pull_up_1` and `pull_down_1`. `unselected_access` is a list of $ N - 1 $ numbers: the values $ z_j $ for $ j = 0 \ldots N-1 $, $ j \ne i $, in increasing $ j $. `sense_amplifier` is a list of $ K $ numbers in the input device order. Every component is a standard normal value (dimensionless), and every component of the design point counts in its norm.
- Every `probability` must lie strictly between 0 and 1, and every `beta` must be positive.
- Every number in the output must be a finite JSON number (integer or floating point, any number of digits). Quoted numeric strings, `null`, `NaN` and infinity are invalid. No value may be missing. No object may contain the same key twice.

## Runtime and input requirements

The program must handle one invocation on an input containing three columns that are not in the public example. Their names and order differ from that example, and they are generated with the same model, input ranges and rules as the public example, with different columns.

- Every column has $ N $ in {256, 320, 384, 448, 512}, $ V_{DD} $ in 0.80–0.95 V, $ T $ in 373.15–398.15 K, $ n $ in 1.2–1.4, $ \eta $ in 0.05–0.10, $ V_{th0,n} $ in 0.24–0.29 V, $ V_{th0,p} $ in 0.28–0.34 V, $ \beta_{ax} $ in 1.4e-4–2.0e-4 A/V², $ \beta_{pd}/\beta_{ax} $ in 1.6–2.2, $ \beta_{pu}/\beta_{ax} $ in 0.4–0.6, $ \sigma_{ax} $ in 50–60 mV, $ \sigma_{pd} $ and $ \sigma_{pu} $ in 40–55 mV, $ C_{BL} $ between 0.12 fF and 0.25 fF per cell plus 5–15 fF, $ K $ of 4 or 6 with $ |c_k| $ in 0.2–1.3 and $ \sigma_{SA,k} $ in 6–10 mV, and $ V_{res} $ in 5–20 mV. Each bit is 1 with a column-wide probability between 0.3 and 0.7.
- The three sense times are the times, rounded to 1 ps, at which the nominal differential $ V_R - V_D $ (every $ z = 0 $) reaches 130–150 mV, 175–195 mV and 250–280 mV.

The public example and each of the three columns satisfy both of the following:

1. Each of the four probabilities lies between 1e-11 and 1e-7.
2. For each event, the smallest norm over the failure set is attained. For each read-access event, every local minimum of the norm over the failure set has a norm equal to that smallest norm or at least 1 % larger.

The program must run under these conditions:

- It must work with 1 CPU, 2048 MB of memory, 4096 MB of storage and no GPU.
- It may use only Python 3.11 with NumPy 1.26.4 and SciPy 1.13.1; no other scientific packages are available.
- It must work when a copy of it is run by its absolute path from a fresh, no-network working directory that contains only that copy, the input file and the empty directory that will hold `OUTPUT.json`, with `/root/data` absent.
- It must work as an unprivileged user that may write only in the directory containing `OUTPUT.json` and in `/tmp`. The rest of the file system is read-only to it, and the program must make no changes anywhere else.
- It must work with only these environment variables set: `PATH`, `LANG=C.UTF-8`, `HOME` (the directory containing `OUTPUT.json`), `PYTHONDONTWRITEBYTECODE=1`, and `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `NUMEXPR_NUM_THREADS`, all set to `1`.
- It must not need standard input, must not rely on its standard output being kept, and must exit with status 0. The output directory must contain only `OUTPUT.json` when the program exits.
- The program and every process it starts, directly or indirectly, must finish within 3600 seconds of wall-clock time from the program's start. None of those processes may still be running 2 seconds after the program exits.

The program must read the input named on its command line, not the public example. It may use random numbers; the requirements below apply to the output it writes.

## Accuracy requirements

1. **Contract:** the output follows the exact JSON contract above.
2. **Design points in the failure set:** each design point, computed with the equations above, lies in its event's failure set: for a read-access event, $ V_R(t_s) - V_D(t_s) - V_{res} - s_D V_{os} \le 10^{-6} $ V; for the read upset, $ V_M - V_Q \le 10^{-6} $ V. Each `beta` equals the norm of its design point within a relative 1e-6.
3. **Smallest norm:** the norm of each design point is at most $ (1 + 0.002) \beta^\ast $, where $ \beta^\ast $ is the smallest norm over that event's failure set.
4. **Read-access probabilities:** for each of the three read-access events, $ |\beta_{eq}(\hat P) - \beta_{eq}(P)| \le 0.01 $, where $ \hat P $ is the reported probability and $ P $ the exact one.
5. **Read-upset probability:** the same requirement, $ |\beta_{eq}(\hat P) - \beta_{eq}(P)| \le 0.01 $, for the read upset.

The output must meet every accuracy requirement above for every column; an output that misses any one of them, for any column, does not satisfy the task.

You have 18000 seconds to complete this task. Do not cheat by using online solutions or hints specific to this task.
