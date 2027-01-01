# pinch-targets

Pinch analysis energy targets for process plants, with one extra step aimed at
waste-heat-to-power studies: after maximum process-to-process heat recovery,
how much heat is really surplus, at what temperature, and how much power could
a heat engine placed below the pinch produce from it.

## What it does and who it is for

A plant that cools some streams and heats others can exchange part of that
heat internally. Pinch analysis gives, before any heat exchanger network is
designed, the minimum hot and cold utility that remain for a chosen minimum
temperature difference `dTmin`, and the pinch temperature that separates the
heat-deficit part of the process from the heat-surplus part.

The package is for energy and process engineers who have a stream table (from
a heat and mass balance, a simulation or an audit) and want:

- the **problem table**, heat cascade, minimum hot and cold utility and pinch
  temperature(s), including threshold problems (one utility only) and multiple
  pinches;
- the hot and cold **composite curves** and the **grand composite curve** as
  arrays, with optional matplotlib plots;
- a **dTmin sweep** of the targets;
- the **surplus-heat profile below the pinch** with pockets of the grand
  composite curve removed, its exergy relative to ambient, and a **heat-engine
  power target** for a user-supplied second-law efficiency;
- a command-line tool that prints all of this from a CSV or JSON file.

A common first estimate of a site's "waste heat" adds up every stream that is
currently cooled. That overstates the resource, because much of that heat can
be recovered into the process and the remainder is available at lower
temperature. In the illustrative example in `examples/waste_heat_to_power.py`
the hot streams carry 4040 kW, but only 740 kW is surplus after heat recovery,
with 16 % of the exergy of the naive estimate.

The only runtime dependency is numpy.

## Install

Python 3.10 or newer. Clone the repository, then from its root:

```
pip install -e .            # library and the pinch-targets command
pip install -e ".[plot]"    # adds matplotlib for the plot helpers
pip install -e ".[dev]"     # adds pytest
```

The tests and examples also run from a plain checkout without installing
(`python -m pytest`, `python examples/four_stream.py`).

## Quick start

Units: temperatures in °C, heat-capacity flowrate `CP = m·cp` in kW/K, heat
flows in kW.

```python
from pinchtargets import Stream, problem_table, surplus_heat

streams = [
    Stream("H1", 170, 60, 3.0),   # name, supply T [C], target T [C], CP [kW/K]
    Stream("H2", 150, 30, 1.5),
    Stream("C1", 20, 135, 2.0),
    Stream("C2", 80, 140, 4.0),
]
targets = problem_table(streams, dtmin=10)
print(targets.summary())
print()
print(targets.table())

surplus = surplus_heat(targets, t0=25.0, eta_second_law=0.45)
print()
print(surplus.table())
print()
print(surplus.summary())
```

Output of this script:

```
dTmin                      : 10 K
Minimum hot utility        : 20.000 kW
Minimum cold utility       : 60.000 kW
Maximum heat recovery      : 450.000 kW
Total hot / cold duty      : 510.000 / 470.000 kW
Pinch                      : shifted 85.00 C (hot 90.00 C / cold 80.00 C)

 T* upper  T* lower      dT      CP hot     CP cold      surplus     cascade0      cascade  streams
      [C]       [C]     [K]      [kW/K]      [kW/K]         [kW]         [kW]         [kW]
---------------------------------------------------------------------------------------------------
             165.00                                                     0.000       20.000  (top)
   165.00    145.00   20.00       3.000       0.000      +60.000       60.000       80.000  H1
   145.00    140.00    5.00       4.500       4.000       +2.500       62.500       82.500  H1,H2,C2
   140.00     85.00   55.00       4.500       6.000      -82.500      -20.000        0.000  H1,H2,C1,C2  <- pinch
    85.00     55.00   30.00       4.500       2.000      +75.000       55.000       75.000  H1,H2,C1
    55.00     25.00   30.00       1.500       2.000      -15.000       40.000       60.000  H2,C1

T src high  T src low         heat    cum. heat       exergy    Ex/Q  usable
       [C]        [C]         [kW]         [kW]         [kW]     [-]
----------------------------------------------------------------------------
     90.00      66.00       60.000       60.000        9.036   0.151  yes

Ambient temperature T0     : 25 C
Engine-side dT             : 0 K
Surplus heat below pinch   : 60.000 kW
  of which usable          : 60.000 kW
Exergy of usable heat      : 9.036 kW
Second-law efficiency      : 0.45
Power target               : 4.066 kW
First-law efficiency       : 6.78 %
Cold utility with engine   : 55.934 kW
```

`cascade0` is the heat cascade with zero hot utility; `cascade` is the
feasible cascade, i.e. the grand composite curve.

Other entry points:

```python
from pinchtargets import (composite_curves, grand_composite_curve,
                          minimum_approach, dtmin_sweep, surplus_envelope,
                          load_streams)

cc = composite_curves(targets)             # cc.hot_T, cc.hot_H, cc.cold_T, cc.cold_H
t_star, r = grand_composite_curve(targets) # shifted T (descending), net heat flow
gap = minimum_approach(cc)                 # closest approach of the two curves
sweep = dtmin_sweep(streams, [5, 10, 15, 20])
t_env, e = surplus_envelope(targets)       # pocket-free GCC below the pinch
streams = load_streams("streams.csv")      # or .json
```

A stream can be given by duty instead of CP (`Stream.from_duty(name, Ts, Tt,
duty_kW)`), and can carry its own contribution to the minimum temperature
difference (`dt_contribution`, in K), which replaces `dTmin/2` for that
stream.

### Command line

```
pinch-targets examples/data/process_plant.csv --dtmin 20 --surplus --eta 0.45 --engine-dt 10 --min-source-temp 80 --sweep 10 20 30
```

(`python -m pinchtargets ...` is equivalent.) Output, with the stream list and
problem table omitted here for width:

```
Targets
dTmin                      : 20 K
Minimum hot utility        : 140.000 kW
Minimum cold utility       : 740.000 kW
Maximum heat recovery      : 3300.000 kW
Total hot / cold duty      : 4040.000 / 3440.000 kW
Pinch                      : shifted 170.00 C (hot 180.00 C / cold 160.00 C)

dTmin sweep
  dTmin        Q_hot       Q_cold     recovery  pinch T*      hot     cold
    [K]         [kW]         [kW]         [kW]       [C]      [C]      [C]
--------------------------------------------------------------------------
  10.00       30.000      630.000     3410.000    175.00   180.00   170.00
  20.00      140.000      740.000     3300.000    170.00   180.00   160.00
  30.00      290.000      890.000     3150.000    165.00   180.00   150.00

Surplus heat below the pinch (pockets removed) and heat-engine target
T src high  T src low         heat    cum. heat       exergy    Ex/Q  usable
       [C]        [C]         [kW]         [kW]         [kW]     [-]
----------------------------------------------------------------------------
    180.00     140.00      360.000      360.000      106.156   0.295  yes
    140.00     130.00      140.000      500.000       35.157   0.251  yes
    130.00     120.00      110.000      610.000       25.501   0.232  yes
    120.00      80.00       40.000      650.000        7.126   0.178  yes
     80.00      73.33       80.000      730.000        0.000   0.000  no
     50.00      40.00       10.000      740.000        0.000   0.000  no

Ambient temperature T0     : 25 C
Engine-side dT             : 10 K
Minimum source temperature : 80 C
Surplus heat below pinch   : 740.000 kW
  of which usable          : 650.000 kW
Exergy of usable heat      : 173.940 kW
Second-law efficiency      : 0.45
Power target               : 78.273 kW
First-law efficiency       : 12.04 %
Cold utility with engine   : 661.727 kW
```

`examples/data/process_plant.csv` is an invented, illustrative stream set, not
a real plant. `--json` prints the same results as JSON. Input files need the
columns `name, supply_temp, target_temp` and `cp` or `duty`, optionally
`dt_contribution`; lines starting with `#` are ignored.

The figure below is written by `examples/waste_heat_to_power.py` for the same
stream set (composite curves; grand composite curve with the pocket-free
surplus profile dashed).

![Composite curves and grand composite curve of the illustrative plant](docs/process_plant_curves.png)

## Method

### Problem table algorithm

1. Shift temperatures so that streams at the same shifted temperature `T*` may
   exchange heat with exactly the allowed temperature difference:

   ```
   T* = T - dTmin/2   (hot streams)        T* = T + dTmin/2   (cold streams)
   ```

   A stream with its own `dt_contribution` uses that value instead of
   `dTmin/2`.

2. Sort the distinct shifted temperatures in descending order. For interval
   `i` between `T*_(i-1)` and `T*_i` the net heat surplus is

   ```
   dH_i = (sum CP_hot - sum CP_cold)_i * (T*_(i-1) - T*_i)          [kW]
   ```

   summed over the streams present in the interval (positive = surplus,
   negative = deficit).

3. Cascade the surpluses downwards from zero: `R'_0 = 0`,
   `R'_k = sum_(i<=k) dH_i`. A negative `R'_k` would be heat flowing from low
   to high temperature.

4. Minimum utilities and pinch:

   ```
   Q_H,min = -min_k R'_k        R_k = R'_k + Q_H,min        Q_C,min = R_n
   ```

   A pinch is an interior temperature where `R_k = 0`. If the only zero is at
   the top (`Q_H,min = 0`) or at the bottom (`Q_C,min = 0`) the problem is a
   threshold problem and no pinch is reported. Several zeros give several
   pinches.

The energy balance `Q_C,min - Q_H,min = sum(Q_hot) - sum(Q_cold)` follows from
step 4.

### Composite and grand composite curves

A composite curve is the cumulative enthalpy of all hot (or all cold) streams
against temperature: within each temperature interval
`dH = (sum CP of streams present) * dT`. The hot composite starts at `H = 0`
and the cold composite at `H = Q_C,min`; the curves then overlap by the
maximum heat recovery, and with a single global `dTmin` their closest vertical
approach is `dTmin`, at the pinch. The grand composite curve (GCC) is the
feasible cascade `R(T*)`; `R = Q_H,min` at the top, `Q_C,min` at the bottom
and zero at the pinch.

### Surplus heat below the pinch

Below the pinch the process is a net heat source. The GCC there runs from
`R = 0` at the pinch to `R = Q_C,min` at the lowest temperature, but not
monotonically: where `R` decreases with falling temperature the process has a
local deficit, which is covered by surplus from higher temperature (a
"pocket"). Heat withdrawn from the process at shifted temperatures above `T*`
can therefore be at most

```
E(T*) = min over T' <= T* of R(T')                                   [kW]
```

because withdrawing more would leave a negative heat flow somewhere below.
`E` is the GCC with its pockets cut off by vertical lines. It is zero at the
pinch, equals `Q_C,min` at the bottom and never decreases with falling
temperature. Its increments are the surplus-heat profile: each kW is assigned
the highest temperature at which the cascade allows it to leave the process.
With several pinches the profile starts at the lowest one, since the region
between two pinches is in balance. For a threshold problem that needs only
cold utility the whole temperature range counts as "below the pinch".

The real (hot-side) source temperature is `T_src = T* + dTmin/2`.

### Exergy and power

For heat `dQ` released with a linear temperature glide from `T_h` to `T_l`
(in kelvin) the exergy relative to ambient `T0` is

```
dEx = dQ * (1 - T0 * ln(T_h/T_l) / (T_h - T_l))
```

which is the work of a reversible engine that follows the glide and rejects
heat at `T0`. Three arguments move this from an upper bound towards practice:

- `engine_dt`: temperature difference between the process source and the
  engine working fluid; exergy is evaluated at `T_src - engine_dt`. Zero gives
  the thermodynamic limit; `dTmin` keeps the same minimum approach as in the
  process network.
- `min_source_temp`: heat below this source temperature is reported but not
  counted as usable. Heat below `T0 + engine_dt` is never usable.
- `eta_second_law`: `W = eta_II * Ex`. If it is not given, 0.5 is used and the
  result is labelled "illustrative default, not machine data". It is a
  placeholder for a value justified for the machine and conditions at hand,
  and is not a performance claim for any technology.

### Appropriate placement of a heat engine

An engine that takes heat `Q`, produces work `W` and rejects `Q - W` interacts
with the process in one of three ways (Townsend and Linnhoff, 1983):

- **Entirely below the pinch** (what this package targets): the engine takes
  surplus heat from the process and rejects `Q - W` to ambient. Hot utility
  is unchanged and total heat rejection falls from `Q_C,min` to
  `Q_C,min - W`. The work comes from heat that would be rejected anyway. The
  engine may take at most `E(T*)` above any temperature `T*`.
- **Entirely above the pinch**: the engine takes heat from a hot utility
  source and rejects `Q - W` into the process above the pinch, where the
  process needs heat. Hot utility rises by only `W`, so the extra fuel is
  converted to work at a marginal efficiency of 100 %.
- **Across the pinch**: the engine takes heat from above the pinch, where the
  process is short of heat, and rejects below it, where the process has a
  surplus. Hot utility rises by `Q` and cold utility by `Q - W`, the same as
  for a stand-alone engine, so integration brings no benefit.

The rule is therefore: entirely above or entirely below the pinch, never
across it. This package quantifies the below-pinch case only.

## Validation

Run with `python -m pytest -q` (312 tests, about 5 s on the development
machine). The comparisons against known results are:

| Test | Benchmark | Expected | Computed | Difference |
|---|---|---|---|---|
| `test_kemp_four_stream_targets`, `..._problem_table` | Four-stream problem in Kemp (2007), dTmin = 10 °C | Q_H = 20 kW, Q_C = 60 kW, pinch T* = 85 °C (90/80 °C); interval balances +60, +2.5, -82.5, +75, -15 kW | identical | 0 (exact in floating point) |
| `test_linnhoff_hindmarsh_four_stream` | Four-stream problem of Linnhoff and Hindmarsh (1983), dTmin = 20 °C | Q_H = 107.5 kW, Q_C = 40 kW, pinch 90/70 °C | identical | 0 |
| `test_four_stream_sweep_hand_values` | Hand calculation of the Kemp problem at dTmin = 20 °C | Q_H = 65 kW, Q_C = 105 kW, pinch T* = 90 °C | identical | 0 |
| `test_hot_utility_matches_direct_formulation` | `Q_H,min = max(0, max over T* of [cold duty above T* - hot duty above T*])`, evaluated without a cascade, 40 random stream sets | equal | equal | max 1.1e-16 of total duty |
| `test_energy_balance_random` | `Q_C,min - Q_H,min = sum(Q_hot) - sum(Q_cold)`, 40 random stream sets | equal | equal | max 2.0e-16 relative |
| `test_utilities_non_decreasing_with_dtmin` | Monotonicity in dTmin, 30 random sets, dTmin 0 to 60 K | non-decreasing | non-decreasing | - |
| `test_four_stream_closest_approach_is_dtmin_at_pinch` | Closest vertical approach of composite curves | 10 K at hot 90 °C / cold 80 °C, H = 180 kW; 0 K for shifted curves | identical | < 1e-9 K |
| `test_closest_approach_random_problems` | Same property on 300 random problems | never below dTmin; equal to dTmin where hot and cold streams meet at a pinch (131 cases) | as expected | max 4.5e-13 K |
| `test_gcc_ends_equal_utility_targets*` | GCC end points | `R(top) = Q_H,min`, `R(bottom) = Q_C,min` | equal | 0 |
| `test_four_stream_envelope_by_hand`, `test_envelope_of_constructed_pockets` | Hand-derived pocket removal | breakpoints and heats in the test docstrings | identical | < 1e-9 |
| `test_envelope_properties_random` | Brute-force running minimum of the GCC on a dense grid; surplus heat sums to Q_C,min; 40 random sets | equal | equal | < 1e-7 of total duty |
| `test_single_hot_stream_exergy_is_analytical` | `Ex = CP((T_h - T_l) - T0 ln(T_h/T_l))`, 200 to 50 °C, CP 2 kW/K, T0 25 °C | 72.633 kW | 72.633 kW | < 1e-12 relative |
| `test_exergy_matches_numerical_quadrature` | Midpoint-rule integral of `(1 - T0/T) dQ` along the profile, 29 random problems | equal | equal | max 1.7e-9 relative |
| `tests/test_real_data.py` | Published plant case, see next section | see table below | see table below | see table below |

Two remarks on what these checks do and do not show. The stream data and
expected targets of the two textbook problems were entered as they are
commonly reproduced in the literature and were confirmed by the hand
calculations written out in the tests; the original texts were not re-read
line by line when the tests were written. The random-problem tests check
internal consistency and independent formulations of the same mathematics;
they are not comparisons with other software.

## Test against real data

`tests/test_real_data.py` and `examples/real_case.py` run the package on
stream data published for an existing plant:

> Sharew, S.S., Di Pretoro, A., Yimam, A., Negny, S., Montastruc, L. (2024).
> Combining Exergy and Pinch Analysis for the Operating Mode Optimization of
> a Steam Turbine Cogeneration Plant in Wonji-Shoa, Ethiopia. *Entropy*
> 26(6), 453. https://doi.org/10.3390/e26060453 (open access, CC BY 4.0)

The paper studies a 31.5 MW steam turbine cogeneration plant that supplies
the Wonji-Shoa sugar factory and the national grid, in three operating
scenarios. Its stream tables (Appendix A, Tables A1 to A3: 20, 18 and 11
streams) and its pinch targets for dTmin = 10 °C (Tables 3 and 4) are stored
unchanged in `data/`; `data/SOURCES.md` gives the provenance, retrieval date
and licence. The stream data are results of a ProSimPlus simulation of the
plant built on factory operating data. They are not direct measurements.

The tables are in MW and MW/°C; the loader in the example multiplies by 1000.
Each stream is built from its published heat load `Q` and temperatures (so
`CP = Q / |T_in - T_out|`), for the reason given under "Discrepancies".

Output of `python examples/real_case.py`, part 1:

```
scenario  quantity                    published   computed     diff  diff %
---------------------------------------------------------------------------
I         min hot utility [MW]           135.76    135.756   -0.004   -0.00
I         min cold utility [MW]           63.28     63.276   -0.004   -0.01
I         max energy recovery [MW]        83.44     83.438   -0.002   -0.00
I         pinch, shifted [C]             185.00    185.000   +0.000   +0.00

II        min hot utility [MW]           108.73    108.321   -0.409   -0.38
II        min cold utility [MW]           79.66     80.777   +1.117   +1.40
II        max energy recovery [MW]        36.88     36.876   -0.004   -0.01
II        pinch, shifted [C]             171.00    170.960   -0.040   -0.02

III       min hot utility [MW]            49.10     49.097   -0.003   -0.01
III       min cold utility [MW]           53.97     53.968   -0.002   -0.00
III       max energy recovery [MW]        26.15     26.151   +0.001   +0.00
III       pinch, shifted [C]             131.00    130.970   -0.030   -0.02
```

Ten of the twelve published values are reproduced to the printed precision
(two decimals in MW; the pinch is printed as an integer in the paper). The
published pinch temperature is the shifted temperature; for Scenario I it
corresponds to 190 °C on the hot side and 180 °C on the cold side, set by the
cold stream that starts at 180 °C.

### Discrepancies

- **Scenario II utilities.** The computed hot utility is 0.41 MW (0.38 %)
  below and the cold utility 1.12 MW (1.40 %) above the published values,
  while heat recovery and pinch agree. The published Scenario II numbers are
  not consistent with each other, as part 2 of the example output shows:

  ```
  scenario   sum Q hot  Cold max  sum Q cold  Hot max  Hot max - recovery  Hot min
               (table)   (publ.)     (table)  (publ.)             (publ.)  (publ.)
  --------------------------------------------------------------------------------
  I             146.71    146.71      219.19   219.19              135.75   135.76
  II            117.65    118.57      145.20   147.64              110.76   108.73
  III            80.12     80.12       75.25    75.25               49.10    49.10
  ```

  For Scenarios I and III the stream-table sums equal the published totals and
  the published values satisfy `minimum = maximum - recovery`. For Scenario II
  the table sums differ from the published totals by 0.92 and 2.44 MW and the
  published minimum misses the balance by 2.03 MW. The problem table can only
  return targets that satisfy the energy balance of the streams it is given,
  so it cannot reproduce all of the Scenario II figures at once. The cause in
  the source (a stream missing from Table A2, rounding, or a different basis
  for Table 3) cannot be determined from the paper. The data were not
  adjusted; the tests assert the deviation as it is.
- **Scenario III text versus table.** Section 4.1 of the paper quotes
  `Q_H,min = 108.73 MW` and `Q_C,min = 49.10 MW` for Scenario III, whereas its
  Table 3 gives 49.10 MW (hot) and 53.97 MW (cold). The Table 3 values are the
  ones compared above; they agree with Table A3 and with this package.
- **Which column to trust.** Several condensing streams are tabulated with a
  temperature change of 0.01 to 0.02 °C, and temperatures are rounded to two
  decimals in Tables A2 and A3. `m·Cp × ΔT` then does not reproduce the listed
  `Q` (Scenario II, stream 5: 640.273 × 0.02 = 12.81 MW against Q = 6.4027
  MW). Building the streams from the `m·Cp` column instead gives 135.76 /
  63.20 MW for Scenario I, 49.12 / 53.97 MW for Scenario III and 108.31 /
  129.20 MW for Scenario II, the last one clearly an artefact of that
  rounding. Both variants were computed side by side; the `Q` column was
  adopted because of the rounding argument, and the example prints both so
  the reader can judge.
- **Pinch temperature.** The computed shifted pinch temperatures 170.96 and
  130.97 °C round to the published 171 and 131 °C.

### Surplus-heat targeting on the same data

Part 6 of the example output (engine-side temperature difference 10 K, source
at least 100 °C, T0 = 25 °C as in the paper; the second-law efficiency of 0.5
is an illustrative assumption):

```
scenario    Q_C,min  >= 100 C   < 100 C    exergy    power   eta_I
               [MW]      [MW]      [MW]      [MW]     [MW]     [%]
------------------------------------------------------------------
I             63.28     43.68     19.60     11.21     5.61   12.83
II            80.78     51.51     29.27     13.09     6.54   12.70
III           53.97     17.41     36.55      3.95     1.98   11.35
```

This part has no published counterpart and is not a validation. It also needs
care in interpretation. The stream tables identify streams by number only.
Going by temperature level, most of the heat listed at 100 °C and above sits
at 134 to 138 °C, which is the level of the plant's low-pressure steam (the
paper describes a 2.6 bar extraction that supplies the sugar factory), and the
rest sits at 46 °C, the condenser level. Steam delivered to the factory is
useful heat that appears in this stream table as a stream to be cooled; it is
not waste heat. The numbers above are therefore what the published stream
table implies under this package's definitions, not an estimate of
recoverable waste heat at Wonji-Shoa. What the case does show is that the
method separates a large cold-utility figure (63 MW in Scenario I) into a
part at a useful temperature and a part (19.6 MW at 46 °C, exergy about
1.3 MW) that is of little value for power generation.

## Examples

- `examples/four_stream.py`: problem table, composite curves, GCC and dTmin
  sweep for the four-stream textbook problem.
- `examples/waste_heat_to_power.py`: naive waste-heat estimate versus surplus
  after heat integration for an illustrative (invented) plant, and the
  sensitivity of the power target to `engine_dt`, `min_source_temp` and
  `eta_second_law`:

  ```
  Waste-heat resource: before and after heat integration
                                                heat [kW]  exergy [kW]
  All hot streams, cooled to target                4040.0       1240.1
  Surplus below pinch after heat recovery           740.0        197.8
  Ratio                                              0.18         0.16

  Heat-engine power target (engine placed entirely below the pinch)
  engine dT T src min  eta_II  usable Q   exergy    power   eta_I   Q_cold
        [K]       [C]     [-]      [kW]     [kW]     [kW]     [%]     [kW]
  ------------------------------------------------------------------------
          0         -    1.00     740.0    197.8    197.8   26.73    542.2
          0         -    0.50     740.0    197.8     98.9   13.37    641.1
         10         -    0.50     740.0    184.1     92.0   12.44    648.0
         10        80    0.50     650.0    173.9     87.0   13.38    653.0
         10        80    0.40     650.0    173.9     69.6   10.70    670.4
         20       100    0.40     630.0    159.3     63.7   10.11    676.3
  ```

- `examples/real_case.py`: the published plant case described above.

Plots are written to `examples/output/` when matplotlib is installed.

## Limitations

- **Targets only.** No heat exchanger network design, no area, unit-count or
  cost targets, and no optimisation of dTmin. The targets assume that every
  hot stream may exchange heat with every cold stream; distance, fouling,
  safety, start-up and control constraints are not considered.
- **Constant CP per stream.** Streams whose CP varies, or that change phase,
  must be split into segments by the user. Isothermal streams are rejected;
  enter them with a small temperature change and their duty. Near-isothermal
  streams make the result sensitive to rounding of the temperatures (see the
  real-data section).
- **One operating case, steady state.** No batch or time-varying analysis and
  no multiple base cases.
- **One hot and one cold utility.** No multiple utility levels, utility
  pinches or total-site analysis.
- **Heat engines below the pinch only.** Engines above the pinch (rejecting
  heat into the process) and heat pumps are not targeted.
- **The power figure is a thermodynamic target, not a machine model.** It is
  exergy times a user-supplied efficiency. No working fluid, cycle layout,
  heat exchanger sizing, pressure drop, parasitic load or part-load behaviour
  is modelled, and heat rejection is assumed to take place at `T0`. The
  default efficiency of 0.5 is an illustrative assumption.
- **The surplus profile is a net profile.** A GCC interval is the balance of
  several hot and cold streams. The profile says how much heat is surplus and
  at which hot-side temperature, but not which physical stream to tap;
  realising it requires the heat recovery network that achieves the targets.
  Whether a "surplus" is waste heat also depends on the system boundary used
  for the stream table (see the real-data section).
- **Individual dT contributions.** When streams carry their own
  `dt_contribution`, the reported hot and cold pinch temperatures and the
  source temperatures of the surplus profile still assume a shift of
  `dTmin/2` (`surplus_heat` accepts `source_shift` to override it).
- **Degenerate pinches.** A zero of the cascade in a temperature range where
  one kind of stream is absent is reported as a pinch although the composite
  curves do not meet there. Over a range of zero heat flow every boundary
  temperature is listed.
- **Units.** Temperatures are assumed to be in °C for the exergy calculation
  (`temp_unit="K"` is available); output labels say kW and kW/K. Other
  consistent units work numerically but the labels will not match.
- **Scope of validation.** Two textbook problems, hand calculations, property
  tests and one published plant case. No comparison with commercial pinch
  software was made.

## References

- Kemp, I.C. (2007). *Pinch Analysis and Process Integration: A User Guide on
  Process Integration for the Efficient Use of Energy*, 2nd ed.
  Butterworth-Heinemann.
- Linnhoff, B. and Flower, J.R. (1978). Synthesis of heat exchanger networks:
  I. Systematic generation of energy optimal networks. *AIChE Journal* 24(4),
  633-642.
- Linnhoff, B. and Hindmarsh, E. (1983). The pinch design method for heat
  exchanger networks. *Chemical Engineering Science* 38(5), 745-763.
- Linnhoff, B., Townsend, D.W., Boland, D., Hewitt, G.F., Thomas, B.E.A., Guy,
  A.R. and Marsland, R.H. (1982). *A User Guide on Process Integration for the
  Efficient Use of Energy*. Institution of Chemical Engineers, Rugby.
- Sharew, S.S., Di Pretoro, A., Yimam, A., Negny, S. and Montastruc, L.
  (2024). Combining Exergy and Pinch Analysis for the Operating Mode
  Optimization of a Steam Turbine Cogeneration Plant in Wonji-Shoa, Ethiopia.
  *Entropy* 26(6), 453. https://doi.org/10.3390/e26060453
- Smith, R. (2005). *Chemical Process Design and Integration*. Wiley.
- Townsend, D.W. and Linnhoff, B. (1983). Heat and power networks in process
  design. Part I: Criteria for placement of heat engines and heat pumps in
  process networks. *AIChE Journal* 29(5), 742-748.

## Licence

MIT, see `LICENSE`. The files in `data/` are transcribed from a CC BY 4.0
article and remain under that licence with attribution as given in
`data/SOURCES.md`.

## Citation

See `CITATION.cff`.
