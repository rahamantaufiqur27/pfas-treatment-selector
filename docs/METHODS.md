# Methods

What the code under `src/pfasselect` computes, in the order the selector runs it. Results are in
the README and are not repeated here. Units throughout: concentrations in ng/L, flows in million
gallons per day (MGD), total organic carbon (TOC) in mg/L, costs in 2022 dollars.

## 1. Compliance screening (`regs.py`)

`regs.screen(pfas, regulation, design_fraction=0.8, rounding=True)` compares a profile with one
of the two scenarios in `regs.SCENARIOS`. `npdwr_2024` sets `mcl` to PFOA 4.0, PFOS 4.0, PFHxS 10,
PFNA 10 and HFPO-DA 10 and applies the Hazard Index. `proposed_2026` sets PFOA 4.0 and PFOS 4.0
only, with no Hazard Index.

1. Ratio: `r_c = C_c / MCL_c` for each regulated compound `c` with a non-zero concentration `C_c`.
2. Exceedance: with `rounding=True`, `C_c >= ROUNDED_THRESHOLD[c]` (4.05 for PFOA and PFOS, 15 for
   PFHxS, PFNA and HFPO-DA). With `rounding=False`, `C_c > MCL_c`.
3. Required removal: `R_c = 1 - f / r_c`, where `f` is `design_fraction`. Finished water then
   sits at `f` times the limit.
4. Hazard Index (`regs.hazard_index`): `HI = sum(C_c / HBWC_c)` over PFHxS, PFNA, HFPO-DA and
   PFBS, with `HBWC` of 10, 10, 10 and 2,000 ng/L. It is `None` unless at least two components
   are present. It is over at `HI >= ROUNDED_HAZARD_INDEX` (1.5) with rounding and at `HI > L`
   without, where `L` is `hazard_index_limit` (1.0). When it is over, every component present
   gets `R_c = max(R_c, 1 - f * L / HI)`: the same fractional cut of each component brings the
   index to `f * L`.

## 2. Media bed life (`bedlife.py`)

    GAC:  BV = -37,932 * TOC - 36,309  * R + B_c     (gac_bed_volumes)
    IX:   BV = -6.04   * P   - 198,242 * R + B_c     (ix_bed_volumes)

`BV` is bed volumes treated before compound `c` breaks through, `P` is the summed influent PFAS
concentration, `R` is the target removal as a fraction and `B_c` is the compound intercept
(`GAC_INTERCEPT`, `IX_INTERCEPT`). PFNA has no intercept and uses PFOA's (`STAND_IN`).

| Compound | `B_c` GAC | `B_c` IX |
|---|---|---|
| HFPO-DA | 113,034 | none |
| PFHxA | 113,967 | 212,867 |
| PFBS | 129,357 | 439,515 |
| PFHpA | 129,357 | 319,511 |
| PFHxS | 129,357 | 439,515 |
| PFOA | 139,862 | 390,787 |
| PFOS | 143,731 | 439,515 |

`bedlife.gac` and `bedlife.ix` evaluate each compound in `required_removal` at its own `R`. The
smallest `BV` governs and its compound is reported as `controlling`. `_summarize` then rounds the
governing value down to the increments for which cost curves exist: steps of 5,000 from 5,000 to
75,000 for GAC (`GAC_STEP`, `GAC_MIN`, `GAC_MAX`) and steps of 20,000 from 20,000 to 260,000 for
IX (`IX_STEP`, `IX_MIN`, `IX_MAX`). Below the shortest increment the option has no costing bed
volume and is treated as not practical. Above the longest it is costed at the longest. If any
compound lacks a relationship, the medium is not assessable.

`changeout_interval_days`: `days = BV * EBCT / 1440 / u`, where `EBCT` is the empty bed contact
time in minutes (`GAC_EBCT_MIN` 10, `IX_EBCT_MIN` 3.3) and `u` is average flow divided by design
flow. The selector passes the rounded bed volumes and divides the result by 30.4 to give months.

## 3. Cost (`cost.py`)

Each row of `data/epa_wbs_cost_equations.csv` is one equation in flow `Q` (`cost.evaluate`):

    cost = C1 * Q^C2 + C3 * ln(Q) + C4 + C5 * exp(C6 * Q) + C7 * Q^3 + C8 * Q^2 + C9 * Q + C10

Capital equations take design flow and O&M equations take average flow. `cost.estimate` selects
one capital and one O&M row by technology, source water (`GW` or `SW`), cost level (`Low`, `Mid`,
`High`) and size category; GAC and IX also by bed volumes and spent media (`non-haz` or `haz`),
and GAC by design (`Pressure` by default). `size_category` returns Small below 1 MGD, Medium from
1 to below 10, and Large from 10 to below `MAX_DESIGN_FLOW_MGD` (162).

- Annualized capital: `capital * CRF`, with `CRF = i * (1 + i)^n / ((1 + i)^n - 1)`
  (`capital_recovery_factor`), `i` the discount rate (default 0.07) and `n` the
  `useful_life_years` of the capital equation. At `i = 0`, `CRF = 1 / n`.
- Total annual cost: annualized capital plus annual O&M.
- Cost per 1,000 gallons: total annual cost divided by `average flow * 1,000,000 * 365 / 1000`,
  the water delivered in a year.
- RO side stream: when `required_removal` is given, the treated fraction is
  `min(1, R / RO_CONTINUOUS_REMOVAL)`, with `RO_CONTINUOUS_REMOVAL` 0.95. Design and average flow
  are both multiplied by it before the equations are selected and evaluated. Cost per 1,000
  gallons still uses the full average flow.

## 4. Selection (`selector.py`)

`selector.evaluate(profile, regulation)` runs steps 1 to 3 for one `SystemProfile` and returns a
`Recommendation`. A profile with no exceedance returns no options.

- GAC is evaluated at the profile's TOC. If TOC is `None` it is costed at 2.0 mg/L and the bed
  life at 0.5 mg/L is given in a note.
- IX uses `P = profile.total_pfas`, the sum of every concentration supplied. RO is priced with
  `R` set to the largest required removal.
- Each feasible option is priced at the three cost levels (`_price`). The mid level gives the
  reported figures; the range is the lower and higher of the low-level and high-level totals.
- Households are `population / PERSONS_PER_HOUSEHOLD` (2.53). Cost per household is compared with
  `EXPENDITURE_MARGIN`: 1,022 dollars a year up to 500 people, 885 up to 3,300, 1,002 up to 10,000.
- Options are sorted with feasible ones first, then by mid total annual cost. `preferred` holds
  every feasible option within `TIE_BAND` (0.15) of the cheapest.
- Caveats are attached by fixed rules in `evaluate`: sulfate above 50 mg/L or nitrate above
  5 mg/L; sulfate and nitrate both missing; HFPO-DA, PFBS or PFHxA among the compounds needing
  removal; `inland` true; population of 3,300 or fewer (RO).

## 5. National occurrence (`ucmr.py`)

- `read_results` reads `UCMR5_All.txt`, drops lithium, counts a result as detected when its sign
  is `=`, sets non-detects to zero and multiplies values by 1,000 to give ng/L.
- `entry_point_averages` identifies an entry point by `PWSID`, `FacilityID` and `SamplePointID`.
  It averages within each sampling event, then across events. Compounds with no results at an
  entry point are filled with zero.
- `full_sets` keeps entry points with at least two sampling events for groundwater (`GW`) and
  four for every other water type.
- `screen_entry_points` applies the thresholds of step 1. The Hazard Index counts only where two
  or more components are above zero. `summarize` counts distinct `PWSID` values.
- `treatment_drivers` computes required removal and GAC and IX bed life for each entry point over
  a limit, with GAC at TOC 0.5 and 2.0 mg/L. It does not compute cost.

## 6. Assumptions

- The bed-life regressions are linear fits to pooled data, used for screening only. The fitted
  range ends at `GAC_TOC_MAX` (3.2 mg/L) and `IX_PFAS_MAX` (7,044 ng/L).
- The PFNA stand-in is expected to understate PFNA bed life.
- Costs are national averages. RO cost assumes concentrate discharge to a non-potable water body
  through 10,000 ft of pipe.
- `population` is the number of people served by the entry point evaluated.

## 7. Known failure modes

- The regressions can return zero or negative bed volumes at high TOC or high removal.
  `BedLife.bed_volumes` keeps the raw value; the option is marked not practical and is not priced.
  Inputs above the fitted range are extrapolated with a note, not rejected.
- HFPO-DA among the compounds needing removal makes IX not assessable.
- `ROUNDED_THRESHOLD` is a fixed table keyed by compound and is not derived from `mcl`. A custom
  `Regulation` with other compounds raises `KeyError` under `rounding=True`, and one with other
  limits is screened against the built-in thresholds.
- `selector.evaluate` always screens with the rounding convention. The strict reading is
  available from `regs.screen`, the `ucmr` functions and `pfasselect national --strict`.
- Each size category has its own equations, so an estimate can step at 1 and 10 MGD. For RO the
  category follows the side-stream flow, which can fall in a smaller category than the plant's
  design flow.
- `cost.estimate` raises `ValueError` for a design flow that is not positive or is 162 MGD or
  more, for average flow above design flow, and for GAC or IX without bed volumes. It raises
  `LookupError` for bed volumes that are not a published increment.
- Sulfate and nitrate change the notes only, not the IX bed life or cost.
- No affordability result is given above 10,000 people or without a population.
- `ucmr.download` needs network access and caches under a path relative to the working
  directory. UCMR 5 has no flows or water chemistry, so the national analysis stops before cost.
