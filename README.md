# PFAS treatment selector

[![tests](../../actions/workflows/tests.yml/badge.svg)](../../actions/workflows/tests.yml)

A screening tool for drinking water systems that are over the federal PFAS
limits. Given what is in the water, how much water there is, and which rule
applies, it compares the three technologies EPA designates as best available
(granular activated carbon, PFAS-selective ion exchange, and reverse osmosis)
and says which deserve a pilot test, what each would roughly cost, and what
could invalidate the estimate.

It is built on EPA's own published models rather than new assumptions:

- the **bed-life regressions** EPA fitted for carbon and resin
  (EPA 815-R-24-012, Tables 2-6 and 3-5), and
- all **2,592 cost equations** EPA published for the three technologies
  (same report, Appendix A), extracted into
  [one CSV](src/pfasselect/data/epa_wbs_cost_equations.csv).

EPA released these as tables in a PDF. This project makes them something a
small utility or its engineer can run from a command line.

## Example

```bash
pip install -e .
pfasselect evaluate --name "Example well field" \
    --pfas PFOA=12 PFOS=22 PFHxS=6 PFBS=8 \
    --design-flow 1.0 --average-flow 0.4 --source GW \
    --toc 1.0 --sulfate 20 --nitrate 1 --population 3000
```

```text
Example well field: exceeds PFOA, PFOS. IX has the lowest screening cost
($217,444 per year, $1.49 per 1,000 gallons).
Hazard Index: 0.60
  remove 73% of PFOA
  remove 85% of PFOS

IX  <- preferred
  bed life 240,000 BV (controlled by PFOA), changeout about every 45 months
  capital $1,873,919   O&M $72,023/yr   total $217,444/yr ($202,742 to $284,135)
  $1.49 per 1,000 gallons   $183 per household per year

GAC
  bed life 70,000 BV (controlled by PFOS), changeout about every 40 months
  capital $2,752,315   O&M $102,179/yr   total $317,363/yr ($276,078 to $398,015)
  $2.17 per 1,000 gallons   $268 per household per year

RO
  capital $3,182,267   O&M $198,752/yr   total $484,143/yr ($430,325 to $516,185)
  $3.32 per 1,000 gallons   $408 per household per year
  - Sized to treat 90% of flow and blend, since only 85% removal is needed.
  - Cost assumes concentrate is discharged to a non-potable water body through
    10,000 ft of pipe. This system is inland: concentrate disposal is unresolved
    and may cost far more.
  - About 15 to 30 percent of the feed becomes concentrate carrying the removed PFAS.
  - EPA does not list RO as an affordable small system compliance technology
    below 3,301 people.
```

The same evaluation is available from Python (`pfasselect.selector.evaluate`)
and as JSON (`--json`).

## Two regulatory scenarios

The federal rule is in motion, so both versions are built in and every
analysis can be run under either:

| Scenario | Limits |
|---|---|
| `npdwr_2024` | Final rule of April 2024: PFOA 4.0, PFOS 4.0, PFHxS 10, PFNA 10, HFPO-DA 10 ng/L, plus a Hazard Index of 1 for mixtures of PFHxS, PFNA, HFPO-DA and PFBS |
| `proposed_2026` | EPA's May 2026 proposal: keep PFOA and PFOS, rescind the rest |

Averages are compared with the limits using EPA's significant-figure
convention (over at 4.05 ng/L for PFOA and PFOS, 15 ng/L for the others, 1.5
for the Hazard Index). `pfasselect national --strict`, or `rounding=False` in the screening functions, counts anything above
the printed limit instead.

## Checked against EPA's own numbers

**Cost curves.** EPA's small-system affordability analysis (EPA 815-R-24-011,
Table 18) reports the annual cost per household of each technology for three
system sizes. Recomputing that table from the extracted equations:

| Technology | System size | This code ($/household/yr) | EPA Table 18 |
|---|---|---|---|
| GAC | 25–500 | 612 to 1,251 | 607 to 1,241 |
| GAC | 501–3,300 | 202 to 484 | 203 to 484 |
| GAC | 3,301–10,000 | 178 to 417 | 178 to 417 |
| IX | 25–500 | 567 to 999 | 563 to 990 |
| IX | 501–3,300 | 171 to 351 | 171 to 351 |
| IX | 3,301–10,000 | 145 to 284 | 145 to 284 |
| RO | 25–500 | 4,376 to 5,276 | 4,332 to 5,224 |
| RO | 501–3,300 | 720 to 1,323 | 721 to 1,324 |
| RO | 3,301–10,000 | 389 to 544 | 388 to 544 |

Every value is within 1.0 percent. One caveat: the GAC rows match at bed
lives of 70,000 and 15,000 bed volumes. Applying EPA's bed-life regression to
the same case as I read it gives 75,000 and 25,000, which puts the upper GAC
bound 5.9 percent below EPA's. EPA does not state the bed lives behind the
table, so the difference is reported here rather than explained.

**National occurrence.** EPA's July 2026 summary of its UCMR 5 monitoring data
(Table 4) counts the water systems whose averages exceed each limit.
Recomputing from the raw results file (1.9 million PFAS results):

| | This code | EPA Table 4 |
|---|---|---|
| Systems with a full set of results | 10,240 | 10,129 |
| Systems over any limit | 1,162 | 1,136 |
| over for PFOS | 900 | 875 |
| over for PFOA | 798 | 779 |
| over for PFHxS | 66 | 66 |
| over for PFNA | 9 | 9 |
| over for HFPO-DA | 8 | 8 |
| over for the Hazard Index | 80 | 80 |

Four rows match exactly and the rest are within 3 percent. The remaining gap
is probably a difference in which sample sets are treated as complete.

## What the national data show

Run with `pfasselect national` or `python experiments/run_all.py national`.

- **The 2026 proposal barely changes who needs treatment.** 1,162 systems are
  over a limit under the 2024 rule and 1,153 under the proposal: nine systems
  fewer, under 1 percent. Systems over the PFHxS, PFNA, HFPO-DA or Hazard
  Index limits are almost always over for PFOA or PFOS as well.
- **Most exceedances are modest.** Across 2,044 entry points over a limit, the
  median removal needed to reach 80 percent of the limit is 58 percent. Only 3
  percent need more than 90 percent removal; 36 percent need less than half.
- **Organic carbon decides carbon's fate.** EPA's regression puts the median
  GAC bed life at about 102,000 bed volumes when TOC is 0.5 mg/L and 45,000
  when it is 2.0 mg/L.

![National screening](docs/figures/national_screening.png)

## Where the cost curves and practice disagree

For a groundwater profile near the national median (PFOA 9, PFOS 12, PFHxS 6 and PFBS 5 ng/L, under the 2026 proposal),
ion exchange screens cheapest at every one of 60 combinations of flow (0.05
to 50 MGD) and TOC (0.5 to 3.0 mg/L). Carbon typically costs about 1.4 times
as much, narrowing to a near tie at the largest plants, and reverse osmosis
about 2.3 times as much. At TOC 3.0 mg/L the regression predicts carbon is
exhausted too quickly to be practical.

![Cost curves](docs/figures/cost_curves.png)

Utilities have not chosen that way. Among facilities that told EPA in UCMR 5
that they already treat for PFAS, 338 reported the code `GAC`, 138 `IEX` and
17 `NRO` (read here as carbon, ion exchange and nanofiltration or reverse
osmosis; the code definitions should be confirmed against EPA's data
dictionary). Carbon is installed about two and a half times as often as the
technology the cost curves favour.

The likely reasons are the ones the cost model leaves out, and the selector
prints them as caveats rather than hiding them:

- EPA could not include sulfate and nitrate in the resin regression, although
  both compete with PFAS for resin. Resin life is optimistic wherever they
  are high.
- Carbon can be reactivated; resin is used once and incinerated.
- Carbon also removes taste, odour and disinfection by-product precursors.
- Operators have decades of experience with carbon.

A screening tool that ranked on cost alone would steer small systems wrong.
This one ranks on cost, treats options within 15 percent of each other as a
tie, and attaches every caveat that applies to the profile.

## Limitations

- **Screening only.** EPA states that its regressions "should not be used in
  lieu of site-specific engineering analyses or pilot studies". Neither
  should this.
- **The regressions are linear fits to pooled data** (adjusted R² 0.62 for
  carbon, 0.71 for resin), valid to TOC 3.2 mg/L and total PFAS 7,044 ng/L.
  Outside that range the tool extrapolates and says so.
- **PFNA has no EPA relationship.** PFOA's is used as a stand-in. **HFPO-DA
  has none for resin** and is reported as not assessable.
- **Costs are national averages in 2022 dollars.** Land, buildings beyond
  EPA's assumptions, local labour and residuals disposal vary.
- **Reverse osmosis cost assumes a coastal outfall** for the concentrate.
  Inland disposal is not costed.
- **UCMR 5 has no flows or water chemistry,** so the national analysis stops
  at what treatment must achieve and does not cost each system.
- **Not a compliance determination.** Compliance follows the monitoring and
  averaging procedures in 40 CFR part 141 subpart Z.

## Reproduce

```bash
pip install -e ".[dev]"
pytest                              # 28 tests, offline
python experiments/run_all.py       # all studies; downloads UCMR 5 (14 MB) once
```

To rebuild the cost-equation CSV from EPA's PDF:

```bash
pip install pymupdf
python tools/extract_epa_cost_equations.py 2024-pfas-tech-cost_final-508.pdf
```

## Sources

- U.S. EPA (2024). *Technologies and Costs for Removing Per- and
  Polyfluoroalkyl Substances (PFAS) from Drinking Water.* EPA 815-R-24-012.
- U.S. EPA (2024). *Best Available Technologies and Small System Compliance
  Technologies for PFAS in Drinking Water.* EPA 815-R-24-011.
- U.S. EPA. *UCMR 5 Occurrence Data* and *UCMR 5 Data Summary, July 2026.*
  <https://www.epa.gov/dwucmr/occurrence-data-unregulated-contaminant-monitoring-rule>
- PFAS National Primary Drinking Water Regulation, 89 FR 32532 (April 26, 2024).

EPA publications are U.S. Government works in the public domain. This project
is not affiliated with or endorsed by EPA.

## Background

The selection framework extends the treatment comparison in:

> Rahaman, T., Hossain, M.I., & Sathi, M.A. (2024). Advanced Filtration
> Techniques in Environmental Engineering. *American Journal of Science and
> Learning for Development*, 3(2), 22–32.

## More

- [Methods note](docs/METHODS.md)
- [Runnable example](examples/quickstart.py)
- [Changelog](CHANGELOG.md)

## License

MIT. See [LICENSE](LICENSE).
