"""Quickstart: screen one entry point, then compare GAC, IX and RO for it.

    python examples/quickstart.py

Runs offline from a fresh clone, using only the cost equations shipped with
the package. Every water system below is illustrative, not a real utility.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from pfasselect import bedlife, cost, regs, selector, ucmr  # noqa: E402


def main() -> None:
    # Illustrative inputs: a hypothetical groundwater entry point.
    # Concentrations in ng/L, flows in million gallons per day, chemistry in mg/L.
    pfas = {"PFOA": 12.0, "PFOS": 22.0, "PFHxS": 6.0, "PFBS": 8.0}
    profile = selector.SystemProfile(
        name="Example well field", pfas=pfas, design_flow_mgd=1.0, average_flow_mgd=0.4,
        source_water="GW", toc_mg_l=1.0, population=3000, sulfate_mg_l=20.0, nitrate_mg_l=1.0)

    print("1. Compliance screening under npdwr_2024")
    compliance = regs.screen(pfas, "npdwr_2024")
    removal = compliance.required_removal
    print(f"   over the limit for: {', '.join(compliance.exceedances)}")
    print(f"   Hazard Index: {compliance.hazard_index:.2f}")
    for compound in sorted(removal):
        print(f"   required removal of {compound}: {removal[compound]:.1%}")

    print("2. Media bed life from EPA's regressions")
    lives = {"GAC": (bedlife.gac(removal, profile.toc_mg_l), bedlife.GAC_EBCT_MIN),
             "IX": (bedlife.ix(removal, profile.total_pfas), bedlife.IX_EBCT_MIN)}
    for technology, (life, ebct) in lives.items():
        days = bedlife.changeout_interval_days(life.costing_bed_volumes, ebct,
                                               profile.utilization)
        print(f"   {technology}: predicted {life.bed_volumes:,.0f} BV, costed at "
              f"{life.costing_bed_volumes:,} BV, controlled by {life.controlling}, "
              f"changeout every {days:,.0f} days")

    print("3. One cost estimate from EPA's cost curves (IX, mid cost level)")
    print(f"   cost equations loaded: {len(cost.equations()):,}")
    estimate = cost.estimate("IX", source_water="GW", design_flow_mgd=1.0, average_flow_mgd=0.4,
                             bed_volumes=lives["IX"][0].costing_bed_volumes)
    print(f"   capital ${estimate.capital:,.0f}, O&M ${estimate.annual_om:,.0f}/yr, "
          f"total ${estimate.total_annual:,.0f}/yr, "
          f"${estimate.per_1000_gallons:.2f} per 1,000 gallons")

    print("4. Full comparison of GAC, IX and RO")
    recommendation = selector.evaluate(profile, "npdwr_2024")
    print(f"   {recommendation.summary}")
    for row in selector.to_rows(recommendation):
        flag = " (preferred)" if row["preferred"] else ""
        print(f"   {row['technology']}{flag}: ${row['total_annual']:,.0f}/yr, "
              f"${row['per_1000_gallons']:.2f} per 1,000 gallons, "
              f"${row['per_household']:,.0f} per household per year")
    for option in recommendation.options:
        for note in option.notes:
            print(f"   {option.technology} caveat: {note}")

    print("5. Screening a table of entry-point averages under both scenarios")
    # Illustrative averages in the layout ucmr.entry_point_averages returns:
    # A is over for PFOA, B only for PFHxS, C has too few sampling events.
    columns = ucmr.POINT + ["PWSName", "Size", "FacilityWaterType", "State", "samples",
                            "PFOA", "PFOS", "PFHxS"]
    points = pd.DataFrame([
        ["A", "1", "EP1", "System A", "L", "GW", "XX", 2, 5.0, 0.0, 0.0],
        ["B", "1", "EP1", "System B", "S", "GW", "XX", 2, 0.0, 0.0, 20.0],
        ["C", "1", "EP1", "System C", "L", "SW", "XX", 2, 0.0, 50.0, 0.0],
    ], columns=columns)
    complete = ucmr.full_sets(points)
    summary = ucmr.summarize(complete)
    print(f"   systems with a full set of results: {summary['systems']} of {len(points)}")
    for scenario in regs.SCENARIOS:
        print(f"   systems over a limit under {scenario}: {summary[scenario]['systems_over']}")
    drivers = ucmr.treatment_drivers(complete, "npdwr_2024")
    for _, row in drivers.iterrows():
        print(f"   system {row['PWSID']}: remove {row['max_removal']:.0%} of "
              f"{row['compounds_to_remove']}; GAC bed life at TOC 2.0 mg/L "
              f"{row['gac_bv_toc2']:,.0f} BV, IX {row['ix_bv']:,.0f} BV")


if __name__ == "__main__":
    main()
