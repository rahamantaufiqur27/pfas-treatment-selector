"""Command line interface.

    pfasselect evaluate --pfas PFOA=12 PFOS=22 PFHxS=6 --design-flow 1.0 \\
        --average-flow 0.4 --source GW --toc 1.0 --population 3000
    pfasselect national
"""

from __future__ import annotations

import argparse
import json

from . import regs, selector, ucmr


def _pairs(items: list[str]) -> dict[str, float]:
    out = {}
    for item in items:
        name, _, value = item.partition("=")
        if not value:
            raise SystemExit(f"expected COMPOUND=ng/L, got {item!r}")
        out[name] = float(value)
    return out


def _print(rec: selector.Recommendation) -> None:
    c = rec.compliance
    print(rec.summary)
    if c.hazard_index is not None:
        print(f"Hazard Index: {c.hazard_index:.2f}")
    for compound, removal in sorted(c.required_removal.items()):
        print(f"  remove {removal:.0%} of {compound}")
    for o in rec.options:
        print(f"\n{o.technology}" + ("  <- preferred" if o.technology in rec.preferred else ""))
        if not o.feasible:
            print("  not assessable or not practical")
        else:
            if o.bed_volumes:
                print(f"  bed life {o.bed_volumes:,} BV (controlled by {o.controlling_compound}), "
                      f"changeout about every {o.changeout_months:.0f} months")
            low, high = o.total_annual_range
            print(f"  capital ${o.capital:,.0f}   O&M ${o.annual_om:,.0f}/yr   "
                  f"total ${o.total_annual:,.0f}/yr (${low:,.0f} to ${high:,.0f})")
            line = f"  ${o.per_1000_gallons:.2f} per 1,000 gallons"
            if o.per_household is not None:
                line += f"   ${o.per_household:,.0f} per household per year"
            print(line)
        for note in o.notes:
            print(f"  - {note}")
    print("\nCosts are 2022 dollars from EPA's national cost curves. Screening only: "
          "confirm with pilot testing and a site-specific estimate.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="pfasselect", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    ev = sub.add_parser("evaluate", help="compare treatment options for one entry point")
    ev.add_argument("--name", default="Entry point")
    ev.add_argument("--pfas", nargs="+", required=True, metavar="COMPOUND=NG_PER_L")
    ev.add_argument("--design-flow", type=float, required=True, help="MGD")
    ev.add_argument("--average-flow", type=float, required=True, help="MGD")
    ev.add_argument("--source", choices=["GW", "SW"], default="GW")
    ev.add_argument("--toc", type=float, help="total organic carbon, mg/L")
    ev.add_argument("--sulfate", type=float, help="mg/L")
    ev.add_argument("--nitrate", type=float, help="mg/L as N")
    ev.add_argument("--population", type=int)
    ev.add_argument("--coastal", action="store_true", help="an ocean or estuary outfall exists")
    ev.add_argument("--regulation", choices=list(regs.SCENARIOS), default="npdwr_2024")
    ev.add_argument("--design-fraction", type=float, default=0.8,
                    help="finished-water target as a fraction of the limit (default 0.8)")
    ev.add_argument("--hazardous-media", action="store_true",
                    help="cost spent media as hazardous waste")
    ev.add_argument("--json", action="store_true")

    nat = sub.add_parser("national", help="screen EPA's UCMR 5 data against both regulations")
    nat.add_argument("--cache", default="data/ucmr5")
    nat.add_argument("--strict", action="store_true",
                     help="count anything above the printed limit (no significant-figure rounding)")

    args = parser.parse_args(argv)
    if args.command == "evaluate":
        profile = selector.SystemProfile(
            args.name, _pairs(args.pfas), args.design_flow, args.average_flow, args.source,
            toc_mg_l=args.toc, population=args.population, sulfate_mg_l=args.sulfate,
            nitrate_mg_l=args.nitrate, inland=not args.coastal)
        rec = selector.evaluate(profile, args.regulation, design_fraction=args.design_fraction,
                                spent_media="haz" if args.hazardous_media else "non-haz")
        if args.json:
            print(json.dumps(selector.to_rows(rec), indent=2))
        else:
            _print(rec)
    else:
        points = ucmr.full_sets(ucmr.entry_point_averages(ucmr.read_results(ucmr.download(args.cache))))
        print(json.dumps(ucmr.summarize(points, rounding=not args.strict), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
