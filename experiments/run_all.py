"""Reproduce every number and figure in the README.

    python experiments/run_all.py              # all studies
    python experiments/run_all.py validation   # one of: validation, national, comparison

Results go to results/*.json and figures to docs/figures/.
The national study downloads EPA's UCMR 5 archive (about 14 MB) on first run.
"""

from __future__ import annotations

import io
import json
import sys
import zipfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pfasselect import bedlife, cost, regs, selector, ucmr

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "docs" / "figures"
COLORS = {"GAC": "#1565c0", "IX": "#ef6c00", "RO": "#6a1b9a"}


def save(name: str, payload: dict) -> None:
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / f"{name}.json").write_text(json.dumps(payload, indent=2, default=str),
                                          encoding="utf-8")


# --------------------------------------------------------------------------- validation
# EPA 815-R-24-011, Table 17 (median system flows) and Table 18 (cost per household).
SIZES = ["25-500", "501-3,300", "3,301-10,000"]
HOUSEHOLDS = [43, 451, 2164]
FLOWS = {
    "GW": {"design": [0.049, 0.229, 1.025], "average": [0.012, 0.074, 0.388], "entry_points": [1, 2, 2]},
    "SW": {"design": [0.050, 0.459, 2.026], "average": [0.015, 0.156, 0.748], "entry_points": [1, 1, 1]},
}
EPA_TABLE_18 = {"GAC": [(607, 1241), (203, 484), (178, 417)],
                "IX": [(563, 990), (171, 351), (145, 284)],
                "RO": [(4332, 5224), (721, 1324), (388, 544)]}


def per_household_range(technology: str, bed_volumes: list) -> list[tuple[float, float]]:
    out = []
    for i in range(3):
        values = []
        for source, flow in FLOWS.items():
            for level in ("Low", "High"):
                for bv in bed_volumes:
                    estimate = cost.estimate(
                        technology, source_water=source, design_flow_mgd=flow["design"][i],
                        average_flow_mgd=flow["average"][i], bed_volumes=bv, cost_level=level)
                    values.append(estimate.total_annual * flow["entry_points"][i] / HOUSEHOLDS[i])
        out.append((min(values), max(values)))
    return out


def validation_study() -> dict:
    """Recompute EPA's small-system cost-per-household table from the cost curves."""
    # EPA's case: PFOA 70 ng/L and PFOS 264 ng/L treated to the 4 ng/L limits.
    removal = regs.screen({"PFOA": 70.0, "PFOS": 264.0}, "proposed_2026").required_removal
    regression = {
        "GAC": [bedlife.gac(removal, toc).costing_bed_volumes for toc in (0.5, 2.0)],
        "IX": [bedlife.ix(removal, total).costing_bed_volumes for total in (334.0, 7000.0)],
        "RO": [None],
    }
    # Bed lives at which the curves reproduce EPA's GAC bounds exactly.
    matched = {"GAC": [70_000, 15_000], "IX": regression["IX"], "RO": [None]}
    rows = []
    for label, beds in (("regression bed life", regression), ("matched bed life", matched)):
        for technology in ("GAC", "IX", "RO"):
            ours = per_household_range(technology, beds[technology])
            for size, (low, high), (epa_low, epa_high) in zip(SIZES, ours, EPA_TABLE_18[technology]):
                rows.append({"case": label, "technology": technology, "system_size": size,
                             "bed_volumes": beds[technology],
                             "ours_low": round(low), "ours_high": round(high),
                             "epa_low": epa_low, "epa_high": epa_high,
                             "diff_low_pct": round(100 * (low - epa_low) / epa_low, 1),
                             "diff_high_pct": round(100 * (high - epa_high) / epa_high, 1)})
    table = pd.DataFrame(rows)
    out = {"required_removal": removal, "rows": rows,
           "max_abs_diff_pct": {
               case: float(part[["diff_low_pct", "diff_high_pct"]].abs().max().max())
               for case, part in table.groupby("case")}}
    save("validation", out)
    return out


# --------------------------------------------------------------------------- national
EPA_TABLE_4 = {"systems_with_full_sets": 10_129, "systems_over": 1_136,
               "PFOS": 875, "PFOA": 779, "PFHxS": 66, "PFNA": 9, "HFPO-DA": 8, "hazard_index": 80}


def reported_treatment(zip_path: Path) -> dict:
    """What utilities told EPA they already had installed for PFAS, by facility."""
    with zipfile.ZipFile(zip_path) as archive, archive.open("UCMR5_AddtlDataElem.txt") as raw:
        extra = pd.read_csv(io.TextIOWrapper(raw, encoding="latin-1"), sep="\t", dtype=str,
                            keep_default_na=False)
    treat = extra[extra["AdditionalDataElement"] == "PFASTreatment"]
    facilities = treat.drop_duplicates(["PWSID", "FacilityID", "Response"])
    return {str(k): int(v) for k, v in facilities["Response"].value_counts().items()}


def national_study() -> dict:
    zip_path = ucmr.download(ROOT / "data" / "ucmr5")
    points = ucmr.full_sets(ucmr.entry_point_averages(ucmr.read_results(zip_path)))
    summary = ucmr.summarize(points)
    strict = ucmr.summarize(points, rounding=False)
    drivers = ucmr.treatment_drivers(points)

    ours = summary["npdwr_2024"]
    check = {"systems_with_full_sets": (summary["systems"], EPA_TABLE_4["systems_with_full_sets"]),
             "systems_over": (ours["systems_over"], EPA_TABLE_4["systems_over"])}
    for key, value in ours["systems_by_trigger"].items():
        check[key] = (value, EPA_TABLE_4[key])

    removal = drivers["max_removal"]
    out = {
        "summary": summary,
        "strict_reading_systems_over": {k: strict[k]["systems_over"] for k in regs.SCENARIOS},
        "comparison_with_epa_table_4": {k: {"ours": a, "epa": b, "diff_pct": round(100 * (a - b) / b, 1)}
                                        for k, (a, b) in check.items()},
        "entry_points_needing_treatment": int(len(drivers)),
        "required_removal": {"median": float(removal.median()),
                             "p90": float(removal.quantile(0.9)),
                             "share_under_50pct": float((removal < 0.5).mean()),
                             "share_over_90pct": float((removal > 0.9).mean())},
        "total_pfas_ng_l": {"median": float(drivers["total_pfas"].median()),
                            "p90": float(drivers["total_pfas"].quantile(0.9))},
        "gac_controlling_compound_toc2": drivers["gac_controlling_toc2"].value_counts().to_dict(),
        "gac_bed_volumes_median": {"toc_0.5": float(drivers["gac_bv_toc0.5"].median()),
                                   "toc_2.0": float(drivers["gac_bv_toc2"].median())},
        "gac_impractical_share_toc2": float(1 - drivers["gac_practical_toc2"].mean()),
        "ix_bed_volumes_median": float(drivers["ix_bv"].median()),
        "ix_not_assessable": int((~drivers["ix_assessable"]).sum()),
        "reported_existing_pfas_treatment_facilities": reported_treatment(zip_path),
    }

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6))
    axes[0].hist(removal * 100, bins=np.arange(20, 101, 5), color="#455a64", edgecolor="white")
    axes[0].set_xlabel("removal needed to reach 80% of the limit (%)")
    axes[0].set_ylabel("entry points")
    axes[0].set_title(f"{len(drivers):,} entry points over a limit")
    bins = np.arange(0, 420_001, 20_000)
    axes[1].hist(drivers["gac_bv_toc2"].clip(lower=0), bins=bins, color=COLORS["GAC"], alpha=0.8,
                 label="GAC, TOC 2.0 mg/L")
    axes[1].hist(drivers["gac_bv_toc0.5"], bins=bins, color=COLORS["GAC"], alpha=0.4,
                 label="GAC, TOC 0.5 mg/L")
    axes[1].hist(drivers["ix_bv"].dropna(), bins=bins, color=COLORS["IX"], alpha=0.7, label="IX")
    axes[1].set_xlabel("predicted bed volumes to breakthrough")
    axes[1].set_ylabel("entry points")
    axes[1].set_title("Media life from EPA's regressions")
    axes[1].legend(frameon=False)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.tight_layout()
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "national_screening.png", dpi=150)
    plt.close(fig)
    save("national", out)
    return out


# --------------------------------------------------------------------------- comparison
def comparison_study() -> dict:
    """Which technology screens cheapest, across flow and organic carbon?"""
    pfas = {"PFOA": 9.0, "PFOS": 12.0, "PFHxS": 6.0, "PFBS": 5.0}   # near the national median case
    flows = [0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0]
    tocs = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    grid, curves = [], []
    for toc in tocs:
        for flow in flows:
            profile = selector.SystemProfile("grid", pfas, flow, flow * 0.4, "GW", toc_mg_l=toc,
                                             sulfate_mg_l=20, nitrate_mg_l=1)
            rec = selector.evaluate(profile, "proposed_2026")
            costs = {o.technology: o.per_1000_gallons for o in rec.options if o.feasible}
            grid.append({"toc": toc, "design_flow_mgd": flow, **costs,
                         "cheapest": min(costs, key=costs.get),
                         "tie": len(rec.preferred) > 1})
            if toc in (0.5, 2.0):
                curves.append({"toc": toc, "design_flow_mgd": flow, **costs})
    table = pd.DataFrame(grid)
    curve = pd.DataFrame(curves)

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, toc in zip(axes, (0.5, 2.0)):
        part = curve[curve["toc"] == toc]
        for technology, color in COLORS.items():
            if technology in part:
                ax.plot(part["design_flow_mgd"], part[technology], marker="o", color=color,
                        label=technology)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("design flow (MGD)")
        ax.set_title(f"TOC {toc} mg/L")
        ax.grid(alpha=0.25, which="both")
    axes[0].set_ylabel("2022 $ per 1,000 gallons (mid cost level)")
    axes[0].legend(frameon=False)
    fig.suptitle("Screening cost of PFAS treatment, groundwater, PFOA 9 / PFOS 12 ng/L")
    fig.tight_layout()
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / "cost_curves.png", dpi=150)
    plt.close(fig)

    out = {"profile_ng_l": pfas, "regulation": "proposed_2026",
           "cheapest_counts": table["cheapest"].value_counts().to_dict(),
           "tie_share": float(table["tie"].mean()),
           "gac_over_ix_cost_ratio_by_toc": {
               str(toc): round(float((part["GAC"] / part["IX"]).median()), 2)
               for toc, part in table.groupby("toc") if part["GAC"].notna().all()},
           "gac_impractical_at_toc": [float(toc) for toc, part in table.groupby("toc")
                                      if part["GAC"].isna().any()],
           "ro_over_ix_cost_ratio_median": round(float((table["RO"] / table["IX"]).median()), 2),
           "grid": grid}
    save("comparison", out)
    return out


if __name__ == "__main__":
    studies = {"validation": validation_study, "national": national_study,
               "comparison": comparison_study}
    for name in sys.argv[1:] or list(studies):
        print(f"== {name} ==")
        result = studies[name]()
        print(json.dumps({k: v for k, v in result.items() if k not in ("rows", "grid")},
                         indent=2, default=str)[:3500])
