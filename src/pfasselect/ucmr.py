"""National PFAS occurrence from EPA's Fifth Unregulated Contaminant Monitoring Rule (UCMR 5).

UCMR 5 required every public water system serving more than 3,300 people, and
a sample of smaller ones, to test finished water at each entry point for 29
PFAS between 2023 and 2025. EPA publishes the results as one text file.

Data page: https://www.epa.gov/dwucmr/occurrence-data-unregulated-contaminant-monitoring-rule

Results below the minimum reporting level are published as "<" with no value.
They are counted as zero when averaging, which is the convention for
screening against the drinking water limits.
"""

from __future__ import annotations

import io
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

from . import regs, selector

URL = "https://www.epa.gov/system/files/other-files/2023-08/ucmr5-occurrence-data.zip"
MEMBER = "UCMR5_All.txt"
POINT = ["PWSID", "FacilityID", "SamplePointID"]
USE_COLUMNS = POINT + ["PWSName", "Size", "FacilityWaterType", "State", "SampleEventCode",
                       "Contaminant", "AnalyticalResultsSign", "AnalyticalResultValue"]


def download(cache_dir: str | Path = "data/ucmr5") -> Path:
    """Fetch the UCMR 5 archive once and keep it."""
    path = Path(cache_dir) / "ucmr5-occurrence-data.zip"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(URL, headers={"User-Agent": "pfasselect/0.1 (research)"})
        with urllib.request.urlopen(request, timeout=600) as response:
            path.write_bytes(response.read())
    return path


def read_results(zip_path: str | Path, chunksize: int = 250_000) -> pd.DataFrame:
    """PFAS results as long rows with concentrations in ng/L (non-detects = 0)."""
    parts = []
    with zipfile.ZipFile(zip_path) as archive, archive.open(MEMBER) as raw:
        text = io.TextIOWrapper(raw, encoding="latin-1")
        for chunk in pd.read_csv(text, sep="\t", dtype=str, usecols=USE_COLUMNS,
                                 chunksize=chunksize, keep_default_na=False):
            chunk = chunk[chunk["Contaminant"] != "lithium"]
            value = pd.to_numeric(chunk["AnalyticalResultValue"], errors="coerce")
            detected = chunk["AnalyticalResultsSign"] == "="
            chunk = chunk.assign(ng_l=(value.where(detected, 0.0).fillna(0.0) * 1000.0),
                                 detected=detected)
            parts.append(chunk.drop(columns=["AnalyticalResultValue", "AnalyticalResultsSign"]))
    return pd.concat(parts, ignore_index=True)


def entry_point_averages(results: pd.DataFrame) -> pd.DataFrame:
    """Mean concentration of every compound at every entry point (wide table)."""
    # one value per sampling event first, so a repeated analysis does not get double weight
    events = results.groupby(POINT + ["Contaminant", "SampleEventCode"])["ng_l"].mean()
    means = events.groupby(POINT + ["Contaminant"]).mean().unstack("Contaminant").fillna(0.0)
    info = (results.groupby(POINT)
            .agg(PWSName=("PWSName", "first"), Size=("Size", "first"),
                 FacilityWaterType=("FacilityWaterType", "first"), State=("State", "first"),
                 samples=("SampleEventCode", "nunique")))
    return info.join(means).reset_index()


def full_sets(points: pd.DataFrame) -> pd.DataFrame:
    """Entry points with a complete year of results, as EPA defines it.

    Two sampling events for groundwater, four for surface water and for
    groundwater under the influence of surface water or mixed sources.
    """
    needed = points["FacilityWaterType"].map(lambda t: 2 if t == "GW" else 4)
    return points[points["samples"] >= needed]


def screen_entry_points(points: pd.DataFrame, regulation: str = "npdwr_2024",
                        rounding: bool = True) -> pd.DataFrame:
    """Add exceedance columns for one regulation to the entry-point table."""
    reg = regs.SCENARIOS[regulation]
    out = points[POINT + ["PWSName", "Size", "FacilityWaterType", "State", "samples"]].copy()
    any_exceed = pd.Series(False, index=points.index)
    for compound, limit in reg.mcl.items():
        if compound in points:
            flag = (points[compound] >= regs.ROUNDED_THRESHOLD[compound] if rounding
                    else points[compound] > limit)
            out[f"exceeds_{compound}"] = flag
            any_exceed |= flag
    if reg.hazard_index:
        present = [c for c in regs.HBWC if c in points]
        index = sum(points[c] / regs.HBWC[c] for c in present)
        n_present = sum((points[c] > 0).astype(int) for c in present)
        over = index >= regs.ROUNDED_HAZARD_INDEX if rounding else index > reg.hazard_index_limit
        flag = over & (n_present >= 2)
        out["hazard_index"] = index.where(n_present >= 2)
        out["exceeds_hazard_index"] = flag
        any_exceed |= flag
    out["exceeds_any"] = any_exceed
    return out


def summarize(points: pd.DataFrame, rounding: bool = True) -> dict:
    """Counts of entry points and systems over the limits, under each regulation."""
    summary = {"entry_points": int(len(points)), "systems": int(points["PWSID"].nunique()),
               "systems_by_size": {str(k): int(v) for k, v in
                                   points.groupby("Size")["PWSID"].nunique().items()}}
    for name in regs.SCENARIOS:
        screened = screen_entry_points(points, name, rounding)
        over = screened[screened["exceeds_any"]]
        summary[name] = {
            "entry_points_over": int(len(over)),
            "systems_over": int(over["PWSID"].nunique()),
            "systems_over_by_size": {str(k): int(v) for k, v in
                                     over.groupby("Size")["PWSID"].nunique().items()},
            "systems_by_trigger": {
                col.replace("exceeds_", ""): int(screened.loc[screened[col], "PWSID"].nunique())
                for col in screened if col.startswith("exceeds_") and col != "exceeds_any"},
        }
    return summary


def treatment_drivers(points: pd.DataFrame, regulation: str = "npdwr_2024",
                      toc_cases=(0.5, 2.0), rounding: bool = True) -> pd.DataFrame:
    """For every entry point over the limits, what treatment would have to do.

    UCMR 5 does not report flow or organic carbon, so this stops short of
    cost: it gives required removal, the compound that controls media life,
    and the bed life of GAC (at each TOC case) and IX.
    """
    from . import bedlife

    screened = screen_entry_points(points, regulation, rounding)
    compounds = [c for c in points.columns if c not in screened.columns and c not in POINT]
    rows = []
    for idx in screened.index[screened["exceeds_any"]]:
        profile = {c: float(points.at[idx, c]) for c in compounds if points.at[idx, c] > 0}
        removal = regs.screen(profile, regulation, rounding=rounding).required_removal
        row = {**{k: points.at[idx, k] for k in POINT + ["Size", "FacilityWaterType", "State"]},
               "total_pfas": sum(profile.values()), "max_removal": max(removal.values()),
               "compounds_to_remove": ",".join(sorted(removal))}
        for toc in toc_cases:
            life = bedlife.gac(removal, toc)
            row[f"gac_bv_toc{toc:g}"] = life.bed_volumes
            row[f"gac_practical_toc{toc:g}"] = life.costing_bed_volumes is not None
            row[f"gac_controlling_toc{toc:g}"] = life.controlling
        life = bedlife.ix(removal, row["total_pfas"])
        row["ix_bv"], row["ix_assessable"] = life.bed_volumes, life.assessable
        row["ix_controlling"] = life.controlling
        rows.append(row)
    return pd.DataFrame(rows)


def example_profile(points: pd.DataFrame, pwsid: str, **kwargs) -> selector.SystemProfile:
    """Build a selector profile from the highest-PFAS entry point of one system.

    Flows and water chemistry are not in UCMR 5 and must be supplied.
    """
    rows = points[points["PWSID"] == pwsid]
    if rows.empty:
        raise KeyError(f"no UCMR 5 results for PWSID {pwsid}")
    compounds = [c for c in points.columns
                 if c not in POINT + ["PWSName", "Size", "FacilityWaterType", "State", "samples"]]
    worst = rows.loc[rows[compounds].sum(axis=1).idxmax()]
    pfas = {c: float(worst[c]) for c in compounds if worst[c] > 0}
    source = "GW" if worst["FacilityWaterType"] == "GW" else "SW"
    return selector.SystemProfile(name=f"{worst['PWSName']} ({pwsid})", pfas=pfas,
                                  source_water=kwargs.pop("source_water", source), **kwargs)
