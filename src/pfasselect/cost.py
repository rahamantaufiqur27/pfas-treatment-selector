"""Treatment costs from EPA's Work Breakdown Structure cost curves.

Source: U.S. EPA (2024), Technologies and Costs for Removing PFAS from
Drinking Water, EPA 815-R-24-012, Appendix A. The 2,592 published equations
are stored in ``data/epa_wbs_cost_equations.csv`` (see
``tools/extract_epa_cost_equations.py`` for how they were extracted).

Each equation gives total capital cost as a function of design flow, or annual
operation and maintenance cost as a function of average flow, in 2022 dollars:

    cost = C1 * Q^C2  +  C3 * ln(Q) + C4  +  C5 * exp(C6 * Q)
           +  C7 * Q^3 + C8 * Q^2 + C9 * Q + C10

Only one of the four forms has non-zero coefficients in any row. Equations
are selected by design flow: small (< 1 MGD), medium (1 to < 10 MGD), large
(10 to < 162 MGD).

Capital is annualized over the useful life EPA lists for each equation, at a
7 percent discount rate by default (the rate EPA used for its small-system
affordability analysis).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from functools import lru_cache
from importlib import resources

import pandas as pd

MAX_DESIGN_FLOW_MGD = 162.0
RO_CONTINUOUS_REMOVAL = 0.95      # EPA's assumption when sizing the RO side stream
GALLONS_PER_MG = 1_000_000.0


@lru_cache(maxsize=1)
def equations() -> pd.DataFrame:
    path = resources.files("pfasselect").joinpath("data", "epa_wbs_cost_equations.csv")
    with path.open(encoding="utf-8") as handle:
        return pd.read_csv(handle)


def size_category(design_flow_mgd: float) -> str:
    if design_flow_mgd <= 0:
        raise ValueError("design flow must be positive")
    if design_flow_mgd >= MAX_DESIGN_FLOW_MGD:
        raise ValueError(f"EPA's cost curves stop at {MAX_DESIGN_FLOW_MGD:g} MGD design flow")
    return "Small" if design_flow_mgd < 1 else "Medium" if design_flow_mgd < 10 else "Large"


def evaluate(row, flow_mgd: float) -> float:
    """Value of one cost equation at a flow."""
    q = flow_mgd
    total = row.c1 * q ** row.c2 if row.c1 else 0.0
    if row.c3 or row.c4:
        total += row.c3 * math.log(q) + row.c4
    if row.c5:
        total += row.c5 * math.exp(row.c6 * q)
    total += row.c7 * q ** 3 + row.c8 * q ** 2 + row.c9 * q + row.c10
    return float(total)


def capital_recovery_factor(rate: float, years: float) -> float:
    if rate == 0:
        return 1.0 / years
    growth = (1 + rate) ** years
    return rate * growth / (growth - 1)


@dataclass
class Cost:
    technology: str
    cost_level: str
    capital: float               # 2022 dollars
    annual_om: float
    useful_life_years: float
    annualized_capital: float
    total_annual: float
    per_1000_gallons: float      # of water delivered at the entry point
    treated_fraction: float      # 1.0 unless RO treats a side stream and blends


def _lookup(technology, source_water, size, cost_level, cost_type, bed_volumes=None,
            spent_media=None, design=None):
    table = equations()
    mask = ((table["technology"] == technology) & (table["source_water"] == source_water)
            & (table["size"] == size) & (table["cost_level"] == cost_level)
            & (table["cost_type"] == cost_type))
    if bed_volumes is not None:
        mask &= table["bed_volumes"] == bed_volumes
    if spent_media is not None:
        mask &= table["spent_media"] == spent_media
    if design is not None:
        mask &= table["design"] == design
    rows = table[mask]
    if len(rows) != 1:
        raise LookupError(
            f"expected one EPA equation for {technology}/{source_water}/{size}/{cost_level}/"
            f"{cost_type}/BV={bed_volumes}/{spent_media}/{design}, found {len(rows)}")
    return rows.iloc[0]


def estimate(technology: str, *, source_water: str, design_flow_mgd: float,
             average_flow_mgd: float, bed_volumes: int | None = None,
             cost_level: str = "Mid", spent_media: str = "non-haz",
             gac_design: str = "Pressure", required_removal: float | None = None,
             discount_rate: float = 0.07) -> Cost:
    """Capital, O&M and annualized cost of one technology at one entry point.

    ``technology`` is "GAC", "IX" or "RO". ``bed_volumes`` (GAC, IX) must be
    one of the increments EPA published. For RO, ``required_removal`` below
    95 percent sizes the membranes for a side stream that is blended back,
    as EPA does: treated fraction = required removal / 0.95.
    """
    if technology not in ("GAC", "IX", "RO"):
        raise ValueError(f"unknown technology {technology!r}")
    if source_water not in ("GW", "SW"):
        raise ValueError("source_water must be 'GW' or 'SW'")
    if average_flow_mgd > design_flow_mgd:
        raise ValueError("average flow cannot exceed design flow")
    fraction = 1.0
    if technology == "RO" and required_removal is not None:
        fraction = min(1.0, max(required_removal, 0.0) / RO_CONTINUOUS_REMOVAL)
    q_design, q_average = design_flow_mgd * fraction, average_flow_mgd * fraction
    size = size_category(q_design)
    keys = dict(technology=technology, source_water=source_water, size=size, cost_level=cost_level)
    if technology in ("GAC", "IX"):
        if bed_volumes is None:
            raise ValueError(f"{technology} needs bed_volumes")
        keys.update(bed_volumes=bed_volumes, spent_media=spent_media)
    if technology == "GAC":
        keys.update(design=gac_design)
    capital_eq = _lookup(cost_type="capital", **keys)
    om_eq = _lookup(cost_type="om", **keys)
    capital = evaluate(capital_eq, q_design)
    annual_om = evaluate(om_eq, q_average)
    life = float(capital_eq.useful_life_years)
    annualized = capital * capital_recovery_factor(discount_rate, life)
    total = annualized + annual_om
    delivered_kgal = average_flow_mgd * GALLONS_PER_MG * 365.0 / 1000.0
    return Cost(technology, cost_level, capital, annual_om, life, annualized, total,
                total / delivered_kgal, fraction)
