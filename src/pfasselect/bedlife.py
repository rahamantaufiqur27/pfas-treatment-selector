"""Media bed life from EPA's published regressions.

Source: U.S. EPA (2024), Technologies and Costs for Removing PFAS from
Drinking Water, EPA 815-R-24-012, Table 2-6 (GAC) and Table 3-5 (IX).

    GAC:  BV = -37,932 * TOC          - 36,309  * R + B_compound
    IX:   BV = -6.04   * total PFAS   - 198,242 * R + B_compound

``BV`` is bed volumes treated before the compound breaks through, ``TOC`` is
influent total organic carbon in mg/L, ``total PFAS`` is the summed influent
concentration in ng/L, and ``R`` is the target removal as a fraction.

EPA fitted these to pooled pilot and rapid small-scale column test data
(adjusted R-squared 0.62 for GAC, 0.71 for IX) for national cost estimation,
and states that they "should not be used in lieu of site-specific engineering
analyses or pilot studies". They are used here for the purpose EPA built them
for: comparing technologies at screening level.

Compounds without an EPA relationship
    EPA could not fit a relationship for PFNA (either medium) or for HFPO-DA
    on IX. PFNA is handled with PFOA's coefficients as a stand-in: it is the
    next-longer carboxylate, and longer chains break through later, so this
    should understate its bed life. HFPO-DA on IX has no defensible stand-in
    and is reported as not assessable.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

GAC_TOC_SLOPE = -37_932.0
GAC_REMOVAL_SLOPE = -36_309.0
GAC_INTERCEPT = {"HFPO-DA": 113_034.0, "PFHxA": 113_967.0, "PFBS": 129_357.0,
                 "PFHpA": 129_357.0, "PFHxS": 129_357.0, "PFOA": 139_862.0,
                 "PFOS": 143_731.0}
GAC_TOC_MAX = 3.2            # mg/L, upper end of the data EPA fitted

IX_PFAS_SLOPE = -6.04
IX_REMOVAL_SLOPE = -198_242.0
IX_INTERCEPT = {"PFHxA": 212_867.0, "PFBS": 439_515.0, "PFHpA": 319_511.0,
                "PFHxS": 439_515.0, "PFOA": 390_787.0, "PFOS": 439_515.0}
IX_PFAS_MAX = 7_044.0        # ng/L

STAND_IN = {"PFNA": "PFOA"}

# Bed-life increments for which EPA published cost curves.
GAC_STEP, GAC_MIN, GAC_MAX = 5_000, 5_000, 75_000
IX_STEP, IX_MIN, IX_MAX = 20_000, 20_000, 260_000

# Empty bed contact time per vessel behind the regressions (minutes).
GAC_EBCT_MIN = 10.0
IX_EBCT_MIN = 3.3


@dataclass
class BedLife:
    technology: str
    bed_volumes: float | None          # governing (shortest) bed life, unrounded
    costing_bed_volumes: int | None    # rounded down to EPA's cost-curve increment
    controlling: str | None            # compound that breaks through first
    by_compound: dict[str, float]
    notes: list[str]

    @property
    def assessable(self) -> bool:
        return self.bed_volumes is not None


def gac_bed_volumes(compound: str, toc_mg_l: float, removal: float) -> float | None:
    key = STAND_IN.get(compound, compound)
    if key not in GAC_INTERCEPT:
        return None
    return GAC_TOC_SLOPE * toc_mg_l + GAC_REMOVAL_SLOPE * removal + GAC_INTERCEPT[key]


def ix_bed_volumes(compound: str, total_pfas_ng_l: float, removal: float) -> float | None:
    key = STAND_IN.get(compound, compound)
    if key not in IX_INTERCEPT:
        return None
    return IX_PFAS_SLOPE * total_pfas_ng_l + IX_REMOVAL_SLOPE * removal + IX_INTERCEPT[key]


def _summarize(technology, values, missing, step, lowest, highest, notes) -> BedLife:
    for compound in missing:
        notes.append(f"EPA has no {technology} bed-life relationship for {compound}; "
                     "pilot or column-test data are needed.")
    for compound in values:
        if compound in STAND_IN:
            notes.append(f"{compound} estimated with {STAND_IN[compound]}'s relationship "
                         "(EPA could not fit one); likely conservative.")
    if missing or not values:
        return BedLife(technology, None, None, None, values, notes)
    controlling = min(values, key=values.get)
    governing = values[controlling]
    if governing < lowest:
        notes.append(f"Predicted bed life ({max(governing, 0):,.0f} BV) is below the shortest "
                     f"EPA modelled ({lowest:,} BV): media would be exhausted too quickly "
                     "to be practical.")
        return BedLife(technology, governing, None, controlling, values, notes)
    rounded = int(min(math.floor(governing / step) * step, highest))
    if governing > highest:
        notes.append(f"Predicted bed life exceeds the longest EPA modelled; costed at {highest:,} BV.")
    return BedLife(technology, governing, rounded, controlling, values, notes)


def gac(required_removal: dict[str, float], toc_mg_l: float) -> BedLife:
    """Governing GAC bed life for the compounds that need removal."""
    notes = []
    if toc_mg_l > GAC_TOC_MAX:
        notes.append(f"TOC {toc_mg_l:g} mg/L is above the range EPA fitted (up to {GAC_TOC_MAX} "
                     "mg/L); the estimate is an extrapolation.")
    values, missing = {}, []
    for compound, removal in required_removal.items():
        bv = gac_bed_volumes(compound, toc_mg_l, removal)
        if bv is None:
            missing.append(compound)
        else:
            values[compound] = bv
    return _summarize("GAC", values, missing, GAC_STEP, GAC_MIN, GAC_MAX, notes)


def ix(required_removal: dict[str, float], total_pfas_ng_l: float) -> BedLife:
    """Governing PFAS-selective ion exchange bed life."""
    notes = []
    if total_pfas_ng_l > IX_PFAS_MAX:
        notes.append(f"Total PFAS {total_pfas_ng_l:,.0f} ng/L is above the range EPA fitted "
                     f"(up to {IX_PFAS_MAX:,.0f} ng/L); the estimate is an extrapolation.")
    values, missing = {}, []
    for compound, removal in required_removal.items():
        bv = ix_bed_volumes(compound, total_pfas_ng_l, removal)
        if bv is None:
            missing.append(compound)
        else:
            values[compound] = bv
    return _summarize("IX", values, missing, IX_STEP, IX_MIN, IX_MAX, notes)


def changeout_interval_days(bed_volumes: float, ebct_minutes: float,
                            utilization: float) -> float:
    """Days between media changeouts.

    One bed volume passes in one EBCT at design flow. A plant running at a
    fraction ``utilization`` of design flow (average / design) takes
    proportionally longer.
    """
    if not 0 < utilization <= 1:
        raise ValueError("utilization must be in (0, 1]")
    return bed_volumes * ebct_minutes / 1440.0 / utilization
