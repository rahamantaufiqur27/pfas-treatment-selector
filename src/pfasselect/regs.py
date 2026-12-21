"""Regulatory limits and compliance screening.

Two scenarios are built in, because the federal rule is in motion:

``npdwr_2024``     The final National Primary Drinking Water Regulation
                   (89 FR 32532, April 2024): individual limits for PFOA, PFOS,
                   PFHxS, PFNA and HFPO-DA, and a Hazard Index for mixtures of
                   PFHxS, PFNA, HFPO-DA and PFBS.
``proposed_2026``  EPA's May 2026 proposal: keep the PFOA and PFOS limits and
                   rescind the others.

Concentrations are in ng/L (parts per trillion) throughout.

Significant figures
    EPA compares averages with the limits at the limits' own precision: two
    significant digits for PFOA and PFOS (4.0), one for the others (10) and
    for the Hazard Index (1). An average therefore counts as over the limit at
    4.05 ng/L for PFOA and PFOS, 15 ng/L for PFHxS, PFNA and HFPO-DA, and 1.5
    for the Hazard Index (EPA, UCMR 5 Data Summary, July 2026, Table 4 note 1).
    That convention is the default here. Pass ``rounding=False`` for the
    stricter reading in which anything above the printed limit counts.

This module screens. A formal compliance determination follows the monitoring
and averaging procedures in 40 CFR part 141 subpart Z, which this code does
not reproduce.
"""

from __future__ import annotations

from dataclasses import dataclass, field

# Health-based water concentrations used in the Hazard Index (ng/L).
HBWC = {"PFHxS": 10.0, "PFNA": 10.0, "HFPO-DA": 10.0, "PFBS": 2000.0}


# Smallest average that rounds to a value above the limit (see module docstring).
ROUNDED_THRESHOLD = {"PFOA": 4.05, "PFOS": 4.05, "PFHxS": 15.0, "PFNA": 15.0, "HFPO-DA": 15.0}
ROUNDED_HAZARD_INDEX = 1.5


@dataclass(frozen=True)
class Regulation:
    name: str
    description: str
    mcl: dict[str, float]
    hazard_index: bool = False
    hazard_index_limit: float = 1.0

    def over(self, compound: str, concentration: float, rounding: bool = True) -> bool:
        if rounding:
            return concentration >= ROUNDED_THRESHOLD[compound]
        return concentration > self.mcl[compound]

    def index_over(self, index: float, rounding: bool = True) -> bool:
        if rounding:
            return index >= ROUNDED_HAZARD_INDEX
        return index > self.hazard_index_limit


SCENARIOS: dict[str, Regulation] = {
    "npdwr_2024": Regulation(
        "npdwr_2024", "Final PFAS NPDWR (April 2024)",
        {"PFOA": 4.0, "PFOS": 4.0, "PFHxS": 10.0, "PFNA": 10.0, "HFPO-DA": 10.0},
        hazard_index=True),
    "proposed_2026": Regulation(
        "proposed_2026", "EPA May 2026 proposal: PFOA and PFOS only",
        {"PFOA": 4.0, "PFOS": 4.0}),
}


@dataclass
class Compliance:
    regulation: str
    ratios: dict[str, float]                 # concentration / MCL, regulated compounds present
    hazard_index: float | None
    exceedances: list[str]                   # compound names, plus "Hazard Index"
    required_removal: dict[str, float] = field(default_factory=dict)

    @property
    def compliant(self) -> bool:
        return not self.exceedances


def hazard_index(pfas: dict[str, float]) -> float | None:
    """Sum of concentration / HBWC. Applies only when two or more components are present."""
    present = {c: v for c, v in pfas.items() if c in HBWC and v and v > 0}
    if len(present) < 2:
        return None
    return sum(v / HBWC[c] for c, v in present.items())


def screen(pfas: dict[str, float], regulation: Regulation | str = "npdwr_2024",
           design_fraction: float = 0.8, rounding: bool = True) -> Compliance:
    """Compare a PFAS profile with a regulation.

    ``required_removal`` is the fraction of each compound that treatment must
    remove so the finished water sits at ``design_fraction`` of the limit. A
    design target below the limit is ordinary practice: a plant designed to
    land exactly on the MCL is out of compliance on its first bad day.
    """
    if not 0 < design_fraction <= 1:
        raise ValueError("design_fraction must be in (0, 1]")
    reg = SCENARIOS[regulation] if isinstance(regulation, str) else regulation
    negative = [c for c, v in pfas.items() if v is not None and v < 0]
    if negative:
        raise ValueError(f"negative concentrations: {negative}")

    ratios = {c: pfas[c] / limit for c, limit in reg.mcl.items() if pfas.get(c)}
    exceed = [c for c in ratios if reg.over(c, pfas[c], rounding)]
    removal = {c: 1.0 - design_fraction / ratios[c] for c in exceed}

    hi = hazard_index(pfas) if reg.hazard_index else None
    if hi is not None and reg.index_over(hi, rounding):
        exceed.append("Hazard Index")
        # the same fractional reduction of every component brings the index to target
        needed = 1.0 - design_fraction * reg.hazard_index_limit / hi
        for compound in HBWC:
            if pfas.get(compound):
                removal[compound] = max(removal.get(compound, 0.0), needed)
    return Compliance(reg.name, ratios, hi, exceed, removal)
