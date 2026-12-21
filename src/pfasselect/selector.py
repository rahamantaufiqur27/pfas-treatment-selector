"""Treatment selection for one entry point.

Given what is in the water, how much of it there is, and which regulation
applies, the selector

1. screens the profile against the regulation and works out how much of each
   compound has to be removed,
2. estimates media bed life for granular activated carbon (GAC) and
   PFAS-selective ion exchange (IX) from EPA's regressions,
3. prices GAC, IX and reverse osmosis (RO) with EPA's cost curves at the low,
   mid and high cost levels,
4. ranks the options and writes down, in words, every caveat that applies.

The output is a screening comparison. It tells a utility and its engineer
which options deserve a pilot test, not which one to build.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from . import bedlife, cost, regs

PERSONS_PER_HOUSEHOLD = 2.53   # 2020 Census, as used by EPA

# EPA 815-R-24-011, Table 16: household expenditure margin by system size (2022 $/yr).
EXPENDITURE_MARGIN = ((500, 1022.0), (3300, 885.0), (10_000, 1002.0))

# Costs closer than this are treated as a tie: the cost curves are not sharper than that.
TIE_BAND = 0.15


@dataclass
class SystemProfile:
    """One entry point to a distribution system.

    ``pfas`` maps compound names to concentrations in ng/L. Flows are in
    million gallons per day. ``toc_mg_l`` strongly affects GAC; if unknown,
    leave it as None and the selector evaluates a low and a high case.
    """

    name: str
    pfas: dict[str, float]
    design_flow_mgd: float
    average_flow_mgd: float
    source_water: str = "GW"               # "GW" or "SW"
    toc_mg_l: float | None = None
    population: int | None = None          # people served by this entry point
    sulfate_mg_l: float | None = None
    nitrate_mg_l: float | None = None
    inland: bool = True                    # no ocean or estuary outfall for RO concentrate

    @property
    def total_pfas(self) -> float:
        return float(sum(v for v in self.pfas.values() if v))

    @property
    def utilization(self) -> float:
        return self.average_flow_mgd / self.design_flow_mgd

    @property
    def households(self) -> float | None:
        return self.population / PERSONS_PER_HOUSEHOLD if self.population else None


@dataclass
class Option:
    technology: str
    feasible: bool
    bed_volumes: int | None = None
    controlling_compound: str | None = None
    changeout_months: float | None = None
    capital: float | None = None                    # mid cost level
    annual_om: float | None = None
    total_annual: float | None = None
    total_annual_range: tuple[float, float] | None = None   # low to high cost level
    per_1000_gallons: float | None = None
    per_household: float | None = None
    affordable: bool | None = None                  # small systems only
    treated_fraction: float = 1.0
    notes: list[str] = field(default_factory=list)


@dataclass
class Recommendation:
    profile: SystemProfile
    compliance: regs.Compliance
    options: list[Option]
    preferred: list[str]          # one name, or several when costs tie
    summary: str


def expenditure_margin(population: int | None) -> float | None:
    if not population:
        return None
    for upper, margin in EXPENDITURE_MARGIN:
        if population <= upper:
            return margin
    return None


def _price(option: Option, profile: SystemProfile, removal: float, discount_rate: float,
           **kwargs) -> None:
    common = dict(source_water=profile.source_water, design_flow_mgd=profile.design_flow_mgd,
                  average_flow_mgd=profile.average_flow_mgd, bed_volumes=option.bed_volumes,
                  required_removal=removal, discount_rate=discount_rate, **kwargs)
    mid = cost.estimate(option.technology, cost_level="Mid", **common)
    low = cost.estimate(option.technology, cost_level="Low", **common)
    high = cost.estimate(option.technology, cost_level="High", **common)
    option.capital, option.annual_om = mid.capital, mid.annual_om
    option.total_annual = mid.total_annual
    option.total_annual_range = (min(low.total_annual, high.total_annual),
                                 max(low.total_annual, high.total_annual))
    option.per_1000_gallons = mid.per_1000_gallons
    option.treated_fraction = mid.treated_fraction
    if profile.households:
        option.per_household = mid.total_annual / profile.households
        margin = expenditure_margin(profile.population)
        if margin is not None:
            option.affordable = option.per_household <= margin
            if not option.affordable:
                option.notes.append(
                    f"About ${option.per_household:,.0f} per household per year exceeds EPA's "
                    f"affordability margin of ${margin:,.0f} for a system this size.")


def _adsorber(technology: str, life: bedlife.BedLife, ebct: float, profile: SystemProfile,
              removal: float, spent_media: str, discount_rate: float) -> Option:
    option = Option(technology, feasible=life.costing_bed_volumes is not None,
                    bed_volumes=life.costing_bed_volumes,
                    controlling_compound=life.controlling, notes=list(life.notes))
    if option.feasible:
        days = bedlife.changeout_interval_days(life.costing_bed_volumes, ebct, profile.utilization)
        option.changeout_months = days / 30.4
        _price(option, profile, removal, discount_rate, spent_media=spent_media)
    return option


def evaluate(profile: SystemProfile, regulation: str = "npdwr_2024", *,
             design_fraction: float = 0.8, spent_media: str = "non-haz",
             discount_rate: float = 0.07) -> Recommendation:
    """Screen a profile and compare GAC, IX and RO for it."""
    compliance = regs.screen(profile.pfas, regulation, design_fraction)
    if compliance.compliant:
        return Recommendation(profile, compliance, [], [],
                              f"{profile.name}: no exceedance under {compliance.regulation}; "
                              "no treatment needed on this profile.")
    removal = compliance.required_removal
    peak = max(removal.values())

    # --- GAC -----------------------------------------------------------------
    toc = profile.toc_mg_l
    if toc is None:
        low_case, high_case = bedlife.gac(removal, 0.5), bedlife.gac(removal, 2.0)
        gac = _adsorber("GAC", high_case, bedlife.GAC_EBCT_MIN, profile, peak, spent_media,
                        discount_rate)
        gac.notes.insert(0, "TOC not given: costed at 2.0 mg/L (EPA's upper screening case). "
                            f"At 0.5 mg/L bed life would be {low_case.bed_volumes:,.0f} BV.")
    else:
        gac = _adsorber("GAC", bedlife.gac(removal, toc), bedlife.GAC_EBCT_MIN, profile, peak,
                        spent_media, discount_rate)
    short = [c for c in removal if c in ("HFPO-DA", "PFBS", "PFHxA")]
    if short:
        gac.notes.append(f"Short-chain compounds needing removal ({', '.join(short)}) break "
                         "through GAC first and set the changeout frequency.")

    # --- IX ------------------------------------------------------------------
    ix = _adsorber("IX", bedlife.ix(removal, profile.total_pfas), bedlife.IX_EBCT_MIN, profile,
                   peak, spent_media, discount_rate)
    if (profile.sulfate_mg_l or 0) > 50 or (profile.nitrate_mg_l or 0) > 5:
        ix.notes.append("Sulfate or nitrate is elevated. Both compete with PFAS for resin "
                        "sites; EPA's bed-life relationship could not account for them, so "
                        "the IX bed life here is optimistic.")
    elif profile.sulfate_mg_l is None and profile.nitrate_mg_l is None:
        ix.notes.append("Sulfate and nitrate not given: check them before relying on the IX "
                        "bed life.")

    # --- RO ------------------------------------------------------------------
    ro = Option("RO", feasible=True, notes=[])
    _price(ro, profile, peak, discount_rate)
    if ro.treated_fraction < 1.0:
        ro.notes.append(f"Sized to treat {ro.treated_fraction:.0%} of flow and blend, since "
                        f"only {peak:.0%} removal is needed.")
    ro.notes.append("Cost assumes concentrate is discharged to a non-potable water body "
                    "through 10,000 ft of pipe."
                    + (" This system is inland: concentrate disposal is unresolved and "
                       "may cost far more." if profile.inland else ""))
    ro.notes.append("About 15 to 30 percent of the feed becomes concentrate carrying the "
                    "removed PFAS.")
    if profile.population and profile.population <= 3300:
        ro.notes.append("EPA does not list RO as an affordable small system compliance "
                        "technology below 3,301 people.")

    options = sorted([gac, ix, ro],
                     key=lambda o: (not o.feasible, o.total_annual or float("inf")))
    priced = [o for o in options if o.feasible]
    preferred, summary = [], f"{profile.name}: "
    if not priced:
        summary += "no option could be assessed; pilot testing is required."
    else:
        best = priced[0]
        preferred = [o.technology for o in priced
                     if o.total_annual <= best.total_annual * (1 + TIE_BAND)]
        exceed = ", ".join(compliance.exceedances)
        if len(preferred) == 1:
            summary += (f"exceeds {exceed}. {best.technology} has the lowest screening cost "
                        f"(${best.total_annual:,.0f} per year, "
                        f"${best.per_1000_gallons:.2f} per 1,000 gallons).")
        else:
            summary += (f"exceeds {exceed}. {' and '.join(preferred)} are within "
                        f"{TIE_BAND:.0%} of each other "
                        f"(from ${best.total_annual:,.0f} per year); pilot both.")
    return Recommendation(profile, compliance, options, preferred, summary)


def to_rows(rec: Recommendation) -> list[dict]:
    """Flat records, one per option, for tables and CSV export."""
    rows = []
    for o in rec.options:
        rows.append({
            "system": rec.profile.name, "regulation": rec.compliance.regulation,
            "technology": o.technology, "feasible": o.feasible,
            "preferred": o.technology in rec.preferred,
            "bed_volumes": o.bed_volumes, "controlling_compound": o.controlling_compound,
            "changeout_months": o.changeout_months, "capital": o.capital,
            "annual_om": o.annual_om, "total_annual": o.total_annual,
            "total_annual_low": o.total_annual_range[0] if o.total_annual_range else None,
            "total_annual_high": o.total_annual_range[1] if o.total_annual_range else None,
            "per_1000_gallons": o.per_1000_gallons, "per_household": o.per_household,
            "affordable": o.affordable, "notes": " ".join(o.notes),
        })
    return rows
