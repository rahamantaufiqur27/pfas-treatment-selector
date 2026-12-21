from __future__ import annotations

import io
import zipfile

import pandas as pd
import pytest

from pfasselect import bedlife, cost, regs, selector, ucmr


# ---------------------------------------------------------------- regulations
def test_rounding_convention_matches_epa():
    reg = regs.SCENARIOS["npdwr_2024"]
    assert not reg.over("PFOA", 4.04) and reg.over("PFOA", 4.05)
    assert not reg.over("PFHxS", 14.9) and reg.over("PFHxS", 15.0)
    assert reg.over("PFOA", 4.01, rounding=False)
    assert reg.over("PFHxS", 10.5, rounding=False)


def test_hazard_index_needs_two_components():
    assert regs.hazard_index({"PFHxS": 30.0}) is None
    assert regs.hazard_index({"PFHxS": 12.0, "PFBS": 1000.0}) == pytest.approx(1.2 + 0.5)
    result = regs.screen({"PFHxS": 12.0, "PFBS": 1000.0})
    assert result.exceedances == ["Hazard Index"]          # 1.7 >= 1.5; PFHxS alone is under 15
    # after removal every component is cut enough to bring the index to 0.8
    after = sum(v * (1 - result.required_removal[c]) / regs.HBWC[c]
                for c, v in {"PFHxS": 12.0, "PFBS": 1000.0}.items())
    assert after == pytest.approx(0.8)


def test_required_removal_lands_on_design_target():
    result = regs.screen({"PFOA": 20.0, "PFOS": 3.0}, design_fraction=0.8)
    assert result.exceedances == ["PFOA"]
    assert 20.0 * (1 - result.required_removal["PFOA"]) == pytest.approx(3.2)
    assert "PFOS" not in result.required_removal


def test_proposed_2026_drops_the_other_compounds():
    profile = {"PFOA": 2.0, "PFHxS": 40.0, "PFNA": 20.0}
    assert not regs.screen(profile, "npdwr_2024").compliant
    assert regs.screen(profile, "proposed_2026").compliant


def test_screen_rejects_bad_input():
    with pytest.raises(ValueError):
        regs.screen({"PFOA": -1.0})
    with pytest.raises(ValueError):
        regs.screen({"PFOA": 10.0}, design_fraction=0)


# ---------------------------------------------------------------- bed life
def test_gac_equation_reproduces_epa_coefficients():
    # EPA Table 2-6: BV = -37,932*TOC - 36,309*R + B
    assert bedlife.gac_bed_volumes("PFOA", 1.0, 0.9) == pytest.approx(139_862 - 37_932 - 32_678.1)
    assert bedlife.gac_bed_volumes("PFOS", 0.0, 0.0) == 143_731
    # order of breakthrough stated by EPA, earliest first
    order = ["HFPO-DA", "PFHxA", "PFBS", "PFOA", "PFOS"]
    values = [bedlife.gac_bed_volumes(c, 1.0, 0.9) for c in order]
    assert values == sorted(values)


def test_ix_equation_reproduces_epa_coefficients():
    # EPA Table 3-5: BV = -6.04*PFAS_total - 198,242*R + B
    assert bedlife.ix_bed_volumes("PFOA", 100.0, 0.5) == pytest.approx(390_787 - 604 - 99_121)
    assert bedlife.ix_bed_volumes("HFPO-DA", 100.0, 0.5) is None


def test_bed_life_is_governed_by_the_weakest_compound_and_rounded_down():
    life = bedlife.gac({"PFOA": 0.9, "HFPO-DA": 0.5}, toc_mg_l=1.0)
    assert life.controlling == "HFPO-DA"
    assert life.bed_volumes == pytest.approx(113_034 - 37_932 - 18_154.5)
    assert life.costing_bed_volumes == 55_000


def test_pfna_uses_pfoa_as_stand_in_and_says_so():
    life = bedlife.gac({"PFNA": 0.5}, toc_mg_l=1.0)
    assert life.bed_volumes == bedlife.gac_bed_volumes("PFOA", 1.0, 0.5)
    assert any("PFNA" in note and "PFOA" in note for note in life.notes)


def test_out_of_range_inputs_are_flagged():
    high_toc = bedlife.gac({"HFPO-DA": 0.8}, toc_mg_l=3.5)
    assert high_toc.costing_bed_volumes is None                 # too short to be practical
    assert any("extrapolation" in note for note in high_toc.notes)
    unknown = bedlife.ix({"HFPO-DA": 0.8}, total_pfas_ng_l=50)
    assert not unknown.assessable


def test_changeout_interval():
    # 50,000 BV at 10 min EBCT is 347 days at full flow, twice that at half flow
    assert bedlife.changeout_interval_days(50_000, 10, 1.0) == pytest.approx(347.2, abs=0.1)
    assert bedlife.changeout_interval_days(50_000, 10, 0.5) == pytest.approx(694.4, abs=0.1)


# ---------------------------------------------------------------- cost curves
def test_equation_table_is_complete():
    table = cost.equations()
    counts = table.groupby("technology").size().to_dict()
    assert counts == {"GAC": 1620, "IX": 936, "RO": 36}
    keys = ["technology", "source_water", "size", "cost_level", "design", "bed_volumes",
            "spent_media", "cost_type"]
    assert not table.duplicated(keys).any()
    assert table["useful_life_years"].between(15, 40).all()


def test_capital_recovery_factor():
    assert cost.capital_recovery_factor(0.07, 20) == pytest.approx(0.094393, abs=1e-6)
    assert cost.capital_recovery_factor(0.0, 20) == pytest.approx(0.05)


EPA_FLOWS = {   # EPA 815-R-24-011, Table 17
    "GW": {"design": [0.049, 0.229, 1.025], "average": [0.012, 0.074, 0.388], "ep": [1, 2, 2]},
    "SW": {"design": [0.050, 0.459, 2.026], "average": [0.015, 0.156, 0.748], "ep": [1, 1, 1]},
}
HOUSEHOLDS = [43, 451, 2164]


@pytest.mark.parametrize("technology,beds,expected", [
    # EPA 815-R-24-011, Table 18: cost per household, low to high, by system size
    ("GAC", [70_000, 15_000], [(607, 1241), (203, 484), (178, 417)]),
    ("IX", [180_000, 140_000], [(563, 990), (171, 351), (145, 284)]),
    ("RO", [None], [(4332, 5224), (721, 1324), (388, 544)]),
])
def test_cost_curves_reproduce_epa_household_costs(technology, beds, expected):
    for i, (epa_low, epa_high) in enumerate(expected):
        values = []
        for source, flow in EPA_FLOWS.items():
            for level in ("Low", "High"):
                for bv in beds:
                    c = cost.estimate(technology, source_water=source,
                                      design_flow_mgd=flow["design"][i],
                                      average_flow_mgd=flow["average"][i],
                                      bed_volumes=bv, cost_level=level)
                    values.append(c.total_annual * flow["ep"][i] / HOUSEHOLDS[i])
        assert min(values) == pytest.approx(epa_low, rel=0.015)
        assert max(values) == pytest.approx(epa_high, rel=0.015)


def test_ro_blending_reduces_cost_when_little_removal_is_needed():
    kwargs = dict(source_water="GW", design_flow_mgd=5.0, average_flow_mgd=2.0)
    full = cost.estimate("RO", required_removal=0.97, **kwargs)
    half = cost.estimate("RO", required_removal=0.475, **kwargs)
    assert full.treated_fraction == 1.0
    assert half.treated_fraction == pytest.approx(0.5)
    assert half.total_annual < full.total_annual


def test_cost_input_validation():
    with pytest.raises(ValueError):
        cost.estimate("GAC", source_water="GW", design_flow_mgd=1, average_flow_mgd=0.4)
    with pytest.raises(ValueError):
        cost.estimate("RO", source_water="GW", design_flow_mgd=1, average_flow_mgd=2)
    with pytest.raises(ValueError):
        cost.size_category(200)
    with pytest.raises(LookupError):
        cost.estimate("GAC", source_water="GW", design_flow_mgd=1, average_flow_mgd=0.4,
                      bed_volumes=12_345)


# ---------------------------------------------------------------- selector
def profile(**overrides):
    base = dict(name="Test", pfas={"PFOA": 12.0, "PFOS": 22.0, "PFHxS": 6.0},
                design_flow_mgd=1.0, average_flow_mgd=0.4, source_water="GW", toc_mg_l=1.0,
                population=3000, sulfate_mg_l=20.0, nitrate_mg_l=1.0)
    base.update(overrides)
    return selector.SystemProfile(**base)


def test_compliant_profile_needs_no_treatment():
    rec = selector.evaluate(profile(pfas={"PFOA": 2.0, "PFOS": 3.0}))
    assert rec.compliance.compliant and rec.options == [] and rec.preferred == []


def test_options_are_ranked_by_cost_and_all_priced():
    rec = selector.evaluate(profile())
    assert [o.technology for o in rec.options if o.feasible] == sorted(
        (o.technology for o in rec.options if o.feasible),
        key=lambda t: next(o.total_annual for o in rec.options if o.technology == t))
    assert rec.preferred[0] == rec.options[0].technology
    for option in rec.options:
        low, high = option.total_annual_range
        assert low <= option.total_annual <= high
        assert option.per_household == pytest.approx(
            option.total_annual / (3000 / selector.PERSONS_PER_HOUSEHOLD))


def test_more_organic_carbon_shortens_gac_life_and_raises_its_cost():
    clean = next(o for o in selector.evaluate(profile(toc_mg_l=0.5)).options if o.technology == "GAC")
    dirty = next(o for o in selector.evaluate(profile(toc_mg_l=2.5)).options if o.technology == "GAC")
    assert dirty.bed_volumes < clean.bed_volumes
    assert dirty.total_annual > clean.total_annual


def test_genx_with_high_toc_leaves_only_ro_and_explains_why():
    rec = selector.evaluate(profile(pfas={"HFPO-DA": 40.0, "PFOA": 6.0}, toc_mg_l=2.8,
                                    design_flow_mgd=5.0, average_flow_mgd=2.0, population=40_000))
    by_name = {o.technology: o for o in rec.options}
    assert rec.preferred == ["RO"]
    assert not by_name["GAC"].feasible and not by_name["IX"].feasible
    assert any("HFPO-DA" in note for note in by_name["IX"].notes)


def test_missing_water_chemistry_is_called_out():
    rec = selector.evaluate(profile(toc_mg_l=None, sulfate_mg_l=None, nitrate_mg_l=None))
    by_name = {o.technology: o for o in rec.options}
    assert any("TOC not given" in note for note in by_name["GAC"].notes)
    assert any("Sulfate and nitrate not given" in note for note in by_name["IX"].notes)


def test_small_system_ro_is_flagged_against_epa_affordability():
    rec = selector.evaluate(profile(design_flow_mgd=0.049, average_flow_mgd=0.012, population=110))
    ro = next(o for o in rec.options if o.technology == "RO")
    assert ro.affordable is False
    assert any("affordability margin" in note for note in ro.notes)


def test_to_rows_is_flat_and_complete():
    rows = selector.to_rows(selector.evaluate(profile()))
    assert len(rows) == 3
    assert sum(row["preferred"] for row in rows) >= 1
    assert pd.DataFrame(rows)["total_annual"].notna().all()


# ---------------------------------------------------------------- UCMR 5
HEADER = ["PWSID", "PWSName", "Size", "FacilityID", "FacilityName", "FacilityWaterType",
          "SamplePointID", "SamplePointName", "SamplePointType", "AssociatedFacilityID",
          "AssociatedSamplePointID", "CollectionDate", "SampleID", "Contaminant", "MRL", "Units",
          "MethodID", "AnalyticalResultsSign", "AnalyticalResultValue", "SampleEventCode",
          "MonitoringRequirement", "Region", "State", "UCMR1SampleType"]


def _row(pwsid, water, event, contaminant, value):
    sign, text = ("=", str(value)) if value is not None else ("<", "")
    return [pwsid, f"System {pwsid}", "L", "001", "Plant", water, "EP1", "Entry", "EP", "", "",
            "1/1/2024", "S1", contaminant, "0.004", "ug/L", "EPA 533", sign, text, event, "AM",
            "6", "TX", ""]


@pytest.fixture
def ucmr_zip(tmp_path):
    rows = []
    # A: groundwater, PFOA 6 and 4 ng/L -> mean 5.0 (over); PFOS not detected
    for event, pfoa in (("SE1", 0.006), ("SE2", 0.004)):
        rows += [_row("A", "GW", event, "PFOA", pfoa), _row("A", "GW", event, "PFOS", None),
                 _row("A", "GW", event, "lithium", 9.0)]
    # B: groundwater, PFHxS 12 ng/L -> over the printed limit, under the rounded one
    for event in ("SE1", "SE2"):
        rows += [_row("B", "GW", event, "PFHxS", 0.012), _row("B", "GW", event, "PFOA", None)]
    # C: surface water with only two of four events -> not a full set
    for event in ("SE1", "SE2"):
        rows += [_row("C", "SW", event, "PFOS", 0.050)]
    text = "\n".join("\t".join(r) for r in [HEADER] + rows) + "\n"
    path = tmp_path / "ucmr5.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr(ucmr.MEMBER, text.encode("latin-1"))
    return path


def test_ucmr_averages_and_screening(ucmr_zip):
    results = ucmr.read_results(ucmr_zip)
    assert "lithium" not in set(results["Contaminant"])
    points = ucmr.entry_point_averages(results).set_index("PWSID")
    assert points.loc["A", "PFOA"] == pytest.approx(5.0)      # ug/L -> ng/L, mean of events
    assert points.loc["A", "PFOS"] == 0.0                     # non-detects count as zero
    full = ucmr.full_sets(points.reset_index())
    assert set(full["PWSID"]) == {"A", "B"}                   # C lacks two quarterly events

    rounded = ucmr.summarize(full)
    assert rounded["npdwr_2024"]["systems_over"] == 1         # only A
    strict = ucmr.summarize(full, rounding=False)
    assert strict["npdwr_2024"]["systems_over"] == 2          # B's PFHxS 12 > 10
    assert strict["proposed_2026"]["systems_over"] == 1

    drivers = ucmr.treatment_drivers(full)
    assert len(drivers) == 1
    assert drivers.loc[0, "max_removal"] == pytest.approx(1 - 3.2 / 5.0)
    assert drivers.loc[0, "gac_controlling_toc2"] == "PFOA"


def test_example_profile_from_ucmr(ucmr_zip):
    points = ucmr.entry_point_averages(ucmr.read_results(ucmr_zip))
    p = ucmr.example_profile(points, "A", design_flow_mgd=1.0, average_flow_mgd=0.4)
    assert p.pfas == {"PFOA": pytest.approx(5.0)}
    assert p.source_water == "GW"
    with pytest.raises(KeyError):
        ucmr.example_profile(points, "ZZZ", design_flow_mgd=1.0, average_flow_mgd=0.4)
