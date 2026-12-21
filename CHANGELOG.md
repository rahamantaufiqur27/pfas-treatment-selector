# Changelog

All notable changes to this project are recorded in this file. The format
follows Keep a Changelog.

## [Unreleased]

### Added

- `examples/quickstart.py`: a runnable, offline example covering screening,
  bed life, cost estimation, the full comparison and entry-point screening.
- `tests/test_examples.py`: a test that runs the example.
- `docs/METHODS.md`: a methods note with formulas, constants, assumptions
  and known failure modes.
- `CHANGELOG.md`.
- A "More" section in the README linking to the files above.

## [0.1.0] - 2026-12-20

Initial release.

### Added

- `pfasselect.regs`: compliance screening against two regulatory scenarios
  (`npdwr_2024` and `proposed_2026`), including the Hazard Index and the
  required removal for each compound.
- `pfasselect.bedlife`: GAC and ion exchange bed life from EPA's published
  regressions, and the media changeout interval.
- `pfasselect.cost`: capital, O&M and annualized cost of GAC, ion exchange
  and reverse osmosis from the 2,592 EPA cost equations shipped as
  `src/pfasselect/data/epa_wbs_cost_equations.csv`.
- `pfasselect.selector`: comparison and ranking of the three technologies
  for one entry point, with caveats attached to each option.
- `pfasselect.ucmr`: screening of EPA's UCMR 5 occurrence data, and the
  `pfasselect` command line interface (`evaluate` and `national`).
- Tests, the `experiments/run_all.py` script with its stored results and
  figures, and the tool that extracts the cost equations from EPA's PDF.
