"""Extract the Appendix A cost-equation tables from EPA 815-R-24-012 into a CSV.

Source: U.S. EPA (2024), "Technologies and Costs for Removing Per- and
Polyfluoroalkyl Substances (PFAS) from Drinking Water", EPA 815-R-24-012,
https://www.epa.gov/system/files/documents/2024-04/2024-pfas-tech-cost_final-508.pdf

    pip install pymupdf
    python tools/extract_epa_cost_equations.py path/to/2024-pfas-tech-cost_final-508.pdf

The output, src/pfasselect/data/epa_wbs_cost_equations.csv, is committed to the
repository, so this script only needs to be run again if EPA revises the report.

Each table row gives the coefficients of one cost curve. Rows are read as a
stream of tokens because the PDF text layer breaks table cells across lines.
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "src" / "pfasselect" / "data" / "epa_wbs_cost_equations.csv"
FIELDS = ["technology", "source_water", "size", "cost_level", "design", "bed_volumes",
          "spent_media", "cost_type", "useful_life_years"] + [f"c{i}" for i in range(1, 11)]
SECTIONS = {"A.1": "GAC", "A.2": "IX", "A.3": "RO"}
NUMBER = re.compile(r"^-?\d+(\.\d+)?([eE][-+]?\d+)?$")


def appendix_tokens(pdf_path: str) -> dict[str, list[str]]:
    import pymupdf

    text = "\n".join(page.get_text() for page in pymupdf.open(pdf_path))
    # rindex: the first occurrence of each heading is the table of contents
    start = text.rindex("A.1 Capital and Annual O&M Cost Equation Parameters for GAC")
    end = text.rindex("A.4 Capital and Annual O&M Cost Equation Parameters for POU RO")
    body = text[start:end]
    cuts = [body.rindex(f"{key} Capital and Annual O&M") for key in SECTIONS] + [len(body)]
    return {tech: body[cuts[i]:cuts[i + 1]].split()
            for i, tech in enumerate(SECTIONS.values())}


def parse(tokens: list[str], technology: str) -> list[dict]:
    rows, i, n = [], 0, len(tokens)
    while i < n:
        if tokens[i] not in ("GW", "SW") or i + 2 >= n or tokens[i + 1] not in ("Small", "Medium", "Large"):
            i += 1
            continue
        row = dict.fromkeys(FIELDS, "")
        row.update(technology=technology, source_water=tokens[i], size=tokens[i + 1],
                   cost_level=tokens[i + 2])
        i += 3
        if technology == "GAC":
            row["design"] = tokens[i]
            i += 1
        if technology in ("GAC", "IX"):
            row["bed_volumes"], row["spent_media"] = tokens[i], tokens[i + 1]
            i += 2
        if tokens[i] == "Total" and tokens[i + 1] == "Capital":
            row["cost_type"] = "capital"
        elif tokens[i] == "Annual" and tokens[i + 1] == "O&M":
            row["cost_type"] = "om"
        else:
            raise ValueError(f"unexpected cost type near token {i}: {tokens[i:i + 3]}")
        i += 2
        numbers = []
        while i < n and NUMBER.match(tokens[i]) and len(numbers) < 11:
            numbers.append(tokens[i])
            i += 1
        if len(numbers) == 11:
            row["useful_life_years"], coefficients = numbers[0], numbers[1:]
        elif len(numbers) == 10:
            coefficients = numbers
        else:
            raise ValueError(f"row has {len(numbers)} numbers: {row}")
        for k, value in enumerate(coefficients, start=1):
            row[f"c{k}"] = value
        rows.append(row)
    return rows


def main(pdf_path: str) -> None:
    rows = []
    for technology, tokens in appendix_tokens(pdf_path).items():
        parsed = parse(tokens, technology)
        print(f"{technology}: {len(parsed)} equations")
        rows.extend(parsed)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} rows to {OUT}")


if __name__ == "__main__":
    main(sys.argv[1])
