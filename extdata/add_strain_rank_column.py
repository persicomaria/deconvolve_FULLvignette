#!/usr/bin/env python3
"""
Add the column "successful strain level assignement" to Sheet2 of
wirbelCohort_fromSpeLevel2Strains_Matches_NoMatch_PartialMatch_WithAGORA773_uniprotProteomes_NCBItaxonIDs.xlsx

For each row, the NCBI taxon ID is taken from the "NCBI taxonomy URL" column (E).
The rank is fetched from NCBI E-utilities (esummary, db=taxonomy) in a single request.
  rank == "strain"  -> yes
  any other rank    -> no   (the rank found is written in the next column, e.g. "species")

Usage:
    pip install openpyxl requests
    python add_strain_rank_column.py <input.xlsx> [output.xlsx]
If output is omitted, the input file is overwritten.
"""
import re
import sys

import openpyxl
import requests
from openpyxl.styles import Font

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
SHEET = "Sheet2"
URL_COL = 5          # E: NCBI taxonomy URL
HEADER_LABELS = ("partialMatch", "noMatch")


def fetch_ranks(taxids):
    """Return {taxid: (rank, scientific name)} for all taxids in one POST request."""
    r = requests.post(EUTILS, data={"db": "taxonomy", "id": ",".join(taxids), "retmode": "json"}, timeout=60)
    r.raise_for_status()
    res = r.json()["result"]
    out = {}
    for t in res.get("uids", []):
        e = res[t]
        out[t] = ((e.get("rank") or "").strip() or "no rank", e.get("scientificname", ""))
    return out


def main(inp, outp):
    wb = openpyxl.load_workbook(inp)
    ws = wb[SHEET]
    last = ws.max_column
    # place the new columns after the existing ones, unless they already exist
    col_ok = col_rank = None
    for c in range(1, last + 1):
        if ws.cell(1, c).value == "successful strain level assignement":
            col_ok, col_rank = c, c + 1
    if col_ok is None:
        col_ok, col_rank = last + 1, last + 2

    rows = {}
    for r in range(1, ws.max_row + 1):
        url = ws.cell(r, URL_COL).value
        m = re.search(r"/taxonomy/(\d+)", str(url or ""))
        if m:
            rows[r] = m.group(1)

    ranks = fetch_ranks(sorted(set(rows.values()), key=int))

    base = ws["A2"].font
    bold = Font(name=base.name, size=base.sz, bold=True)
    red = Font(name=base.name, size=base.sz, color="C00000")
    for r in range(1, ws.max_row + 1):
        if ws.cell(r, 1).value in HEADER_LABELS:
            ws.cell(r, col_ok, "successful strain level assignement").font = bold
            ws.cell(r, col_rank, "NCBI rank (scientific name)").font = bold

    n_yes = n_no = 0
    for r, tx in rows.items():
        rank, name = ranks.get(tx, ("not found at NCBI", ""))
        ok = "yes" if rank.lower() == "strain" else "no"
        ws.cell(r, col_ok, ok)
        if ok == "no":
            ws.cell(r, col_ok).font = red
        ws.cell(r, col_rank, f"{rank} ({name})" if name else rank)
        n_yes += ok == "yes"
        n_no += ok == "no"
        print(f"{ws.cell(r, 1).value:45s} {tx:>9s}  {rank:12s} {name}  -> {ok}")

    ws.column_dimensions[openpyxl.utils.get_column_letter(col_ok)].width = 22
    ws.column_dimensions[openpyxl.utils.get_column_letter(col_rank)].width = 55
    wb.save(outp)
    print(f"\n{n_yes} yes, {n_no} no  -> saved {outp}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else sys.argv[1])
