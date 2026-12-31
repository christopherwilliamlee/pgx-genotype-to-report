#!/usr/bin/env python3
"""Writes data/cpic_frequencies.json: CPIC's allele frequencies, by population group.

The caller uses them to decide whether a gene whose altered alleles it cannot read may still be
called (see ABSTAIN_FREQUENCY in pgx/caller.py). Source: the public CPIC API, view
`population_frequency_view`, field `freq_weighted_avg` (the average over the studies CPIC curates,
weighted by the number of subjects). Only the alleles that data/cpic.json defines are kept, and only
those with a frequency; an allele that is missing here has none in CPIC's table, which is not the
same as being rare. Run from the repository root:

    python scripts/fetch_cpic_frequencies.py
"""
import json
import urllib.parse
import urllib.request
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
URL = "https://api.cpicpgx.org/v1/population_frequency_view"


def main() -> None:
    cpic = json.loads((ROOT / "data" / "cpic.json").read_text(encoding="utf-8"))
    genes = sorted({row[0] for row in cpic["definitions"]})
    known = {(row[0], row[1]) for row in cpic["definitions"]}
    query = urllib.parse.urlencode({"genesymbol": f"in.({','.join(genes)})", "limit": 100000})
    request = urllib.request.Request(f"{URL}?{query}", headers={"User-Agent": "curl/8"})  # the API refuses urllib's own
    with urllib.request.urlopen(request, timeout=120) as response:
        rows = json.load(response)
    frequencies: dict[str, dict[str, dict[str, float]]] = {}
    for row in rows:
        value = row["freq_weighted_avg"]
        if value is not None and (row["genesymbol"], row["name"]) in known:
            frequencies.setdefault(row["genesymbol"], {}).setdefault(row["name"], {})[row["population_group"]] = round(value, 8)
    out = {
        "about": {
            "source": URL,
            "field": "freq_weighted_avg",
            "fetched": date.today().isoformat(),
            "note": "Allele frequency by CPIC population group. An allele with no entry has no frequency in CPIC's table.",
        },
        "frequencies": frequencies,
    }
    (ROOT / "data" / "cpic_frequencies.json").write_text(
        json.dumps(out, ensure_ascii=False, separators=(",", ":"), sort_keys=True) + "\n", encoding="utf-8")
    print(f"{sum(len(a) for a in frequencies.values())} alleles of {len(frequencies)} genes")


if __name__ == "__main__":
    main()
