#!/usr/bin/env python3
"""Build the human-genes tables from HGNC's complete set of approved human gene symbols.

Standard library only. Usage: python3 scripts/build.py [local copy of hgnc_complete_set.txt]
"""
import csv, io, re, sys, time, urllib.request
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
UA = "DataHub (+https://datahub.io)"

# source column -> our column (the source has 53; identifiers owned by third parties with narrower terms are left out)
COLS = {
    "hgnc_id": "hgnc_id", "symbol": "symbol", "name": "name", "locus_group": "locus_group", "locus_type": "locus_type",
    "location": "location", "prev_symbol": "previous_symbols", "alias_symbol": "alias_symbols",
    "date_approved_reserved": "date_approved", "date_symbol_changed": "date_symbol_changed",
    "entrez_id": "ncbi_gene_id", "ensembl_gene_id": "ensembl_gene_id", "uniprot_ids": "uniprot_ids",
}
OUT = ["hgnc_id", "symbol", "name", "locus_group", "locus_type", "chromosome", "location", "previous_symbols",
       "alias_symbols", "date_approved", "date_symbol_changed", "ncbi_gene_id", "ensembl_gene_id", "uniprot_ids"]
GROUPS = {"protein-coding gene": "protein_coding", "non-coding RNA": "non_coding_rna", "pseudogene": "pseudogene", "other": "other"}

# Length in bases on the GRCh38.p14 reference: https://www.ncbi.nlm.nih.gov/grc/human/data (MT: RefSeq NC_012920.1)
LENGTH = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555, "5": 181538259, "6": 170805979, "7": 159345973,
    "8": 145138636, "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309, "13": 114364328, "14": 107043718,
    "15": 101991189, "16": 90338345, "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167, "21": 46709983,
    "22": 50818468, "X": 156040895, "Y": 57227415, "MT": 16569,
}

# A symbol a spreadsheet reads as a date: a month's name or short form, then a day number. MARC counts: HGNC lists MARC1 and
# MARC2 among the symbols it changed for this reason (https://blog.genenames.org/newsletters/2020/08/28/Summer_newsletter/)
DATE_LIKE = re.compile(r"(JAN(UARY)?|FEB(RUARY)?|MAR(CH?)?|APR(IL)?|MAY|JUNE?|JULY?|AUG(UST)?|SEPT?(EMBER)?|OCT(OBER)?"
                       r"|NOV(EMBER)?|DEC(EMBER)?)([1-9]|[12][0-9]|3[01])", re.I)


def fetch():
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).read_text(encoding="utf-8")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(URL, headers={"User-Agent": UA}), timeout=120) as r:
                return r.read().decode("utf-8")
        except urllib.error.HTTPError:
            raise                      # a refusal is an answer: do not retry
        except OSError:
            if attempt == 4:
                raise
            time.sleep(10 * (attempt + 1))


def chromosome(location):
    """Chromosome from the band, e.g. 2q34 -> 2. Blank where HGNC gives none."""
    if location == "mitochondria":
        return "MT"
    if re.match(r"X.* and Y", location):
        return "X and Y"
    m = re.match(r"(\d{1,2}|X|Y)(?=[pqc]| |$)", location)
    if m:
        assert m[1] in LENGTH, location
        return m[1]
    assert location in ("", "unplaced", "reserved", "not on reference assembly"), f"new kind of location: {location!r}"
    return ""


def write(name, header, rows):
    with open(ROOT / "data" / name, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=header, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    reader = csv.DictReader(io.StringIO(fetch(), newline=""), delimiter="\t")
    missing = (set(COLS) | {"status"}) - set(reader.fieldnames)
    assert not missing, f"columns gone from the source: {missing}"
    genes = []
    for r in reader:
        assert r["status"] == "Approved", r["hgnc_id"]
        g = {new: " ".join(r[old].split()) for old, new in COLS.items()}
        g["chromosome"] = chromosome(g["location"])
        assert re.fullmatch(r"HGNC:\d+", g["hgnc_id"]) and g["symbol"] and g["name"], g
        assert g["locus_group"] in GROUPS, g["locus_group"]
        assert re.fullmatch(r"(19|20)\d\d-\d\d-\d\d", g["date_approved"]), g
        assert re.fullmatch(r"((19|20)\d\d-\d\d-\d\d)?", g["date_symbol_changed"]), g
        genes.append(g)
    assert len(genes) >= 44000, len(genes)
    for key in ("hgnc_id", "symbol"):
        assert len({g[key] for g in genes}) == len(genes), f"{key} repeats"
    genes.sort(key=lambda g: int(g["hgnc_id"][5:]))
    protein = sum(g["locus_group"] == "protein-coding gene" for g in genes)
    assert 18500 <= protein <= 20500, protein
    write("genes.csv", OUT, genes)

    # Genes per chromosome. A gene on both X and Y is counted on each.
    count = Counter()
    for g in genes:
        for c in {"X and Y": ["X", "Y"], "": ["Not placed"]}.get(g["chromosome"], [g["chromosome"]]):
            count[c, GROUPS[g["locus_group"]]] += 1
    rows = []
    for c in [*LENGTH, "Not placed"]:
        r = {"chromosome": c, "length_bases": LENGTH.get(c, ""), **{k: count[c, k] for k in GROUPS.values()}}
        r["total"] = sum(count[c, k] for k in GROUPS.values())
        r["protein_coding_per_million_bases"] = f"{count[c, 'protein_coding'] / LENGTH[c] * 1e6:.2f}" if c in LENGTH else ""
        rows.append(r)
    both = sum(g["chromosome"] == "X and Y" for g in genes)
    assert sum(r["total"] for r in rows) == len(genes) + both
    assert next(r for r in rows if r["chromosome"] == "MT")["protein_coding"] == 13
    write("genes-by-chromosome.csv", list(rows[0]), rows)

    # Approvals by year
    year = Counter((g["date_approved"][:4], g["locus_group"]) for g in genes)
    years = sorted({y for y, _ in year})
    assert years[0] == "1986" and len(years) == int(years[-1]) - 1986 + 1
    write("approvals-by-year.csv", ["year", "locus_group", "genes"],
          [{"year": y, "locus_group": k, "genes": year[y, k]} for y in years for k in GROUPS])

    # Genes whose earlier symbol reads as a date. HGNC replaced these in 2019; two short-lived older ones are left out:
    # SEP3 (SEPTIN3, already SEPT3 by then) and FEB3 (a seizure locus later merged into SCN1A).
    # So had SEPT13: it was already SEPT7P2 by 2015, and became SEPTIN7P2 in 2019.
    renamed = [{"old_symbol": s, "symbol": g["symbol"], "hgnc_id": g["hgnc_id"], "name": g["name"], "date_symbol_changed": g["date_symbol_changed"]}
               for g in genes for s in g["previous_symbols"].split("|")
               if DATE_LIKE.fullmatch(s) and s not in ("SEP3", "FEB3", "SEPT13")]
    renamed.sort(key=lambda r: (re.sub(r"\d", "", r["old_symbol"]), int(re.sub(r"\D", "", r["old_symbol"]))))
    assert len({r["hgnc_id"] for r in renamed}) == len(renamed) >= 27, len(renamed)
    still = [g["symbol"] for g in genes if DATE_LIKE.fullmatch(g["symbol"])]
    assert not still, f"an approved symbol reads as a date: {still}"
    write("date-like-symbols.csv", list(renamed[0]), renamed)

    print(f"{len(genes)} genes, {protein} protein-coding, {sum(bool(g['previous_symbols']) for g in genes)} with an earlier symbol, "
          f"{both} on both X and Y, {len(renamed)} date-like symbols replaced, latest approval {max(g['date_approved'] for g in genes)}")


if __name__ == "__main__":
    main()
