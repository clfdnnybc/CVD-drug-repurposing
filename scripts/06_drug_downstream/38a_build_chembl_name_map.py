#!/usr/bin/env python3
"""
Build the ChEMBL molecule-name -> InChIKey map used by 38_indication_stratification.R.

Why this file exists
    In the LINCS pert_info table the InChIKey of several compounds differs from
    the ChEMBL one in the stereochemistry block only (same connectivity block),
    e.g. sirolimus (LINCS QFJCIRLUMZQUOT-DENUVPQMSA-N vs ChEMBL
    QFJCIRLUMZQUOT-HPLJOQBZSA-N). An exact InChIKey join therefore misses their
    ChEMBL indications. The R script falls back to matching the compound name
    against this table.

Output columns: norm_name, chembl_id, pref_name, inchi_key, n_indications
    norm_name = lower-cased pref_name with runs of space/hyphen collapsed to '-'

Usage
    python3 38a_build_chembl_name_map.py <chembl_37.db> <out.csv>
"""

import csv
import re
import sqlite3
import sys

QUERY = """
SELECT md.chembl_id, md.pref_name, cs.standard_inchi_key, COUNT(di.drugind_id)
FROM molecule_dictionary md
JOIN compound_structures cs ON cs.molregno = md.molregno
JOIN drug_indication di     ON di.molregno = md.molregno
WHERE md.pref_name IS NOT NULL
GROUP BY md.molregno
"""


def norm(s: str) -> str:
    return re.sub(r"[ -]+", "-", s.strip().lower())


def main():
    db, out = sys.argv[1], sys.argv[2]
    con = sqlite3.connect(db)
    rows = con.execute(QUERY).fetchall()
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["norm_name", "chembl_id", "pref_name", "inchi_key", "n_indications"])
        for cid, pref, ik, n in rows:
            w.writerow([norm(pref), cid, pref, ik, n])
    print(f"{len(rows)} molecules -> {out}")


if __name__ == "__main__":
    main()
