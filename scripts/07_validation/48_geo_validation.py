#!/usr/bin/env python3
""" 07 Validation | GEO-based reversal validation (negative)

Purpose : Independent expression signatures; all 11 candidates fell within background.
Inputs  : GEO datasets
Outputs : negative result - not reported in the paper
Paper   : Discussion (not reported)
Origin  : author's original analysis script (new_analyses/geo/geo_reversal.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

"""Reverse the GSE43292 plaque signature with LINCS L1000 signatures.

For each of the 11 candidates (and a random background of other compounds) the
mean MODZ z-score vector across its L1000 signatures is correlated with the
paired t-statistic vector of the plaque-versus-intact comparison.
"""
import os, csv, random
import numpy as np
import h5py

D    = os.path.join(RESULTS, "07_validation", "geo")
GCTX = LINCS_GCTX
MAP  = LINCS_SIG_MAP
GINFO = LINCS_GENE_INFO

DRUGS = ["sirolimus", "tretinoin", "vorinostat", "curcumin", "lovastatin",
         "genistein", "estradiol", "wortmannin", "troglitazone",
         "daunorubicin", "sulforaphane"]

# ---------- signature -> drug ----------
sig2drug = {}
with open(MAP) as f:
    next(f)
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[2]:
            sig2drug[p[0]] = p[2].lower()
print("signatures:", len(sig2drug))

# ---------- gene id -> symbol ----------
ent2sym = {}
with open(GINFO) as f:
    next(f)
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            ent2sym[p[0]] = p[1]
print("genes:", len(ent2sym))

# ---------- GEO signature ----------
geo = {}
with open(os.path.join(D, "GSE43292_disease_signature.csv")) as f:
    next(f)
    for line in f:
        p = line.rstrip("\n").split(",")
        try:
            geo[p[0]] = float(p[1])
        except ValueError:
            pass
print("GEO genes:", len(geo))

with h5py.File(GCTX, "r") as h:
    col_ids = [c.decode() if isinstance(c, bytes) else c for c in h["0/META/COL/id"][:]]
    row_ids = [c.decode() if isinstance(c, bytes) else c for c in h["0/META/ROW/id"][:]]
    mat = h["0/DATA/0/matrix"]
    print("matrix:", mat.shape)

    idx_of = {s: i for i, s in enumerate(col_ids)}
    sym = [ent2sym.get(r, "") for r in row_ids]
    keep = np.array([i for i, s in enumerate(sym) if s in geo], dtype=int)
    gvec = np.array([geo[sym[i]] for i in keep], dtype=float)
    print("shared genes:", len(keep))

    def drug_vector(sigs):
        cols = [idx_of[s] for s in sigs if s in idx_of]
        if not cols:
            return None
        acc = np.zeros(len(row_ids), dtype=np.float64)
        for c in cols:
            acc += mat[c, :]
        return acc / len(cols)

    # candidate drugs
    out = []
    by_drug = {}
    for s, d in sig2drug.items():
        by_drug.setdefault(d, []).append(s)
    for d in DRUGS:
        v = drug_vector(by_drug.get(d, []))
        if v is None:
            out.append([d, "", np.nan, np.nan])
            continue
        r = np.corrcoef(v[keep], gvec)[0, 1]
        out.append([d, len(by_drug[d]), r, np.nan])
        print(f"{d}: n_sig={len(by_drug[d])} r={r:.3f}", flush=True)

    # background: 300 random compounds
    names = [d for d in by_drug if d not in DRUGS and len(by_drug[d]) >= 5]
    random.seed(42)
    bg = random.sample(names, 300)
    bgr = []
    for d in bg:
        v = drug_vector(by_drug[d])
        bgr.append(np.corrcoef(v[keep], gvec)[0, 1])
    bgr = np.array(bgr)
    print(f"background: n={len(bgr)} mean={bgr.mean():.3f} sd={bgr.std():.3f}")

for row in out:
    r = row[2]
    row[3] = float((bgr < r).mean()) if r == r else np.nan   # percentile vs background

with open(os.path.join(D, "GEO_reversal_scores.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["drug", "n_signatures", "pearson_r_with_plaque_signature", "percentile_vs_background"])
    for row in out:
        w.writerow([row[0], row[1],
                    "" if row[2] != row[2] else round(row[2], 4),
                    "" if row[3] != row[3] else round(row[3], 3)])
np.save(os.path.join(D, "background_r.npy"), bgr)
print("saved")
