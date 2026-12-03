#!/usr/bin/env python3
""" 07 Validation | Virtual screening of 2,345 drugs against PPARgamma

Purpose : Vina docking of the approved-drug library.
Inputs  : PPARG structure; drug library
Outputs : ranking; TZD enrichment
Paper   : Results 3.7; Fig. S16
Origin  : author's original analysis script (new_analyses/vscreen/run_vs_pparg.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

import os, sys, csv, subprocess, tempfile
from multiprocessing import Pool
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy
RDLogger.DisableLog('rdApp.*')

VINA = VINA
REC  = os.path.join(os.path.join(RESULTS, "07_validation", "docking"), "rec_PPARG.pdbqt")
CX, CY, CZ = "49.72", "-36.98", "19.29"
OUT = os.path.join(RESULTS, "07_validation", "vscreen")
TMP = os.path.join(OUT, "tmp"); os.makedirs(TMP, exist_ok=True)

def prep(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None
    m = Chem.AddHs(m)
    p = AllChem.ETKDGv3(); p.randomSeed = 0xf00d
    if AllChem.EmbedMolecule(m, p) != 0: return None
    try: AllChem.MMFFOptimizeMolecule(m, maxIters=200)
    except Exception: pass
    prep = MoleculePreparation()
    setups = prep.prepare(m)
    if not setups: return None
    s, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    return s if ok else None

def work(row):
    cid, name, smi = row
    try:
        try:
            lig = prep(smi)
        except Exception as e:
            return (cid, name, "", "prep_err:" + type(e).__name__)
        if not lig: return (cid, name, "", "prep_fail")
        lp = os.path.join(TMP, cid + ".pdbqt")
        open(lp, "w").write(lig)
        r = subprocess.run([VINA, "--receptor", REC, "--ligand", lp,
                            "--center_x", CX, "--center_y", CY, "--center_z", CZ,
                            "--size_x", "24", "--size_y", "24", "--size_z", "24",
                            "--exhaustiveness", "8", "--num_modes", "1"],
                           capture_output=True, text=True, timeout=900)
        aff = ""
        for line in r.stdout.splitlines():
            t = line.split()
            if len(t) == 4 and t[0] == "1":
                aff = t[1]; break
        os.remove(lp)
        return (cid, name, aff, "ok" if aff else "dock_fail")
    except Exception as e:
        return (cid, name, "", "err:" + type(e).__name__)

if __name__ == "__main__":
    rows = []
    with open(os.path.join(OUT, "library.tsv")) as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 3 and p[2]: rows.append((p[0], p[1], p[2]))
    print("library:", len(rows), flush=True)
    # ---- resume support: keep only rows that already have a docking score ----
    RES = os.path.join(OUT, "vs_pparg_results.tsv")
    done = set()
    if os.path.exists(RES):
        with open(RES) as f:
            next(f, None)
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3 and p[2] not in ("", "NA"):
                    done.add(p[0])
        print("resume: already docked", len(done), flush=True)
    rows = [r for r in rows if r[0] not in done]
    print("to dock:", len(rows), flush=True)
    mode = "a" if done else "w"
    with open(RES, mode, newline="") as f:
        w = csv.writer(f, delimiter="\t")
        if not done: w.writerow(["chembl_id","name","affinity","status"])
        with Pool(int(os.environ.get("VS_WORKERS", "12"))) as pool:
            for i, res in enumerate(pool.imap_unordered(work, rows, chunksize=10), 1):
                w.writerow(res); f.flush()
                if i % 100 == 0: print(f"  {i}/{len(rows)}", flush=True)
    print("DONE", flush=True)
