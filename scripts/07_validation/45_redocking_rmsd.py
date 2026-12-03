#!/usr/bin/env python3
""" 07 Validation | Re-docking validation (heavy-atom RMSD)

Purpose : Compare top pose with the crystallographic pose.
Inputs  : docked poses; crystal ligands
Outputs : RMSD per target; 5/7 pass
Paper   : Results 3.7; Table S16b
Origin  : author's original analysis script (new_analyses/dock/redock.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

import os, subprocess, sys
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign
RDLogger.DisableLog('rdApp.*')
VINA=VINA
OB=OBABEL
D=os.path.dirname(os.path.abspath(__file__))

TARGETS=[("1ERE","EST","ESR1"),("4LXZ","SHH","HDAC2"),("1FAP","RAP","FKBP12"),
         ("1HWK","117","HMGCR"),("2PRG","BRL","PPARG"),("2LBD","REA","RARG"),
         ("1E7U","KWT","PIK3CG")]

def center(pdb,lig):
    seen=None; xs=ys=zs=0.0; n=0
    for l in open(os.path.join(D,pdb+".pdb")):
        if l.startswith("HETATM") and l[17:20].strip()==lig:
            k=(l[21],l[22:27])
            if seen is None: seen=k
            if k!=seen: continue
            xs+=float(l[30:38]); ys+=float(l[38:46]); zs+=float(l[46:54]); n+=1
    return (xs/n, ys/n, zs/n)

def rmsd(pdb,lig,tag):
    # 1. Extract the crystal ligand
    seen=None; out=[]
    for l in open(os.path.join(D,pdb+".pdb")):
        if l.startswith("HETATM") and l[17:20].strip()==lig:
            k=(l[21],l[22:27])
            if seen is None: seen=k
            if k==seen: out.append(l)
    cp=os.path.join(D,"crystal_%s.pdb"%tag); open(cp,"w").writelines(out)
    csdf=os.path.join(D,"crystal_%s.sdf"%tag)
    subprocess.run([OB,cp,"-O",csdf],capture_output=True)
    ref=Chem.MolFromMolFile(csdf, removeHs=True, sanitize=False)
    if ref is None: return None,None
    # 2. Prepare the ligand from the crystal SDF with meeko (keep coordinates)
    ligp=os.path.join(D,"crystal_%s.pdbqt"%tag)
    r=subprocess.run([PYTHON,"-c",
        f"from rdkit import Chem;from meeko import MoleculePreparation,PDBQTWriterLegacy;"
        f"m=Chem.MolFromMolFile('{csdf}',removeHs=False);m=Chem.AddHs(m);"
        f"s=MoleculePreparation().prepare(m)[0];t,ok,e=PDBQTWriterLegacy.write_string(s);"
        f"open('{ligp}','w').write(t)"],capture_output=True)
    if not os.path.exists(ligp) or os.path.getsize(ligp)==0: return "prep_fail",None
    # 3. Docking
    c=center(pdb,lig)
    outp=os.path.join(D,"out","redock_%s.pdbqt"%tag)
    v=subprocess.run([VINA,"--receptor",os.path.join(D,"rec_%s.pdbqt"%tag),
        "--ligand",ligp,"--center_x",f"{c[0]:.2f}","--center_y",f"{c[1]:.2f}","--center_z",f"{c[2]:.2f}",
        "--size_x","24","--size_y","24","--size_z","24","--exhaustiveness","16","--num_modes","5",
        "--out",outp],capture_output=True,text=True,timeout=1800)
    if not os.path.exists(outp): return "dock_fail",None
    # 4. Take the first model
    txt=open(outp).read().split("ENDMDL")[0]+"ENDMDL\n"
    m1=os.path.join(D,"out","redock_%s_m1.pdbqt"%tag); open(m1,"w").write(txt)
    dsdf=os.path.join(D,"out","redock_%s_m1.sdf"%tag)
    subprocess.run([OB,m1,"-O",dsdf],capture_output=True)
    prb=Chem.MolFromMolFile(dsdf, removeHs=True, sanitize=False)
    if prb is None: return "parse_fail",None
    try:
        val=rdMolAlign.GetBestRMS(prb, ref)
    except Exception as e:
        val=float("nan")
    aff=[l.split()[1] for l in v.stdout.splitlines() if l.strip().startswith("1 ") and len(l.split())==4]
    return round(val,2), (aff[0] if aff else "")

if __name__=="__main__":
    os.makedirs(os.path.join(D,"out"),exist_ok=True)
    print("target\tpdb\trmsd_A\taffinity")
    for pdb,lig,tag in TARGETS:
        try:
            v,a=rmsd(pdb,lig,tag)
            print(f"{tag}\t{pdb}\t{v}\t{a}",flush=True)
        except Exception as e:
            print(f"{tag}\t{pdb}\tERR:{type(e).__name__}\t",flush=True)
