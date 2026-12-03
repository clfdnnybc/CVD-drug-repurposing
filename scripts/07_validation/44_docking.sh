#!/usr/bin/env bash
# =============================================================================
# 07 Validation | AutoDock Vina docking of candidate-target pairs
# -----------------------------------------------------------------------------
# Purpose : Receptor prep, ligand prep, 8 drug-target pairs.
# Inputs  : PDB structures
# Outputs : Table S16a-c; Fig. 8/S15
# Paper   : Results 3.7
# Origin  : author's original analysis script (new_analyses/dock/run_docking.sh)
# =============================================================================
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "$ROOT/config/paths.sh"

export PATH="${DOCK_ENV:-$HOME/miniconda3/envs/dock}/bin:$PATH"
cd "$(dirname "$0")"
mkdir -p out
# target: pdb:ligand:receptor_tag
run_pair () {
  local drug=$1 pdb=$2 lig=$3 tag=$4
  # Receptor (keep protein ATOM records only)
  if [ ! -f rec_${tag}.pdbqt ]; then
    grep "^ATOM" ${pdb}.pdb > rec_${tag}.pdb
    obabel rec_${tag}.pdb -O rec_${tag}.pdbqt -xr -p 7.4 >/dev/null 2>&1
  fi
  # Pocket center = centroid of the co-crystal ligand
  local ctr=$(python3 - "$pdb" "$lig" <<'PY'
import sys
pdb,lig=sys.argv[1],sys.argv[2]
xs=ys=zs=0.0;n=0
for l in open(pdb+'.pdb'):
    if l.startswith('HETATM') and l[17:20].strip()==lig:
        xs+=float(l[30:38]);ys+=float(l[38:46]);zs+=float(l[46:54]);n+=1
print(f"{xs/n:.2f} {ys/n:.2f} {zs/n:.2f}" if n else "")
PY
)
  [ -z "$ctr" ] && { echo "NO_LIGAND $pdb $lig"; return; }
  # Ligand
  if [ ! -f lig_${drug}.pdbqt ]; then
    curl -s --max-time 60 "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/${drug}/SDF?record_type=3d" -o ${drug}.sdf
    obabel ${drug}.sdf -O lig_${drug}.pdbqt --gen3d -p 7.4 >/dev/null 2>&1
  fi
  set -- $ctr
  vina --receptor rec_${tag}.pdbqt --ligand lig_${drug}.pdbqt \
       --center_x $1 --center_y $2 --center_z $3 \
       --size_x 24 --size_y 24 --size_z 24 --exhaustiveness 16 --num_modes 5 \
       --out out/${drug}_${tag}.pdbqt > out/${drug}_${tag}.log 2>&1
  local aff=$(grep -A3 "^-----+------------" out/${drug}_${tag}.log | tail -1 | awk '{print $2}')
  echo -e "${drug}\t${tag}\t${aff}"
}
echo -e "drug\ttarget\taffinity_kcal"
run_pair estradiol  1ERE EST ESR1
run_pair genistein  1ERE EST ESR1
run_pair vorinostat 4LXZ SHH HDAC2
run_pair sirolimus  1FAP RAP FKBP12
run_pair lovastatin 1HWK 117 HMGCR
run_pair troglitazone 2PRG BRL PPARG
run_pair tretinoin  2LBD REA RARG
run_pair wortmannin 1E7U KWT PIK3CG
