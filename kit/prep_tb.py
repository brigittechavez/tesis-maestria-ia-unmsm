"""Puntos de ebullicion normal (Yaws, paquete chemicals) -> filas de presion de vapor (101.325 kPa a Tb) con estructura molecular."""
import pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
import chemicals.phase_change as pc
from chemicals.identifiers import search_chemical
from rdkit import Chem, RDLogger; RDLogger.DisableLog('rdApp.*')
df = pc.Tb_data_Yaws; rows = []; n = 0
for cas, r in df.iterrows():
    n += 1
    try:
        Tb = float(r['Tb']); smi = search_chemical(cas).smiles; m = Chem.MolFromSmiles(smi)
        if m is None or not np.isfinite(Tb) or '.' in smi: continue
        rows.append(dict(cas=cas, inchikey=Chem.MolToInchiKey(m), smiles=Chem.MolToSmiles(m), T_K=Tb))
    except Exception: pass
    if n % 2000 == 0: print(n, len(rows), flush=True)
out = pd.DataFrame(rows).drop_duplicates('inchikey'); out.to_csv('tb_yaws.csv', index=False)
print(f"puntos de ebullicion con estructura: {len(out)} de {n}")
