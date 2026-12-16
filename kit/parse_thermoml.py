"""Extrae TODOS los datos de compuestos PUROS del archivo ThermoML (NIST, v2020-09-30) a una tabla plana.
Columnas: doi, year, inchikey, inchi, name, formula, prop, prop_phase, phases, T_K, P_kPa, value, uncert"""
import sqlite3, zlib, sys, csv, gzip, collections
import xml.etree.ElementTree as ET
DB = sys.argv[1]; OUT = sys.argv[2]
NS = '{http://www.iupac.org/namespaces/ThermoML}'
def strip(el):
    for e in el.iter():
        if isinstance(e.tag, str) and e.tag.startswith(NS): e.tag = e.tag[len(NS):]
    return el
def ftxt(el, path):
    x = el.find(path); return x.text.strip() if x is not None and x.text else None
con = sqlite3.connect(DB); n = 0; rows = 0; props = collections.Counter(); bad = 0
with gzip.open(OUT, 'wt', newline='') as fo:
    w = csv.writer(fo); w.writerow(['doi', 'year', 'inchikey', 'inchi', 'name', 'formula', 'prop', 'prop_phase', 'phases', 'T_K', 'P_kPa', 'value', 'uncert'])
    for doi, xz in con.execute('select doi, xml_zlib from documents'):
        n += 1
        try: root = strip(ET.fromstring(zlib.decompress(xz)))
        except Exception: bad += 1; continue
        year = ftxt(root, 'Citation/yrPubYr')
        comps = {}
        for c in root.findall('Compound'):
            comps[ftxt(c, 'RegNum/nOrgNum')] = (ftxt(c, 'sStandardInChIKey'), ftxt(c, 'sStandardInChI'), ftxt(c, 'sCommonName'), ftxt(c, 'sFormulaMolec'))
        for blk in root.findall('PureOrMixtureData'):
            cs = blk.findall('Component')
            if len(cs) != 1: continue
            cid = comps.get(ftxt(cs[0], 'RegNum/nOrgNum'), (None,) * 4)
            phases = ';'.join(p.text for p in blk.findall('PhaseID/ePhase') if p.text)
            pdef = {}
            for p in blk.findall('Property'):
                name = None
                for e in p.iter():
                    if e.tag == 'ePropName' and e.text: name = e.text.strip(); break
                pdef[ftxt(p, 'nPropNumber')] = (name, ftxt(p, 'PropPhaseID/ePropPhase'))
            vdef = {}
            for v in blk.findall('Variable'):
                vt = v.find('VariableID/VariableType'); typ = None
                if vt is not None and len(vt): typ = (vt[0].text or '').strip()
                vdef[ftxt(v, 'nVarNumber')] = typ
            cT = cP = None
            for c in blk.findall('Constraint'):
                ct = c.find('ConstraintID/ConstraintType'); typ = (ct[0].text or '') if ct is not None and len(ct) else ''
                val = ftxt(c, 'nConstraintValue')
                if typ.startswith('Temperature, K'): cT = val
                elif typ.startswith('Pressure, kPa'): cP = val
            for nv in blk.findall('NumValues'):
                T, P = cT, cP
                for vv in nv.findall('VariableValue'):
                    typ = vdef.get(ftxt(vv, 'nVarNumber')) or ''
                    if typ.startswith('Temperature, K'): T = ftxt(vv, 'nVarValue')
                    elif typ.startswith('Pressure, kPa'): P = ftxt(vv, 'nVarValue')
                for pv in nv.findall('PropertyValue'):
                    nm, ph = pdef.get(ftxt(pv, 'nPropNumber'), (None, None))
                    if nm is None: continue
                    u = ftxt(pv, 'CombinedUncertainty/nCombExpandUncertValue') or ftxt(pv, 'PropUncertainty/nExpandUncertValue')
                    w.writerow([doi, year, *cid, nm, ph, phases, T, P, ftxt(pv, 'nPropValue'), u]); rows += 1; props[nm] += 1
        if n % 1000 == 0: print(f"{n} documentos, {rows} filas", flush=True)
print(f"TOTAL: {n} documentos ({bad} ilegibles), {rows} datos de compuestos puros")
print("\nPropiedades más frecuentes (compuestos puros):")
for k, v in props.most_common(40): print(f"  {v:8d}  {k}")
print("FIN")
