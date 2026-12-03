# C3 · Especificidad celular en el atlas de ratón (Zeisel 2018, CELLxGENE) para la réplica/desempate (decisión post hoc).
# Parámetros de implementación (fijados antes de ver los resultados del ratón):
#  - Nivel: prefijo del clúster de Zeisel (p. ej. MGL1-3 → MGL; TEGLU1-24 → TEGLU), ≈ nivel de "supercluster" comparable a Siletti.
#  - Solo SNC: se excluyen grupos del sistema nervioso periférico/entérico y grupos con < 100 células.
#  - Genes: solo ortólogos ratón-humano 1:1 (MGI HOM_MouseHumanSequence.rpt), traducidos al símbolo humano.
#  - Igual que Siletti/Emani: suma de conteos por grupo → CPM → especificidad = CPM / suma entre grupos → top 10 %.
# Uso: python -P especificidad_raton.py "<datos_crudos>" "<herramientas>"
import os, sys, re
import numpy as np, pandas as pd, h5py
sys.stdout.reconfigure(encoding="utf-8")
D, H = sys.argv[1], sys.argv[2]
UNIR = sys.argv[3:] == ["mglpvm"]  # sensibilidad post hoc (2026-12-02): MGL + PVM en un solo grupo, como Siletti/Emani
PRE = "raton_mglpvm" if UNIR else "raton"
A = os.path.join(D, "atlas", "raton"); OUT = os.path.join(D, "especificidad")
res = []
def chk(cod, ok, msg, aviso=False): res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))
SNP = {"ENTG", "ENT", "ENMFB", "PSNP", "PSPEP", "PSNF", "SATG", "SYNOR", "SYCHO", "SCHW"}  # periférico / entérico

# ---------- Ortólogos 1:1 ----------
m = pd.read_csv(os.path.join(A, "HOM_MouseHumanSequence.rpt"), sep="\t", dtype=str)
m.columns = [c.upper() for c in m.columns]
org = m["COMMON ORGANISM NAME"].str.lower()
m["SP"] = np.where(org.str.startswith("mouse"), "m", np.where(org == "human", "h", "x"))
n = m.groupby(["DB CLASS KEY", "SP"]).size().unstack(fill_value=0)
uno = n.index[(n.get("m", 0) == 1) & (n.get("h", 0) == 1)]
mm = m[m["DB CLASS KEY"].isin(uno)]
orto = dict(zip(mm[mm["SP"] == "m"].set_index("DB CLASS KEY").loc[uno, "SYMBOL"], mm[mm["SP"] == "h"].set_index("DB CLASS KEY").loc[uno, "SYMBOL"]))
chk("O-1a1", len(orto) > 15000, f"ortólogos ratón-humano 1:1: {len(orto):,}")

# ---------- Atlas ----------
f = h5py.File(os.path.join(A, "4fae8193-5b72-4bbb-956e-a3532ef70c32.h5ad"), "r")
cat = lambda k: [x.decode() if isinstance(x, bytes) else x for x in f["obs"][k]["categories"][:]]
ct = np.array(cat("CellType"))[f["obs"]["CellType"]["codes"][:]]
grupo = np.array([re.sub(r"\d+$", "", c) for c in ct])
if UNIR: grupo[grupo == "PVM"] = "MGL"
vc = pd.Series(grupo).value_counts()
usar = [g for g in vc.index if g not in SNP and vc[g] >= 100]
chk("A-grupos", 40 <= len(usar) <= 70, f"ratón: {len(usar)} grupos del SNC con ≥ 100 células (excluidos: {sorted(set(vc.index) - set(usar))})")
gi = {g: i for i, g in enumerate(usar)}; gidx = np.array([gi.get(g, -1) for g in grupo])
fn = f["var"]["feature_name"]
sim = list(np.array(cat_v := [x.decode() if isinstance(x, bytes) else x for x in fn["categories"][:]])[fn["codes"][:]]) if isinstance(fn, h5py.Group) else [x.decode() if isinstance(x, bytes) else x for x in fn[:]]
G = len(sim); X = f["X"]; ip = X["indptr"][:]
tot = np.zeros((len(usar), G))
paso = 10000
for a in range(0, len(ip) - 1, paso):                                      # suma de conteos por grupo, por bloques de células
    b = min(a + paso, len(ip) - 1); lo, hi = ip[a], ip[b]
    dat = X["data"][lo:hi]; ind = X["indices"][lo:hi]
    fila = np.repeat(np.arange(a, b), np.diff(ip[a:b + 1])); g = gidx[fila]; k = g >= 0
    tot += np.bincount(g[k] * G + ind[k], weights=dat[k], minlength=len(usar) * G).reshape(len(usar), G)
chk("A-conteo", tot.sum() > 0 and (tot >= 0).all(), f"matriz pseudobulk {tot.shape[0]} grupos × {G} genes; conteos no negativos")
e = pd.DataFrame(tot.T, index=sim, columns=[("Microglia_MGL" if g == "MGL" else g) for g in usar])  # nombre con "icro" para los scripts de auditoría
e = e[e.index.isin(orto.keys())]; e.index = [orto[s] for s in e.index]
e = e.groupby(level=0).sum()

# ---------- Especificidad (idéntica a Siletti/Emani) ----------
loc = pd.read_csv(os.path.join(H, "NCBI37.3.gene.loc"), sep="\t", header=None, usecols=[5])[5].drop_duplicates(keep=False)
e = e.loc[e.index.isin(set(loc))]
chk("G-raton", len(e) > 10000, f"ratón: {len(e)} genes con ortólogo 1:1 y ubicación GRCh37")
tpm = e / e.sum(axis=0) * 1e6
tpm = tpm[(tpm > 0).any(axis=1)]
spec = tpm.div(tpm.sum(axis=1), axis=0)
n_top = int(round(0.10 * len(spec)))
sets = {c: spec[c].nlargest(n_top).index.tolist() for c in spec.columns}
spec.to_csv(os.path.join(OUT, f"{PRE}_especificidad.csv.gz"))
with open(os.path.join(OUT, f"{PRE}_top10.tsv"), "w", encoding="utf-8") as fh:
    for c, g in sets.items():
        if UNIR and c != "Microglia_MGL": continue  # solo el grupo unido; los demás no cambian el análisis
        fh.write(c + "\t" + ",".join(g) + "\n")
open(os.path.join(OUT, f"{PRE}_fondo.txt"), "w", encoding="utf-8").write("\n".join(spec.index))
marc = {"AIF1", "C1QA", "C1QB", "CSF1R", "CX3CR1", "ITGAM", "P2RY12", "SALL1", "TMEM119", "TREM2"}
chk("M-RAT", "Microglia_MGL" in sets, "ratón: grupo de microglía (MGL) presente")
chk("M-RAT-marc", len(marc & set(sets["Microglia_MGL"])) >= 8, f"ratón: marcadores de microglía en el top 10 % de MGL: {sorted(marc & set(sets['Microglia_MGL']))}")
print(f"== raton: {spec.shape[1]} grupos, {len(spec)} genes, top 10 % = {n_top}")
print("\n=== AUDITORÍA ESPECIFICIDAD RATÓN ===")
for e_, c, msg in res: print(f"[{e_}] {c}: {msg}")
nf = sum(e_ == "FALLA" for e_, _, _ in res); print(f"Resumen: {len(res)-nf} OK/AVISO · {nf} FALLA"); sys.exit(1 if nf else 0)
