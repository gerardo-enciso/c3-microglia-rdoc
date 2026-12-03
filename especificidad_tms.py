# C3 · Rival "edad" (regla fijada 2026-12-02 11:22, antes de correr). Tabula Muris Senis, cerebro (FACS/Smart-seq2).
# Especificidad de microglía por separado en jóvenes (3 m) y viejos (18 m + 24 m), igual que Siletti/Emani/Zeisel:
# suma de conteos crudos (raw.X) por tipo → CPM → especificidad = CPM / suma entre tipos → top 10 %.
# Parámetros de implementación:
#  - tipos con ≥ 100 células en AMBAS edades (mismo corte que Zeisel), para que el fondo sea idéntico entre edades;
#  - microglía pura ("microglial cell"), como dice la regla; los macrófagos no llegan a 100 en jóvenes;
#  - mismo universo de genes en las dos edades (ortólogos 1:1 con locus GRCh37 y expresión > 0 en ambas).
# Uso: python -P especificidad_tms.py "<datos_crudos>" "<herramientas>"
import os, sys
import numpy as np, pandas as pd, h5py
sys.stdout.reconfigure(encoding="utf-8")
D, H = sys.argv[1], sys.argv[2]
A = os.path.join(D, "atlas", "tms"); OUT = os.path.join(D, "especificidad")
res = []
def chk(cod, ok, msg, aviso=False): res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))

# Ortólogos 1:1 (idéntico a especificidad_raton.py)
m = pd.read_csv(os.path.join(D, "atlas", "raton", "HOM_MouseHumanSequence.rpt"), sep="\t", dtype=str)
m.columns = [c.upper() for c in m.columns]
org = m["COMMON ORGANISM NAME"].str.lower()
m["SP"] = np.where(org.str.startswith("mouse"), "m", np.where(org == "human", "h", "x"))
n = m.groupby(["DB CLASS KEY", "SP"]).size().unstack(fill_value=0)
uno = n.index[(n.get("m", 0) == 1) & (n.get("h", 0) == 1)]
mm = m[m["DB CLASS KEY"].isin(uno)]
orto = dict(zip(mm[mm["SP"] == "m"].set_index("DB CLASS KEY").loc[uno, "SYMBOL"], mm[mm["SP"] == "h"].set_index("DB CLASS KEY").loc[uno, "SYMBOL"]))

dec = lambda arr: np.array([x.decode() if isinstance(x, bytes) else x for x in arr])
partes, genes0 = [], None
for nombre in ["Brain_Myeloid", "Brain_Non-Myeloid"]:
    f = h5py.File(os.path.join(A, f"tabula-muris-senis-facs-processed-official-annotations-{nombre}.h5ad"), "r")
    o, u = f["obs"], f["uns"]
    ct = dec(u["cell_ontology_class_categories"][:])[o["cell_ontology_class"]]
    age = dec(u["age_categories"][:])[o["age"]]
    genes = dec(f["raw.var"]["index"][:])
    genes0 = genes if genes0 is None else genes0
    chk(f"G-{nombre}", (genes == genes0).all(), f"{nombre}: mismos {len(genes)} genes en raw.var que el otro archivo")
    X = f["raw.X"]; dat = X["data"]
    muestra = dat[: min(200000, dat.shape[0])]
    chk(f"R-{nombre}", np.allclose(muestra, np.round(muestra)) and muestra.min() >= 0, f"{nombre}: raw.X son conteos enteros no negativos (X normalizada NO se usa)")
    partes.append((ct, age, X))

edad = {"joven": {"3m"}, "viejo": {"18m", "24m"}}
cnt = pd.crosstab(np.concatenate([p[0] for p in partes]),
                  np.concatenate([np.where(p[1] == "3m", "joven", "viejo") for p in partes]))
usar = [c for c in cnt.index if cnt.loc[c, "joven"] >= 100 and cnt.loc[c, "viejo"] >= 100]
chk("T-tipos", "microglial cell" in usar and len(usar) >= 5, f"tipos con ≥ 100 células en ambas edades: {usar}")
chk("T-n-micro", True, f"microglía: jóvenes {cnt.loc['microglial cell','joven']}, viejos {cnt.loc['microglial cell','viejo']}")
chk("T-neuronas", False, "fondo con pocas neuronas (FACS de cerebro); igual en ambas edades, así que no sesga Δτ*, pero la especificidad absoluta no es comparable con Siletti/Emani/Zeisel", aviso=True)

G = len(genes0); gi = {c: i for i, c in enumerate(usar)}
tot = {e: np.zeros((len(usar), G)) for e in edad}
for ct, age, X in partes:
    ip = X["indptr"][:]
    for e, eds in edad.items():
        gidx = np.array([gi.get(c, -1) if a in eds else -1 for c, a in zip(ct, age)])
        for a in range(0, len(ip) - 1, 5000):
            b = min(a + 5000, len(ip) - 1); lo, hi = ip[a], ip[b]
            d = X["data"][lo:hi]; ind = X["indices"][lo:hi]
            fila = np.repeat(np.arange(a, b), np.diff(ip[a:b + 1])); g = gidx[fila]; k = g >= 0
            tot[e] += np.bincount(g[k] * G + ind[k], weights=d[k], minlength=len(usar) * G).reshape(len(usar), G)

loc = pd.read_csv(os.path.join(H, "NCBI37.3.gene.loc"), sep="\t", header=None, usecols=[5])[5].drop_duplicates(keep=False)
cpm = {}
for e in edad:
    x = pd.DataFrame(tot[e].T, index=genes0, columns=[("Microglia_TMS" if c == "microglial cell" else c.replace(" ", "_")) for c in usar])
    x = x[x.index.isin(orto.keys())]; x.index = [orto[s] for s in x.index]
    x = x.groupby(level=0).sum(); x = x.loc[x.index.isin(set(loc))]
    cpm[e] = x / x.sum(axis=0) * 1e6
comun = cpm["joven"].index[(cpm["joven"] > 0).any(axis=1) & (cpm["viejo"].reindex(cpm["joven"].index) > 0).any(axis=1)]
chk("G-univ", len(comun) > 10000, f"universo común de genes (ortólogo 1:1, GRCh37, expresados en ambas edades): {len(comun)}")
marc = {"AIF1", "C1QA", "C1QB", "CSF1R", "CX3CR1", "ITGAM", "P2RY12", "SALL1", "TMEM119", "TREM2"}
tops = {}
for e in edad:
    t = cpm[e].loc[comun]
    spec = t.div(t.sum(axis=1), axis=0)
    n_top = int(round(0.10 * len(spec)))
    tops[e] = spec["Microglia_TMS"].nlargest(n_top).index.tolist()
    spec.to_csv(os.path.join(OUT, f"tms_{e}_especificidad.csv.gz"))
    open(os.path.join(OUT, f"tms_{e}_top10.tsv"), "w", encoding="utf-8").write("Microglia_TMS\t" + ",".join(tops[e]) + "\n")
    open(os.path.join(OUT, f"tms_{e}_fondo.txt"), "w", encoding="utf-8").write("\n".join(comun))
    chk(f"M-{e}", len(marc & set(tops[e])) >= 8, f"{e}: marcadores de microglía en su top 10 %: {sorted(marc & set(tops[e]))}")
sol = len(set(tops["joven"]) & set(tops["viejo"])) / len(tops["joven"])
chk("S-solape", 0.3 < sol < 1, f"solapamiento top 10 % joven vs viejo: {sol:.1%} (si fuera 100 %, Δτ* sería 0 por construcción)")
print("\n=== AUDITORÍA ESPECIFICIDAD TMS (edad) ===")
for e_, c, msg in res: print(f"[{e_}] {c}: {msg}")
nf = sum(e_ == "FALLA" for e_, _, _ in res); na = sum(e_ == "AVISO" for e_, _, _ in res)
print(f"Resumen: {len(res)-nf-na} OK · {na} AVISO · {nf} FALLA"); sys.exit(1 if nf else 0)
