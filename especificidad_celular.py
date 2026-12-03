# C3 · Paso común a S-LDSC y MAGMA: especificidad génica por tipo celular y conjuntos "top 10 %" (TDEP).
# Método (igual que Bryois 2020 / Yao 2024, para comparabilidad):
#   1) expresión media por tipo celular, normalizada a 1e6 por tipo celular (TPM-like);
#   2) especificidad de un gen en un tipo = expresión en ese tipo / suma de su expresión en todos los tipos;
#   3) conjunto del tipo celular = 10 % de genes con mayor especificidad (solo genes con ubicación GRCh37 en NCBI37.3).
# Uso: python -P especificidad_celular.py "<datos_crudos>" "<herramientas>"   (siletti obligatorio; emani y ratón si existen)
import os, sys, zipfile, gzip, io
import numpy as np, pandas as pd, h5py
sys.stdout.reconfigure(encoding="utf-8")
D, H = sys.argv[1], sys.argv[2]
OUT = os.path.join(D, "especificidad"); os.makedirs(OUT, exist_ok=True)

loc = pd.read_csv(os.path.join(H, "NCBI37.3.gene.loc"), sep="\t", header=None,
                  names=["ENTREZ", "CHR", "INI", "FIN", "HEBRA", "SIMBOLO"], dtype={"CHR": str})
loc = loc[loc["CHR"].isin([str(c) for c in range(1, 23)])].drop_duplicates("SIMBOLO", keep=False)
SIMB = set(loc["SIMBOLO"])
res = []
def chk(cod, ok, msg, aviso=False): res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))

def especificidad(expr, nombre):
    """expr: DataFrame genes (índice = símbolo) × tipos celulares, expresión media ≥ 0."""
    expr = expr.groupby(level=0).sum()
    expr = expr.loc[expr.index.isin(SIMB)]
    chk(f"G-{nombre}", len(expr) > 10_000, f"{nombre}: {len(expr)} genes con ubicación GRCh37 (de NCBI37.3)")
    chk(f"V-{nombre}", (expr.values >= 0).all() and np.isfinite(expr.values).all(), f"{nombre}: expresión finita y no negativa")
    tpm = expr / expr.sum(axis=0) * 1e6
    tpm = tpm[(tpm > 0).any(axis=1)]                          # genes expresados en al menos un tipo
    spec = tpm.div(tpm.sum(axis=1), axis=0)
    n_top = int(round(0.10 * len(spec)))
    sets = {ct: spec[ct].nlargest(n_top).index.tolist() for ct in spec.columns}
    spec.to_csv(os.path.join(OUT, f"{nombre}_especificidad.csv.gz"))
    with open(os.path.join(OUT, f"{nombre}_top10.tsv"), "w", encoding="utf-8") as fh:
        for ct, g in sets.items(): fh.write(ct + "\t" + ",".join(g) + "\n")
    with open(os.path.join(OUT, f"{nombre}_fondo.txt"), "w", encoding="utf-8") as fh: fh.write("\n".join(spec.index))
    print(f"\n== {nombre}: {spec.shape[1]} tipos celulares, {len(spec)} genes, top 10 % = {n_top} genes por tipo")
    return spec, sets

# ---------- Siletti 2023: matriz agregada genes × clusters → superclusters ----------
with h5py.File(os.path.join(D, "atlas/siletti_agg.loom"), "r") as f:
    ca = {k: f["col_attrs"][k][:] for k in f["col_attrs"].keys()}
    ra = {k: f["row_attrs"][k][:] for k in f["row_attrs"].keys()}
    M = f["matrix"][:]                                          # genes × clusters (medias por cluster)
dec = lambda a: np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a])
print("Siletti col_attrs:", sorted(ca)[:40]); print("Siletti row_attrs:", sorted(ra))
gen = dec(ra["Gene"])
# el .agg.loom no trae el supercluster: se toma de tables/cluster_annotation.xlsx del repositorio de los autores
ann = pd.read_excel(os.path.join(D, "atlas/cluster_annotation.xlsx"))
ann = ann.dropna(subset=["Cluster ID"]).assign(CID=lambda a: a["Cluster ID"].astype(int)).set_index("CID")
cl = ca["Clusters"].astype(int)
chk("S-SIL-map", set(cl) <= set(ann.index), f"Siletti: los {len(cl)} clusters del loom están en la tabla de anotación ({len(ann)} filas)")
sc = ann.loc[cl, "Supercluster"].astype(str).values
n = ca["NCells"].astype(float)
dif = np.abs(n - ann.loc[cl, "Number of cells"].values).max()
chk("S-SIL-n-cel", dif == 0, f"Siletti: NCells del loom = 'Number of cells' de la tabla (máx. diferencia {dif:.0f})", aviso=True)
chk("S-SIL", M.shape == (len(gen), len(sc)), f"Siletti: matriz {M.shape} coincide con genes × clusters")
chk("S-SIL-n", np.isfinite(M).all(), "Siletti: sin valores no finitos")
df = pd.DataFrame(M * n, index=gen)                             # suma ponderada por número de células del cluster
expr = df.T.groupby(sc).sum().T / pd.Series(n, index=range(len(n))).groupby(sc).sum()
spec_sil, sets_sil = especificidad(expr, "siletti")
mic = [c for c in spec_sil.columns if "icroglia" in c]
chk("M-SIL", len(mic) == 1, f"Siletti: supercluster de microglía presente: {mic}")
if mic:
    top = spec_sil[mic[0]].nlargest(15).index.tolist()
    marc = {"P2RY12", "CX3CR1", "TMEM119", "CSF1R", "C1QA", "C1QB", "AIF1", "ITGAM", "TREM2", "SALL1"}
    chk("M-SIL-marc", len(marc & set(sets_sil[mic[0]])) >= 8,
        f"Siletti: marcadores clásicos de microglía dentro del top 10 % microglial: {sorted(marc & set(sets_sil[mic[0]]))}")
    print("   15 genes más específicos de microglía:", top)

# ---------- Emani 2024 (PsychENCODE): pseudobulk logCPM por individuo → media lineal por tipo ----------
zp = os.path.join(D, "atlas/emani_pseudobulk_expr.zip")
if os.path.exists(zp) and zipfile.is_zipfile(zp):
    cols = {}
    with zipfile.ZipFile(zp) as z:
        for nm in [x for x in z.namelist() if x.endswith(".expr.bed.gz")]:
            ct = os.path.basename(nm).replace(".expr.bed.gz", "")
            b = pd.read_csv(io.BytesIO(gzip.decompress(z.read(nm))), sep="\t")
            b.columns = [c.upper().lstrip("#") for c in b.columns]
            idcol = "GENE_ID" if "GENE_ID" in b.columns else ("ID" if "ID" in b.columns else b.columns[3])
            vals = b.iloc[:, 6:].apply(pd.to_numeric, errors="coerce")       # 6 columnas de metadatos: chr start end gene length strand
            cols[ct] = pd.Series((2 ** vals - 1).clip(lower=0).mean(axis=1).values, index=b[idcol].astype(str).values)  # log2(CPM+1) → CPM (39 % de ceros exactos = pseudoconteo +1), media
    if cols:
        e = pd.DataFrame(cols).fillna(0)
        chk("E-EMA", len(cols) >= 20, f"Emani: {len(cols)} tipos celulares leídos (identificador de gen: '{idcol}')")
        spec_em, sets_em = especificidad(e, "emani")
else:
    chk("E-EMA", False, "Emani: zip ausente o incompleto → se omite", aviso=True)

print("\n=== AUDITORÍA DE ESPECIFICIDAD ===")
for e_, c, m in res: print(f"[{e_}] {c}: {m}")
nf = sum(e_ == "FALLA" for e_, _, _ in res); na = sum(e_ == "AVISO" for e_, _, _ in res)
print(f"Resumen: {len(res)-nf-na} OK · {na} AVISO · {nf} FALLA")
sys.exit(1 if nf else 0)
