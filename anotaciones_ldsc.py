# C3 · Anotaciones "thin" de S-LDSC (LDSC-SEG, Finucane 2018): SNP = 1 si cae a ±100 kb de un gen del top 10 % del tipo celular.
# Se genera además el control "todos los genes" (todos los genes del fondo del atlas), que LDSC-SEG pone en el modelo
# junto al baseline para que el enriquecimiento sea específico del tipo celular y no de "estar cerca de un gen".
# Uso: python -P anotaciones_ldsc.py "<datos_crudos>" "<herramientas>" <atlas: siletti|emani>
import os, sys, gzip
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
D, H, ATLAS = sys.argv[1], sys.argv[2], sys.argv[3]
VENT = 100_000
E = os.path.join(D, "especificidad"); OUT = os.path.join(D, "ldsc_annot", ATLAS); os.makedirs(OUT, exist_ok=True)
loc = pd.read_csv(os.path.join(H, "NCBI37.3.gene.loc"), sep="\t", header=None,
                  names=["ENTREZ", "CHR", "INI", "FIN", "HEBRA", "SIMBOLO"], dtype={"CHR": str}).drop_duplicates("SIMBOLO", keep=False)
loc = loc.set_index("SIMBOLO")
sets = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1].split(",") for l in open(os.path.join(E, f"{ATLAS}_top10.tsv"), encoding="utf-8")}
sets["CONTROL_todos_los_genes"] = open(os.path.join(E, f"{ATLAS}_fondo.txt"), encoding="utf-8").read().split("\n")
segura = lambda s: "".join(ch if ch.isalnum() else "_" for ch in s)
res = []
def chk(cod, ok, msg, aviso=False): res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))
frac = {}
for c in range(1, 23):
    bim = pd.read_csv(os.path.join(D, f"ldsc_ref/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bim"), sep="\t", header=None, usecols=[3])[3].values
    for ct, genes in sets.items():
        g = loc.loc[loc.index.intersection(genes)]
        g = g[g["CHR"] == str(c)]
        a = np.zeros(len(bim), dtype=np.int8)
        if len(g):
            ini = np.sort(g["INI"].values - VENT); fin = g["FIN"].values + VENT; fin = fin[np.argsort(g["INI"].values - VENT)]
            fin = np.maximum.accumulate(fin)                     # intervalos ordenados: un SNP está dentro si algún intervalo lo cubre
            i = np.searchsorted(ini, bim, side="right") - 1
            a = ((i >= 0) & (bim <= fin[np.clip(i, 0, None)])).astype(np.int8)
        with gzip.open(os.path.join(OUT, f"{segura(ct)}.{c}.annot.gz"), "wt") as fh:
            fh.write("ANNOT\n"); fh.write("\n".join(map(str, a))); fh.write("\n")
        frac.setdefault(ct, []).append((a.sum(), len(a)))
for ct, v in frac.items():
    s = sum(x for x, _ in v) / sum(n for _, n in v)
    frac[ct] = s
mic = [k for k in frac if "icro" in k]
chk("A-n", len(frac) == len(sets), f"{ATLAS}: {len(frac)} anotaciones × 22 cromosomas (incluye control)")
chk("A-ctrl", 0.4 < frac["CONTROL_todos_los_genes"] < 0.9, f"{ATLAS}: control 'todos los genes' cubre {frac['CONTROL_todos_los_genes']:.1%} de los SNPs")
rng = [v for k, v in frac.items() if k != "CONTROL_todos_los_genes"]
chk("A-rango", min(rng) > 0.02 and max(rng) < 0.4, f"{ATLAS}: cobertura por tipo celular entre {min(rng):.1%} y {max(rng):.1%} de los SNPs (microglía: {[f'{frac[m]:.1%}' for m in mic]})")
print(f"\n=== AUDITORÍA ANOTACIONES ({ATLAS}) ===")
for e_, cc, m in res: print(f"[{e_}] {cc}: {m}")
nf = sum(e_ == "FALLA" for e_, _, _ in res); print(f"Resumen: {len(res)-nf} OK/AVISO · {nf} FALLA"); sys.exit(1 if nf else 0)
