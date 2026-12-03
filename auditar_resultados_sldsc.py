# C3 · Auditoría e interpretación de los resultados de S-LDSC (LDSC-SEG).
# Reglas preespecificadas:
#  - Comparación formal: amenaza sostenida (ansiedad cuantitativa), pérdida (depresión), recompensa frustrada (irritabilidad);
#    TEPT como ancla; pánico SOLO descriptivo (fuera de la comparación formal).
#  - Hipótesis preespecificada: amenaza sostenida ↔ microglía → esa sola prueba con α = 0,05 (unilateral: coeficiente > 0).
#  - Todo lo demás exploratorio: FDR (Benjamini-Hochberg) por rasgo y atlas, sobre la P unilateral de LDSC-SEG.
#  - Chequeo de poder: z de la heredabilidad (h2/SE); LDSC recomienda z > 7 para particionar heredabilidad.
# Uso: python -P auditar_resultados_sldsc.py "<datos_crudos>"
import os, sys, re, glob
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
R = os.path.join(sys.argv[1], "resultados_sldsc")
res = []
def chk(cod, ok, msg, aviso=False): res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))

def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)

# ---------- Heredabilidad (poder) ----------
h2 = {}
for log in sorted(glob.glob(os.path.join(R, "h2_*.log"))):
    if log.endswith(".corrida.log"): continue
    t = open(log, encoding="utf-8", errors="replace").read()
    rasgo = os.path.basename(log)[3:-4]
    m = re.search(r"Total Observed scale h2: ([-\d.e]+) \(([-\d.e]+)\)", t)
    i = re.search(r"Intercept: ([-\d.e]+) \(([-\d.e]+)\)", t)
    lam = re.search(r"Lambda GC: ([-\d.e]+)", t)
    if not m: chk(f"H-{rasgo}", False, f"{rasgo}: no se encontró la heredabilidad en el log"); continue
    v, se = float(m.group(1)), float(m.group(2)); z = v / se
    h2[rasgo] = z
    desc = rasgo.startswith("descriptivo")
    chk(f"H-{rasgo}", z > 7 and not desc, f"{rasgo}: h2 observada {v:.4f} (SE {se:.4f}), z = {z:.1f}; intercepto {i.group(1) if i else '?'}; λGC {lam.group(1) if lam else '?'}",
        aviso=desc or z <= 7)

# ---------- Enriquecimiento por tipo celular ----------
filas = []
for f in sorted(glob.glob(os.path.join(R, "cts_*.cell_type_results.txt"))):
    atlas, rasgo = re.match(r"cts_([^_]+)_(.+)\.cell_type_results\.txt", os.path.basename(f)).groups()
    d = pd.read_csv(f, sep="\t")
    d.columns = [c.upper() for c in d.columns]
    chk(f"C-{atlas}-{rasgo}", {"NAME", "COEFFICIENT", "COEFFICIENT_STD_ERROR", "COEFFICIENT_P_VALUE"} <= set(d.columns) and len(d) >= 20,
        f"{atlas} × {rasgo}: {len(d)} tipos celulares, columnas completas")
    d["Q_FDR"] = bh(d["COEFFICIENT_P_VALUE"])
    d["ATLAS"], d["RASGO"] = atlas, rasgo
    filas.append(d)
T = pd.concat(filas, ignore_index=True)
T.to_csv(os.path.join(R, "resumen_todos.csv"), index=False)

print("=== HIPÓTESIS PREESPECIFICADA: amenaza sostenida ↔ microglía (α = 0,05, unilateral) ===")
for atlas in ("siletti", "emani"):
    x = T[(T["ATLAS"] == atlas) & (T["RASGO"].str.startswith("amenaza_sostenida")) & (T["NAME"].str.contains("icro"))]
    for _, r in x.iterrows():
        print(f"  {atlas:8} {r['NAME']:22} coef {r['COEFFICIENT']:+.2e} (SE {r['COEFFICIENT_STD_ERROR']:.2e})  P = {r['COEFFICIENT_P_VALUE']:.3g}  → {'SIGNIFICATIVO' if r['COEFFICIENT_P_VALUE'] < 0.05 else 'no significativo'}")

print("\n=== EXPLORATORIO: tipos celulares con FDR < 0,05 (por rasgo y atlas) ===")
sig = T[T["Q_FDR"] < 0.05].sort_values(["RASGO", "ATLAS", "COEFFICIENT_P_VALUE"])
if sig.empty: print("  ninguno")
for _, r in sig.iterrows():
    print(f"  {r['RASGO']:36} {r['ATLAS']:8} {r['NAME']:38} P {r['COEFFICIENT_P_VALUE']:.2e}  q {r['Q_FDR']:.3f}")

print("\n=== MICROGLÍA EN TODOS LOS RASGOS (lugar en el ranking por P) ===")
for (atlas, rasgo), g in T.groupby(["ATLAS", "RASGO"]):
    g = g.sort_values("COEFFICIENT_P_VALUE").reset_index(drop=True)
    k = g.index[g["NAME"].str.contains("icro")]
    if len(k): r = g.loc[k[0]]; print(f"  {rasgo:36} {atlas:8} puesto {k[0]+1:2}/{len(g)}  P {r['COEFFICIENT_P_VALUE']:.3g}  q {r['Q_FDR']:.3f}")

print("\n=== TOP 3 POR RASGO Y ATLAS ===")
for (atlas, rasgo), g in T.groupby(["ATLAS", "RASGO"]):
    top = g.nsmallest(3, "COEFFICIENT_P_VALUE")
    print(f"  {rasgo:36} {atlas:8} " + " · ".join(f"{n} ({p:.1e})" for n, p in zip(top["NAME"], top["COEFFICIENT_P_VALUE"])))

print("\n=== AUDITORÍA ===")
for e_, c, m in res: print(f"[{e_}] {c}: {m}")
nf = sum(e_ == "FALLA" for e_, _, _ in res); na = sum(e_ == "AVISO" for e_, _, _ in res)
print(f"Resumen: {len(res)-nf-na} OK · {na} AVISO · {nf} FALLA")
sys.exit(1 if nf else 0)
