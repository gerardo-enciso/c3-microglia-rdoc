# C3 · Lectura de los contrastes por IC en escala τ* (Gazal 2017): τ* = τ · DE(anotación) · M / h2g.
# Umbral de diferencia mínima de interés fijado ANTES de ver los IC: |Δτ*| = 0,25 (2026-12-01; ancla:
# efecto condicionado intermedio en Gazal 2017, edad alélica en baseline-LD τ* = −0,24).
# El umbral se descartó: supera el máximo |τ*| observado (0,18), así que todo habría salido "equivalente". El script reporta solo el IC95 de Δτ*,
# sin veredicto de equivalencia (IC95 excluye 0 = difieren, nominal y sin FDR).
# Nota: h2g se toma fija (sin su incertidumbre); el SE de Δτ* sale de los bloques escalados.
import os, sys, re, glob, itertools
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
D = sys.argv[1]; U = 0.25
R = os.path.join(D, "resultados_contrastes")
RASGOS = ["amenaza_sostenida_ansiedadQ", "perdida_depresion", "recompensa_frustrada_irritabilidad", "ancla_TEPT"]
m5 = lambda pref: sum(float(open(f"{pref}{c}.l2.M_5_50").read().split()[0]) for c in range(1, 23))
M = m5(os.path.join(D, "ldsc_ref", "baseline_v1.2", "baseline."))     # columna "base" = todos los SNPs de referencia
h2 = {}
for t in RASGOS:
    log = open(os.path.join(R, f"siletti_{t}.log"), encoding="utf-8", errors="replace").read()
    h2[t] = float(re.search(r"Total Observed scale h2: ([-\d.e]+)", log).group(1)) if "Total Observed" in log else None
for t in RASGOS:  # --h2-cts no imprime h2 total: se toma del --h2 previo
    if h2[t] is None:
        h2[t] = float(re.search(r"Total Observed scale h2: ([-\d.e]+)", open(os.path.join(D, "resultados_sldsc", f"h2_{t}.log"), encoding="utf-8", errors="replace").read()).group(1))
def jk_se(dv): n = len(dv); return np.sqrt((n - 1) / n * np.sum((dv - dv.mean()) ** 2))

filas = []
for a in ("siletti", "emani"):
    L = os.path.join(D, "ldscores", a)
    res = {t: pd.read_csv(os.path.join(R, f"{a}_{t}.cell_type_results.txt"), sep="\t").set_index("Name") for t in RASGOS}
    for ct in res[RASGOS[0]].index:
        p = m5(os.path.join(L, f"{ct}.")) / M; k = np.sqrt(p * (1 - p)) * M          # DE de anotación binaria × M
        ts = {t: (res[t].loc[ct, "Coefficient"] * k / h2[t], np.loadtxt(os.path.join(R, f"{a}_{t}.{ct}.coef_delete")) * k / h2[t]) for t in RASGOS}
        for t1, t2 in itertools.combinations(RASGOS, 2):
            d = ts[t1][0] - ts[t2][0]; se = jk_se(ts[t1][1] - ts[t2][1]); lo, hi = d - 1.96 * se, d + 1.96 * se
            lect = "IC95 excluye 0 (nominal, sin FDR)" if lo > 0 or hi < 0 else "IC95 incluye 0"  # decisión 11:34: sin veredicto de equivalencia
            filas.append(dict(ATLAS=a, TIPO=ct, RASGO_1=t1, RASGO_2=t2, TAU1=ts[t1][0], TAU2=ts[t2][0], DIF=d, IC_INF=lo, IC_SUP=hi, LECTURA=lect))
T = pd.DataFrame(filas); T.to_csv(os.path.join(R, "equivalencia_tau_star.csv"), index=False)
print(f"M (SNPs referencia, MAF>5%) = {M:,.0f}; h2 usadas: " + ", ".join(f"{t[:12]} {v:.4f}" for t, v in h2.items()))
print("\n=== Lectura de los 330 contrastes (sin umbral de equivalencia; umbral 0,25 descartado por escala) ===")
print(T.groupby(["ATLAS", "LECTURA"]).size().unstack(fill_value=0).to_string())
print("\n=== Microglía (preespecificado) ===")
x = T[T["TIPO"].str.contains("icro")]
for _, r in x.iterrows():
    print(f"  {r.ATLAS:8} {r.RASGO_1[:18]:18} vs {r.RASGO_2[:18]:18} Δτ* {r.DIF:+.3f}  IC95 [{r.IC_INF:+.3f}, {r.IC_SUP:+.3f}]  → {r.LECTURA}")
print("\n=== Rango de τ* por tipo celular (control de escala) ===")
print(f"  mediana |τ*| = {pd.concat([T.TAU1, T.TAU2]).abs().median():.3f}; máx |τ*| = {pd.concat([T.TAU1, T.TAU2]).abs().max():.3f}")
