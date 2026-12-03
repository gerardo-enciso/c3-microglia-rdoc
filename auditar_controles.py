# C3 · Controles de la tubería. Criterios fijados ANTES de correrlos (2026-12-01):
#  Positivo: Alzheimer (Bellenguez 2022) → microglía con la misma regla de la hipótesis: coef > 0, P unilateral < 0,05 en Siletti Y Emani.
#  Negativo: 20 sets al azar × 4 GWAS de constructos = 80 pruebas; ≥ 8 con P < 0,05 = la tubería infla (binomial(80;0,05) P = 0,047).
# Uso: python -P auditar_controles.py "<datos_crudos>"
import os, sys, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
R = os.path.join(sys.argv[1], "resultados_sldsc")
lee = lambda a, t: pd.read_csv(os.path.join(R, f"cts_{a}_{t}.cell_type_results.txt"), sep="\t")

print("=== CONTROL POSITIVO: Alzheimer → microglía ===")
ok = []
for a in ("siletti", "emani"):
    d = lee(a, "control_positivo_alzheimer").sort_values("Coefficient_P_value").reset_index(drop=True)
    i = d.index[d["Name"].str.contains("icro")][0]; r = d.loc[i]
    ok.append(r["Coefficient"] > 0 and r["Coefficient_P_value"] < 0.05)
    print(f"  {a:8} {r['Name']:12} coef {r['Coefficient']:+.2e}  P {r['Coefficient_P_value']:.2e}  puesto {i+1}/{len(d)}  → {'DETECTA' if ok[-1] else 'NO detecta'}")
    print(f"           top 3: " + " · ".join(f"{n} ({p:.1e})" for n, p in zip(d['Name'][:3], d['Coefficient_P_value'][:3])))
print(f"  VEREDICTO: {'PASA' if all(ok) else 'FALLA'} (regla: P < 0,05 en ambos atlas)")

print("\n=== CONTROL NEGATIVO: 20 sets al azar × 4 GWAS ===")
RASGOS = ["amenaza_sostenida_ansiedadQ", "perdida_depresion", "recompensa_frustrada_irritabilidad", "ancla_TEPT"]
p = pd.concat([lee("azar", t).assign(RASGO=t) for t in RASGOS])
assert len(p) == 80, f"se esperaban 80 pruebas, hay {len(p)}"
k = int((p["Coefficient_P_value"] < 0.05).sum())
print(f"  {k}/80 con P < 0,05 (esperado ~4); por rasgo: " + ", ".join(f"{t[:12]} {int((g['Coefficient_P_value'] < 0.05).sum())}" for t, g in p.groupby('RASGO')))
print(f"  P mínima {p['Coefficient_P_value'].min():.3g} · mediana {p['Coefficient_P_value'].median():.2f} (esperado ~0,5)")
print(f"  VEREDICTO: {'FALLA: la tubería infla' if k >= 8 else 'PASA: sin inflación detectable'} (regla: ≥ 8 = infla)")

# Resumen de los controles
import json
pos = "PASA" if all(ok) else "FALLA"; neg = "FALLA (infla)" if k >= 8 else "PASA"
json.dump({"resumen": f"positivo {pos.lower()}, negativo {neg.lower()}.",
           "filas": [["Positivo: Alzheimer → microglía [22]", "Coeficiente > 0 y P unilateral < 0,05 en Siletti y en Emani", f"{pos}"],
                     ["Negativo: 20 conjuntos de genes al azar × 4 GWAS", "≥ 8 de 80 pruebas con P < 0,05 = inflación", f"{neg}: {k}/80 con P < 0,05 (≈ 4 esperadas)"]]},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "controles_resultado.json"), "w", encoding="utf-8"), ensure_ascii=False)
