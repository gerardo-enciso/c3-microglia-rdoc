# C3 · Sumstats para la correlación genética (LDSC --rg): deja solo los SNPs presentes en los .bim de 1000G fase 3 (rsID únicos)
# cuyos alelos (A1/A2) coinciden con los del panel, en cualquier orden. S-LDSC y h2 usan Z² y no lo necesitan; --rg usa el signo de Z.
# Entrada: ldsc_sumstats/<rasgo>.sumstats.gz (preparar_gwas_ldsc.py, preparar_irritabilidad.py). Salida: ldsc_sumstats_rg/<rasgo>.sumstats.gz
# Uso: python -P filtrar_sumstats_rg.py "<datos_crudos>" [carpeta_de_salida]
import os, sys
import pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
D = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(D, "ldsc_sumstats_rg"); os.makedirs(OUT, exist_ok=True)
RASGOS = ["amenaza_sostenida_ansiedadQ", "perdida_depresion", "recompensa_frustrada_irritabilidad", "ancla_TEPT"]
bim = pd.concat([pd.read_csv(os.path.join(D, f"ldsc_ref/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bim"), sep="\t", header=None,
                             usecols=[1, 4, 5], names=["SNP", "B1", "B2"]) for c in range(1, 23)])
bim = bim.drop_duplicates("SNP", keep=False).set_index("SNP")
res = []
for t in RASGOS:
    a = pd.read_csv(os.path.join(D, "ldsc_sumstats", f"{t}.sumstats.gz"), sep="\t")
    m = a.join(bim, on="SNP", how="inner")
    ok = ((m["A1"] == m["B1"]) & (m["A2"] == m["B2"])) | ((m["A1"] == m["B2"]) & (m["A2"] == m["B1"]))
    m = m[ok]
    m[["SNP", "A1", "A2", "Z", "N"]].to_csv(os.path.join(OUT, f"{t}.sumstats.gz"), sep="\t", index=False, compression="gzip")
    res.append(("OK   ", t, f"{len(a):,} → {len(m):,} SNPs ({len(a) - len(m):,} fuera por ausencia en 1000G o alelos incompatibles)"))
print("\n=== SUMSTATS PARA rg ===")
for e, t, msg in res: print(f"[{e}] {t}: {msg}")
