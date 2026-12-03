# C3 · Contrastes formales entre constructos (¿difieren?). Decisión (2026-12-01): TODOS los tipos celulares,
# FDR (BH) sobre el conjunto completo; microglía = contraste preespecificado; tipos con FDR en el análisis previo = exploratorios
# condicionados a la selección. Pánico fuera (sin poder).
# Método: mismos SNPs en los 4 GWAS -> mismos 200 bloques del jackknife -> diferencia bloque a bloque -> SE de la diferencia
# (la covarianza entre constructos entra sola). Requiere el parche de ldsc que guarda .coef_delete con --print-delete-vals.
# Uso: ..\herramientas\venv_ldsc\Scripts\python.exe contrastes_sldsc.py ..\datos_crudos ..\herramientas
import os, sys, glob, subprocess, itertools
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
D, H = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
LDSC = os.path.join(H, "ldsc", "ldsc.py")
REF = os.path.join(D, "ldsc_ref")
BASE = os.path.join(REF, "baseline_v1.2", "baseline.")
W = os.path.join(REF, "1000G_Phase3_weights_hm3_no_MHC", "weights.hm3_noMHC.")
RASGOS = ["amenaza_sostenida_ansiedadQ", "perdida_depresion", "recompensa_frustrada_irritabilidad", "ancla_TEPT"]
ATLAS = ["siletti", "emani"]
S = os.path.join(D, "ldsc_sumstats_comunes"); R = os.path.join(D, "resultados_contrastes")
os.makedirs(S, exist_ok=True); os.makedirs(R, exist_ok=True)

# 1) SNPs comunes: intersección de los 4 GWAS, tras el filtro de χ² que LDSC aplica en --h2-cts (max(0,001·N máx, 80))
ss = {t: pd.read_csv(os.path.join(D, "ldsc_sumstats", f"{t}.sumstats.gz"), sep="\t") for t in RASGOS}
comunes = None
for t, x in ss.items():
    ok = set(x.loc[x["Z"] ** 2 < max(0.001 * x["N"].max(), 80), "SNP"])
    comunes = ok if comunes is None else comunes & ok
orden = ss[RASGOS[0]].loc[ss[RASGOS[0]]["SNP"].isin(comunes), "SNP"]
for t, x in ss.items():
    x.set_index("SNP").loc[orden].reset_index().to_csv(os.path.join(S, f"{t}.sumstats.gz"), sep="\t", index=False, compression="gzip")
print(f"SNPs comunes a los 4 GWAS: {len(orden):,}")

# 2) --h2-cts con valores por bloque, mismo set de SNPs para todos
for a in ATLAS:
    L = os.path.join(D, "ldscores", a)
    for t in RASGOS:
        out = os.path.join(R, f"{a}_{t}")
        if os.path.exists(out + ".cell_type_results.txt"): continue
        with open(out + ".corrida.log", "w", encoding="utf-8") as fh:
            r = subprocess.run([sys.executable, LDSC, "--h2-cts", os.path.join(S, f"{t}.sumstats.gz"), "--ref-ld-chr", BASE,
                                "--ref-ld-chr-cts", f"{a}.ldcts", "--w-ld-chr", W, "--print-delete-vals", "--out", out],
                               stdout=fh, stderr=subprocess.STDOUT, cwd=L)
        if r.returncode: raise RuntimeError(f"ldsc falló: {out}.corrida.log")
        print("listo:", a, t)

# 3) Contrastes por par de constructos, cada tipo celular
def jk_se(dv):  # SE jackknife desde valores por bloque (misma fórmula que ldsc)
    n = len(dv); return np.sqrt((n - 1) / n * np.sum((dv - dv.mean()) ** 2))

filas, chequeo = [], []
for a in ATLAS:
    res = {t: pd.read_csv(os.path.join(R, f"{a}_{t}.cell_type_results.txt"), sep="\t").set_index("Name") for t in RASGOS}
    for ct in res[RASGOS[0]].index:
        dv = {t: np.loadtxt(os.path.join(R, f"{a}_{t}.{ct}.coef_delete")) for t in RASGOS}
        for t in RASGOS:  # chequeo: el SE desde los bloques debe reproducir el SE que reporta ldsc
            chequeo.append(abs(jk_se(dv[t]) / res[t].loc[ct, "Coefficient_std_error"] - 1))
        for t1, t2 in itertools.combinations(RASGOS, 2):
            d = res[t1].loc[ct, "Coefficient"] - res[t2].loc[ct, "Coefficient"]
            se = jk_se(dv[t1] - dv[t2])
            se_ind = np.hypot(res[t1].loc[ct, "Coefficient_std_error"], res[t2].loc[ct, "Coefficient_std_error"])
            filas.append(dict(ATLAS=a, TIPO=ct, RASGO_1=t1, RASGO_2=t2, DIF=d, SE=se, Z=d / se,
                              P=2 * stats.norm.sf(abs(d / se)), SE_INDEPENDIENTE=se_ind,
                              rho_bloques=np.corrcoef(dv[t1], dv[t2])[0, 1]))
T = pd.DataFrame(filas)
o = np.argsort(T["P"].values); p = T["P"].values[o]; n = len(p)
qq = np.minimum.accumulate((p * n / np.arange(1, n + 1))[::-1])[::-1]; T.loc[T.index[o], "Q_FDR"] = np.minimum(qq, 1)
T["PREESPECIFICADO"] = T["TIPO"].str.contains("icro")
T.to_csv(os.path.join(R, "contrastes_todos.csv"), index=False)

print(f"\n=== AUDITORÍA ===\n[{'OK   ' if max(chequeo) < 0.01 else 'FALLA'}] SE por bloques vs SE de ldsc: desvío máx {max(chequeo):.2%}")
print(f"[OK   ] {len(T)} contrastes; correlación mediana entre bloques de dos constructos = {T['rho_bloques'].median():.2f}")
print("\n=== PREESPECIFICADO: microglía, todos los pares ===")
for _, r in T[T["PREESPECIFICADO"]].iterrows():
    print(f"  {r.ATLAS:8} {r.RASGO_1[:20]:20} vs {r.RASGO_2[:20]:20} z {r.Z:+.2f}  P {r.P:.3g}  q {r.Q_FDR:.3f}")
print("\n=== CONTRASTES CON FDR < 0,05 (sobre todos) ===")
sig = T[T["Q_FDR"] < 0.05].sort_values("P")
print("  ninguno" if sig.empty else sig[["ATLAS", "TIPO", "RASGO_1", "RASGO_2", "Z", "P", "Q_FDR"]].to_string(index=False))
sys.exit(0 if max(chequeo) < 0.01 else 1)
