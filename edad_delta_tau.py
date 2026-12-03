# C3 · Rival "edad" (regla fijada 2026-12-02 11:22). Reutiliza correr_sldsc.py (LD scores) y la lógica de
# contrastes_sldsc.py / equivalencia_tau_star.py (jackknife por bloques sobre la diferencia; τ* de Gazal 2017).
# Mismo GWAS (Alzheimer), mismos SNPs y mismos 200 bloques en las dos anotaciones → la covarianza entra sola.
# Regla: Δτ* = τ*(viejo) − τ*(joven). Positivo si límite inferior unilateral 95 % > 0 (P unilateral < 0,05).
#  Si no: límite superior unilateral 95 % < 0,5·τ*(joven) → la edad no contribuye de forma importante; si no → no concluyente.
#  Si τ*(joven) ≤ 0 → no concluyente.
# Uso (desde scripts): ..\herramientas\venv_ldsc\Scripts\python.exe edad_delta_tau.py ..\datos_crudos ..\herramientas
import os, sys, re, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding="utf-8")
D, H = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
sys.argv = [sys.argv[0], D, H]
import correr_sldsc as cs
ATL = ["tms_joven", "tms_viejo"]; T = "control_positivo_alzheimer"
R = os.path.join(D, "resultados_edad"); os.makedirs(R, exist_ok=True)
for a in ATL:
    with ThreadPoolExecutor(4) as ex: list(ex.map(lambda c: cs.ldscores(a, c), range(1, 23)))
    cs.separar(a); print("LD scores listos:", a, flush=True)
for a in ATL:
    out = os.path.join(R, f"{a}_{T}")
    if not os.path.exists(out + ".cell_type_results.txt"):
        cs.corre(["--h2-cts", os.path.join(D, "ldsc_sumstats", f"{T}.sumstats.gz"), "--ref-ld-chr", cs.BASE,
                  "--ref-ld-chr-cts", f"{a}.ldcts", "--w-ld-chr", cs.W, "--print-delete-vals", "--out", out],
                 out + ".corrida.log", cwd=os.path.join(D, "ldscores", a))

m5 = lambda pref: sum(float(open(f"{pref}{c}.l2.M_5_50").read().split()[0]) for c in range(1, 23))
M = m5(os.path.join(D, "ldsc_ref", "baseline_v1.2", "baseline."))
h2 = float(re.search(r"Total Observed scale h2: ([-\d.e]+)", open(os.path.join(D, "resultados_sldsc", f"h2_{T}.log"), encoding="utf-8", errors="replace").read()).group(1))
def jk_se(dv): n = len(dv); return np.sqrt((n - 1) / n * np.sum((dv - dv.mean()) ** 2))
tau, aud = {}, []
for a in ATL:
    r = pd.read_csv(os.path.join(R, f"{a}_{T}.cell_type_results.txt"), sep="\t").set_index("Name").loc["Microglia_TMS"]
    dv = np.loadtxt(os.path.join(R, f"{a}_{T}.Microglia_TMS.coef_delete"))
    aud.append(abs(jk_se(dv) / r["Coefficient_std_error"] - 1))
    p = m5(os.path.join(D, "ldscores", a, "Microglia_TMS.")) / M; k = np.sqrt(p * (1 - p)) * M / h2
    tau[a] = (r["Coefficient"] * k, dv * k, r["Coefficient"], r["Coefficient_std_error"], r["Coefficient_P_value"])
if max(aud) > 0.01: sys.exit(f"FALLA: SE por bloques no reproduce el de ldsc (desvío {max(aud):.2%})")
d = tau["tms_viejo"][0] - tau["tms_joven"][0]; se = jk_se(tau["tms_viejo"][1] - tau["tms_joven"][1])
lo, hi, p1 = d - 1.645 * se, d + 1.645 * se, stats.norm.sf(d / se)
tj = tau["tms_joven"][0]
if lo > 0: ver = "POSITIVO: compatible con que la edad contribuya al control débil en Zeisel (no prueba que lo explique)"
elif tj <= 0: ver = "NO CONCLUYENTE (τ* joven ≤ 0)"
elif hi < 0.5 * tj: ver = "NULO ESTRECHO: la edad no contribuye de forma importante"
else: ver = "NO CONCLUYENTE (IC ancho: ausencia de evidencia)"
with open(os.path.join(R, "edad_resultado.txt"), "w", encoding="utf-8") as fo:
    for a in ATL:
        t = tau[a]; fo.write(f"{a}: coef {t[2]:.3e} (EE {t[3]:.3e}) P unilateral {t[4]:.3g}; τ* {t[0]:.4f}\n")
    fo.write(f"Δτ* (viejo − joven) = {d:+.4f}; EE jackknife {se:.4f}; límite inferior unilateral 95 % {lo:+.4f}; "
             f"límite superior unilateral 95 % {hi:+.4f}; P unilateral {p1:.3g}; 0,5·τ*(joven) = {0.5*tj:.4f}\n")
    fo.write(f"Veredicto por la regla de las 11:22: {ver}\n")
    fo.write(f"Auditoría: [OK] SE por bloques vs ldsc, desvío máx {max(aud):.2%}; h2 AD {h2:.4f}; M {M:,.0f}\n")
print(open(os.path.join(R, "edad_resultado.txt"), encoding="utf-8").read())
