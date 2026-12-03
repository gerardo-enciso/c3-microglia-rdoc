# C3 · Correlación genética (LDSC --rg, Bulik-Sullivan 2015) entre los 4 proxies con h2 z > 7.
# Pánico (z 2,2) y Alzheimer (control) fuera: rg con h2 z < 4 es inestable.
# Uso (desde scripts): ..\herramientas\venv_ldsc\Scripts\python.exe correr_rg.py ..\datos_crudos ..\herramientas
import os, sys, subprocess, re
D, H = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
LDSC = os.path.join(H, "ldsc", "ldsc.py")
W = os.path.join(D, "ldsc_ref", "1000G_Phase3_weights_hm3_no_MHC", "weights.hm3_noMHC.")
T = ["amenaza_sostenida_ansiedadQ", "perdida_depresion", "recompensa_frustrada_irritabilidad", "ancla_TEPT"]
S = lambda t: os.path.join(D, "ldsc_sumstats_rg", f"{t}.sumstats.gz")  # filtrados a alelos compatibles con 1000G
OUT = os.path.join(D, "resultados_rg"); os.makedirs(OUT, exist_ok=True)
filas = []
for i, t in enumerate(T[:-1]):
    out = os.path.join(OUT, f"rg_{t}")
    if not os.path.exists(out + ".log"):
        r = subprocess.run([sys.executable, LDSC, "--rg", ",".join(S(x) for x in T[i:]), "--ref-ld-chr", W, "--w-ld-chr", W, "--out", out])
        if r.returncode: sys.exit(f"ldsc falló: {out}.log")
    log = open(out + ".log", encoding="cp1252").read()
    tabla = log.split("Summary of Genetic Correlation Results")[1].strip().splitlines()
    filas += [l for l in tabla[1:] if l.count(".sumstats.gz") == 2]
    cab = tabla[0]
with open(os.path.join(OUT, "rg_todos.tsv"), "w", encoding="utf-8") as fh:
    fh.write("\t".join(cab.split()) + "\n")
    for l in filas:  # las rutas tienen espacios: se parte por ".sumstats.gz"
        a, b, num = l.split(".sumstats.gz")
        fh.write("\t".join([os.path.basename(a.strip()), os.path.basename(b.strip())] + num.split()) + "\n")
print(open(os.path.join(OUT, "rg_todos.tsv"), encoding="utf-8").read())
