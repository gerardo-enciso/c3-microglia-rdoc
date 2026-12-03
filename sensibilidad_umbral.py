# C3 · Sensibilidad del umbral de especificidad (plan fijado el 2026-12-02 04:04, antes de correr):
# microglía con top 5 % y top 20 % (vs 10 % principal), Siletti y Emani. Solo se anota microglía (+ control "todos los genes"):
# en LDSC-SEG cada tipo celular se prueba por separado frente a baseline + control, así que los demás no cambian su resultado.
# Escribe especificidad/<atlas>_p<pct>_top10.tsv (nombre que espera anotaciones_ldsc.py) y su fondo.
# Uso: python -P sensibilidad_umbral.py "<datos_crudos>"
import os, sys, shutil
import pandas as pd
E = os.path.join(sys.argv[1], "especificidad")
for atlas in ["siletti", "emani"]:
    spec = pd.read_csv(os.path.join(E, f"{atlas}_especificidad.csv.gz"), index_col=0)
    mic = [c for c in spec.columns if "icro" in c]; assert len(mic) == 1, mic
    orig = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1].split(",") for l in open(os.path.join(E, f"{atlas}_top10.tsv"), encoding="utf-8")}
    k = [c for c in orig if "icro" in c][0]
    assert set(spec[mic[0]].nlargest(int(round(0.10 * len(spec)))).index) == set(orig[k]), f"{atlas}: el 10 % recalculado no coincide con el original"
    for pct in (5, 20):
        top = spec[mic[0]].nlargest(int(round(pct / 100 * len(spec)))).index
        a = f"{atlas}_p{pct}"
        open(os.path.join(E, f"{a}_top10.tsv"), "w", encoding="utf-8").write(k + "\t" + ",".join(top) + "\n")
        shutil.copy(os.path.join(E, f"{atlas}_fondo.txt"), os.path.join(E, f"{a}_fondo.txt"))
        print(f"{a}: {len(top)} genes de {len(spec)} (microglía = {k})")
