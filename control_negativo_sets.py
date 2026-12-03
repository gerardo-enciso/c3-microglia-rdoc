# C3 · Control negativo: 20 sets de genes AL AZAR del fondo de Siletti, del mismo tamaño que un top 10 % real.
# Si la tubería no infla, sus P de enriquecimiento deben salir ~uniformes (≈5 % con P < 0,05) en los 4 GWAS.
# Genera un "atlas" falso 'azar' (mismo fondo = mismo control 'todos los genes' que Siletti) para reusar
# anotaciones_ldsc.py y correr_sldsc.py sin cambios. Semilla fija → reproducible.
# Uso: python -P control_negativo_sets.py "<datos_crudos>"
import os, sys, numpy as np
E = os.path.join(sys.argv[1], "especificidad")
fondo = open(os.path.join(E, "siletti_fondo.txt"), encoding="utf-8").read().split("\n")
n = len(open(os.path.join(E, "siletti_top10.tsv"), encoding="utf-8").readline().split("\t")[1].split(","))
rng = np.random.default_rng(20261201)
with open(os.path.join(E, "azar_top10.tsv"), "w", encoding="utf-8") as fh:
    for k in range(20): fh.write(f"Azar_{k:02d}\t" + ",".join(rng.choice(fondo, n, replace=False)) + "\n")
open(os.path.join(E, "azar_fondo.txt"), "w", encoding="utf-8").write("\n".join(fondo))
assert len(set(fondo)) == len(fondo) and n < len(fondo)
print(f"20 sets al azar de {n} genes (de un fondo de {len(fondo)})")
