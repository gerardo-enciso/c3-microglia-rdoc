# C3 · Corre S-LDSC (LDSC-SEG, Finucane 2018) con CBIIT/ldsc (Python 3).
# Pasos:
#  1) junta las anotaciones "thin" de cada tipo celular en un solo archivo por cromosoma (CHR BP SNP CM + columnas);
#  2) calcula LD scores de todas las columnas a la vez (1 corrida de ldsc --l2 por cromosoma y atlas, 4 en paralelo);
#  3) separa los LD scores por tipo celular y arma el archivo .ldcts (tipo celular + control "todos los genes");
#  4) corre --h2 (heredabilidad, chequeo de poder) y --h2-cts (enriquecimiento por tipo celular) para cada GWAS.
# Uso (desde la carpeta scripts):  ..\herramientas\venv_ldsc\Scripts\python.exe correr_sldsc.py ..\datos_crudos ..\herramientas
import os, sys, gzip, glob, subprocess
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
D, H = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
PY = sys.executable
LDSC = os.path.join(H, "ldsc", "ldsc.py")
REF = os.path.join(D, "ldsc_ref")
PLINK = os.path.join(REF, "1000G_EUR_Phase3_plink", "1000G.EUR.QC.{c}")
HM3 = os.path.join(REF, "hm3_no_MHC.list.txt")
BASE = os.path.join(REF, "baseline_v1.2", "baseline.")
W = os.path.join(REF, "1000G_Phase3_weights_hm3_no_MHC", "weights.hm3_noMHC.")
ATLAS = sys.argv[3:] or ["siletti", "emani"]                    # opcional: atlas a correr (p. ej. azar)
GWAS = sorted(glob.glob(os.path.join(D, "ldsc_sumstats", "*.sumstats.gz")))
RES = os.path.join(D, "resultados_sldsc"); os.makedirs(RES, exist_ok=True)

def corre(args, log, cwd=None):
    with open(log, "w", encoding="utf-8") as fh:
        r = subprocess.run([PY, LDSC] + args, stdout=fh, stderr=subprocess.STDOUT, cwd=cwd)
    if r.returncode: raise RuntimeError(f"ldsc falló, ver {log}")

def ldscores(atlas, c):
    A = os.path.join(D, "ldsc_annot", atlas); L = os.path.join(D, "ldscores", atlas); os.makedirs(L, exist_ok=True)
    multi = os.path.join(L, f"multi.{c}")
    if os.path.exists(multi + ".l2.ldscore.gz"): return
    bim = pd.read_csv(PLINK.format(c=c) + ".bim", sep="\t", header=None, names=["CHR", "SNP", "CM", "BP", "A1", "A2"])
    cts = sorted({os.path.basename(p).rsplit(".", 3)[0] for p in glob.glob(os.path.join(A, f"*.{c}.annot.gz"))})
    an = bim[["CHR", "BP", "SNP", "CM"]].copy()
    for ct in cts:
        col = pd.read_csv(os.path.join(A, f"{ct}.{c}.annot.gz"))["ANNOT"].values
        assert len(col) == len(an), f"{atlas} {ct} chr{c}: anotación no coincide con el .bim"
        an[ct] = col
    an.to_csv(multi + ".annot.gz", sep="\t", index=False, compression="gzip")
    corre(["--l2", "--bfile", PLINK.format(c=c), "--ld-wind-cm", "1", "--annot", multi + ".annot.gz",
           "--out", multi, "--print-snps", HM3], multi + ".log")

def separar(atlas):
    L = os.path.join(D, "ldscores", atlas)
    cts = None
    for c in range(1, 23):
        m = pd.read_csv(os.path.join(L, f"multi.{c}.l2.ldscore.gz"), sep="\t")
        M = open(os.path.join(L, f"multi.{c}.l2.M")).read().split(); M5 = open(os.path.join(L, f"multi.{c}.l2.M_5_50")).read().split()
        cts = [x[:-2] for x in m.columns if x.endswith("L2")]
        for i, ct in enumerate(cts):
            m[["CHR", "SNP", "BP", ct + "L2"]].rename(columns={ct + "L2": "L2"}).to_csv(
                os.path.join(L, f"{ct}.{c}.l2.ldscore.gz"), sep="\t", index=False, compression="gzip")
            open(os.path.join(L, f"{ct}.{c}.l2.M"), "w").write(M[i] + "\n")
            open(os.path.join(L, f"{ct}.{c}.l2.M_5_50"), "w").write(M5[i] + "\n")
    with open(os.path.join(L, f"{atlas}.ldcts"), "w") as fh:
        for ct in cts:
            if ct != "CONTROL_todos_los_genes": fh.write(f"{ct}\t{ct}.,CONTROL_todos_los_genes.\n")  # relativas: ldsc parte el .ldcts por espacios; se corre con cwd=L
    return os.path.join(L, f"{atlas}.ldcts")

if __name__ == "__main__":
    print("GWAS:", [os.path.basename(g) for g in GWAS])
    for a in ATLAS:
        with ThreadPoolExecutor(4) as ex: list(ex.map(lambda c: ldscores(a, c), range(1, 23)))
        print(f"LD scores listos: {a}")
    ldcts = {a: separar(a) for a in ATLAS}
    for g in GWAS:
        t = os.path.basename(g).replace(".sumstats.gz", "")
        if not os.path.exists(os.path.join(RES, f"h2_{t}.log")):
            corre(["--h2", g, "--ref-ld-chr", BASE, "--w-ld-chr", W, "--out", os.path.join(RES, f"h2_{t}")], os.path.join(RES, f"h2_{t}.corrida.log"))
        for a in ATLAS:
            if os.path.exists(os.path.join(RES, f"cts_{a}_{t}.cell_type_results.txt")): continue  # ya corrido
            corre(["--h2-cts", g, "--ref-ld-chr", BASE, "--ref-ld-chr-cts", ldcts[a], "--w-ld-chr", W,
                   "--out", os.path.join(RES, f"cts_{a}_{t}")], os.path.join(RES, f"cts_{a}_{t}.corrida.log"), cwd=os.path.dirname(ldcts[a]))
        print(f"listo: {t}")
    print("Terminado. Resultados en", RES)
