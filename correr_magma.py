"""
Sensibilidad MAGMA (regla fijada 2026-12-02 11:04, antes de correr).
Gene-set competitivo unilateral; mismo top 10 % de Micro-PVM que S-LDSC; ventana ±100 kb; Siletti y Emani;
GWAS: ansiedad (hipótesis) y Alzheimer (control positivo). Mismas variantes que S-LDSC (sumstats LDSC, HM3).
Universo de genes = fondo del atlas ∩ gene.loc NCBI37.3 (equivalente al control "todos los genes" de S-LDSC;
parámetro de implementación). P de cada SNP = 2·Φ(-|Z|).
Salida de auditoría: OK / AVISO / FALLA. Con una FALLA, sale con error y no se reporta nada.
Uso: python correr_magma.py
"""
import gzip, math, os, subprocess, sys

R = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(R, "..", "datos_crudos")
M = os.path.join(D, "magma")
EXE = os.path.join(M, "bin", "magma.exe")
REF = os.path.join(M, "g1000_eur")
LOC = os.path.join(R, "..", "herramientas", "NCBI37.3.gene.loc")
OUT = os.path.join(D, "resultados_magma")
os.makedirs(OUT, exist_ok=True)
ATLAS = {"siletti": "Microglia", "emani": "Micro.PVM"}  # nombre del grupo Micro-PVM en cada top10
GWAS = {"ansiedad": "amenaza_sostenida_ansiedadQ", "alzheimer": "control_positivo_alzheimer"}
estado = {"OK": 0, "AVISO": 0, "FALLA": 0}

def rep(nivel, msg):
    estado[nivel] += 1
    print(f"[{nivel}] {msg}")
    if nivel == "FALLA":
        sys.exit(f"FALLA: {msg}")

def magma(*args):
    r = subprocess.run([EXE, *args], capture_output=True, text=True)
    if r.returncode != 0:
        rep("FALLA", f"magma {' '.join(args[:2])}: {r.stdout[-400:]}{r.stderr[-400:]}")

# gene.loc: símbolo -> fila (símbolos duplicados se descartan)
loc_rows, simb_cnt = {}, {}
for line in open(LOC, encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    simb_cnt[f[5]] = simb_cnt.get(f[5], 0) + 1
    loc_rows[f[5]] = line
loc_rows = {s: l for s, l in loc_rows.items() if simb_cnt[s] == 1}

# Archivos de P por GWAS (mismas variantes que S-LDSC)
for g, base in GWAS.items():
    dst = os.path.join(OUT, f"{g}.pval")
    if os.path.exists(dst):
        continue
    n = 0
    with gzip.open(os.path.join(D, "ldsc_sumstats", f"{base}.sumstats.gz"), "rt") as fi, open(dst, "w") as fo:
        h = fi.readline().split()
        iS, iZ, iN = h.index("SNP"), h.index("Z"), h.index("N")
        fo.write("SNP\tP\tN\n")
        for line in fi:
            x = line.split()
            if x[iZ] in ("NA", "nan", ""):
                continue
            z = float(x[iZ])
            fo.write(f"{x[iS]}\t{math.erfc(abs(z) / math.sqrt(2))}\t{x[iN]}\n")
            n += 1
    rep("OK" if n > 900_000 else "FALLA", f"{g}: {n} SNPs con P")
rep("AVISO", "solo SNPs de HapMap3 (los de S-LDSC): coherente con la regla (solo cambia el método); menor cobertura que un MAGMA con el GWAS completo")

def sal(base, ext):  # MAGMA para Windows agrega ".txt" a algunas salidas
    return base + ext if os.path.exists(base + ext) else base + ext + ".txt"

from concurrent.futures import ThreadPoolExecutor
res, tareas = [], []
for a, grupo in ATLAS.items():
    fondo = [s for s in open(os.path.join(D, "especificidad", f"{a}_fondo.txt"), encoding="utf-8").read().split() if s]
    univ = [s for s in fondo if s in loc_rows]
    frac = len(univ) / len(fondo)
    rep("OK" if frac > 0.8 else "FALLA", f"{a}: {len(univ)}/{len(fondo)} genes del fondo con locus único en NCBI37.3 ({frac:.1%})")
    loc_a = os.path.join(OUT, f"{a}.gene.loc")
    with open(loc_a, "w", encoding="utf-8") as fo:
        fo.writelines(loc_rows[s] for s in univ)
    top = None
    for line in open(os.path.join(D, "especificidad", f"{a}_top10.tsv"), encoding="utf-8"):
        k, v = line.rstrip("\n").split("\t")
        if k == grupo:
            top = [s for s in v.split(",") if s]
    if top is None:
        rep("FALLA", f"{a}: grupo {grupo} no está en el top10")
    ent = [loc_rows[s].split("\t")[0] for s in top if s in loc_rows]
    rep("OK" if len(ent) / len(top) > 0.7 else "FALLA", f"{a}: Micro-PVM top10 {len(ent)}/{len(top)} genes mapeados a Entrez")
    sets = os.path.join(OUT, f"{a}.sets")
    open(sets, "w").write("Micro_PVM " + " ".join(ent) + "\n")
    ann = os.path.join(OUT, f"{a}_annot")
    if not os.path.exists(sal(ann, ".genes.annot")):
        magma("--annotate", "window=100,100", "--snp-loc", REF + ".bim", "--gene-loc", loc_a, "--out", ann)
    for g in GWAS:
        gen = os.path.join(OUT, f"{a}_{g}")
        if not os.path.exists(sal(gen, ".genes.raw")):
            tareas.append(("--bfile", REF, "--pval", os.path.join(OUT, f"{g}.pval"), "ncol=N",
                           "--gene-annot", sal(ann, ".genes.annot"), "--out", gen))
with ThreadPoolExecutor(3) as ex:  # análisis por gen en paralelo (~40 min cada uno)
    list(ex.map(lambda t: magma(*t), tareas))
for a in ATLAS:
    sets = os.path.join(OUT, f"{a}.sets")
    for g in GWAS:
        gen = os.path.join(OUT, f"{a}_{g}")
        gsa = os.path.join(OUT, f"{a}_{g}_gsa")
        magma("--gene-results", sal(gen, ".genes.raw"), "--set-annot", sets, "--out", gsa)
        txt = open(sal(gsa, ".gsa.out")).read()
        direc = [l for l in txt.splitlines() if "TEST_DIRECTION" in l]
        rep("OK" if direc and "one-sided, positive (set" in direc[0] else "FALLA", f"{a}/{g}: dirección de la prueba = {direc}")
        filas = [l.split() for l in txt.splitlines() if l and not l.startswith("#")]
        h, v = filas[0], filas[1]
        d = dict(zip(h, v))
        res.append((a, g, int(d["NGENES"]), float(d["BETA"]), float(d["SE"]), float(d["P"])))

with open(os.path.join(OUT, "magma_resultados.tsv"), "w") as fo:
    fo.write("ATLAS\tGWAS\tNGENES\tBETA\tSE\tP_unilateral\n")
    for r in res:
        fo.write("\t".join(map(str, r)) + "\n")
print(f"\nAuditoría MAGMA: {estado['OK']} OK · {estado['AVISO']} AVISO · {estado['FALLA']} FALLA")
for r in res:
    print("%-8s %-9s n=%-4d beta=%+.4f se=%.4f P=%.4g" % r)
