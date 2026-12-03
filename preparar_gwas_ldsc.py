# C3 · Prepara los GWAS para S-LDSC (equivalente auditable a munge_sumstats.py de LDSC).
# Reglas: solo SNPs de HapMap3 sin MHC. OJO (2026-12-02): la armonización de alelos ("if H1 in x") NUNCA se ejecutó (la lista HM3 no trae alelos);
# sin efecto en h2/S-LDSC (usan Z²); para rg se filtra aparte contra los .bim de 1000G (2 SNPs fuera en ansiedad, 0 en el resto);
# fuera los palindrómicos (A/T, C/G); MAF > 1 % cuando hay frecuencia; INFO > 0,9 cuando hay INFO; Z = BETA/SE o Z directo.
# Salida: <nombre>.sumstats.gz con columnas SNP A1 A2 Z N (formato LDSC).
# Uso: python -P preparar_gwas_ldsc.py "<datos_crudos>"
import os, sys, gzip
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
D = sys.argv[1]
OUT = os.path.join(D, "ldsc_sumstats"); os.makedirs(OUT, exist_ok=True)
hm3 = pd.read_csv(os.path.join(D, "ldsc_ref/hm3_no_MHC.list.txt"), sep=r"\s+", header=None, names=["SNP"])
PAL = {frozenset("AT"), frozenset("CG")}
res = []
def chk(cod, ok, msg, aviso=False): res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))
chk("HM3", hm3["SNP"].str.startswith("rs").all() and hm3["SNP"].is_unique, f"lista HM3 sin MHC: {len(hm3):,} rsID únicos")
chk("HM3-al", False, "la lista HM3 no trae alelos: no se armoniza contra ella (en S-LDSC de un solo rasgo se usa Z², así que el signo no afecta)", aviso=True)

def leer(ruta, sep):
    salto, cols = 0, None
    with gzip.open(ruta, "rt", encoding="latin-1") as fh:
        for l in fh:
            if l.startswith("##"): salto += 1; continue
            cols = l.lstrip("#").strip().split(); salto += 1; break
    return pd.read_csv(ruta, sep=sep, skiprows=salto, names=cols, header=None, dtype=str, engine="c", encoding="latin-1")

G = {  # nombre: (ruta, sep, SNP, EA, OA, efecto (BETA/SE o Z), N, FREQ, INFO)
 "amenaza_sostenida_ansiedadQ": ("gwas_pgc/pgc-anx2-gadsymptsquant-2026_eur.txt.gz", r"\s+", "SNP", "A1", "A2", ("BETA", "SE"), "N", "FREQ", None),
 "perdida_depresion":           ("gwas_pgc/pgc-mdd2025_no23andMe_eur_v3-49-24-11.tsv.gz", "\t", "ID", "EA", "NEA", ("BETA", "SE"), "NEFF", "FCON", "IMPINFO"),
 "ancla_TEPT":                  ("gwas_pgc/eur_ptsd_pcs_v4_aug3_2021.vcf.gz", "\t", "ID", "A1", "A2", ("Z",), "NEFF", "FREQ", None),
 # Decisión (2026-11-30, opción D): pánico 2019 solo DESCRIPTIVO, fuera de la comparación formal (2147 casos).
 # N efectivo = 2 × NEFFDIV2 (= 4 / (1/casos + 1/controles)). Las 324 líneas mal formadas del cromosoma 9 caen por P/Z no numérico.
 "descriptivo_amenaza_aguda_panico": ("gwas_pgc/pgc-panic2019.vcf.tsv.gz", "\t", "ID", "A1", "A2", ("BETA", "SE"), "NEFFDIV2", "FCON", "IMPINFO"),
 # CONTROL POSITIVO (2026-12-01): Alzheimer → microglía. Bellenguez 2022 (GCST90027158, GRCh38; cruce por rsID HM3).
 # N efectivo por SNP = 4 / (1/casos + 1/controles). AVISO: incluye casos por proxy de UKB.
 "control_positivo_alzheimer": ("gwas_alzheimer/GCST90027158_buildGRCh38.tsv.gz", "\t", "VARIANT_ID", "EFFECT_ALLELE", "OTHER_ALLELE", ("BETA", "SE"), "NEFF_CC", "EFFECT_ALLELE_FREQUENCY", None),
}
SOLO = sys.argv[2:]                                              # opcional: nombres a procesar
for nom, (rel, sep, s, ea, oa, ef, n, fq, info) in G.items():
    if SOLO and nom not in SOLO: continue
    d = leer(os.path.join(D, rel), sep)
    d.columns = [c.upper() for c in d.columns]
    d = d.rename(columns={"STANDARD_ERROR": "SE"})
    if n == "NEFF_CC": d["NEFF_CC"] = 4 / (1 / pd.to_numeric(d["N_CASES"], errors="coerce") + 1 / pd.to_numeric(d["N_CONTROLS"], errors="coerce"))
    x = pd.DataFrame({"SNP": d[s], "A1": d[ea].str.upper(), "A2": d[oa].str.upper(), "N": pd.to_numeric(d[n], errors="coerce")})
    if n == "NEFFDIV2": x["N"] = 2 * x["N"]
    x["Z"] = pd.to_numeric(d["Z"], errors="coerce") if ef == ("Z",) else pd.to_numeric(d["BETA"], errors="coerce") / pd.to_numeric(d["SE"], errors="coerce")
    if fq: f = pd.to_numeric(d[fq], errors="coerce"); x = x[(np.minimum(f, 1 - f) > 0.01) | f.isna()]
    if info: i = pd.to_numeric(d[info], errors="coerce"); x = x[(i > 0.9) | i.isna()]
    n0 = len(x)
    x = x.merge(hm3, on="SNP")
    if "H1" in x:
        igual = (x["A1"] == x["H1"]) & (x["A2"] == x["H2"]); inv = (x["A1"] == x["H2"]) & (x["A2"] == x["H1"])
        x = x[igual | inv]
    x = x[[frozenset((a, b)) not in PAL for a, b in zip(x["A1"], x["A2"])]]
    x = x[np.isfinite(x["Z"]) & (x["N"] > 0)].drop_duplicates("SNP", keep=False)
    chk(f"H-{nom}", len(x) > 900_000, f"{nom}: {len(x):,} SNPs HM3 utilizables (de {n0:,} tras MAF/INFO)")
    chi2 = (x["Z"] ** 2).mean()
    chk(f"C-{nom}", chi2 > 1.02, f"{nom}: media de χ² = {chi2:.3f} (LDSC recomienda > 1,02); N mediano {x['N'].median():,.0f}")
    x[["SNP", "A1", "A2", "Z", "N"]].to_csv(os.path.join(OUT, f"{nom}.sumstats.gz"), sep="\t", index=False, compression="gzip")

# Irritabilidad: se usa el extracto rsID-asignado no sirve (solo región); se arma por posición con el mapa HM3 de 1000G
chk("I-IRRIT", False, "recompensa_frustrada_irritabilidad: pendiente; requiere asignar rsID genome-wide a Neale (chr:pos:ref:alt) usando los .bim de 1000G fase 3", aviso=True)
chk("F-FEAR", False, "amenaza_aguda_fear (Ter Kuile 2026): datos inaccesibles (DOI de Zenodo 404)", aviso=True)

print("\n=== AUDITORÍA GWAS PARA S-LDSC ===")
for e_, c, m in res: print(f"[{e_}] {c}: {m}")
nf = sum(e_ == "FALLA" for e_, _, _ in res); na = sum(e_ == "AVISO" for e_, _, _ in res)
print(f"Resumen: {len(res)-nf-na} OK · {na} AVISO · {nf} FALLA")
sys.exit(1 if nf else 0)
