# Auditoría de datos (puerta dura) + extracción de la región cis de P2RX7, idea Microglía-MR.
# Uso: python -P auditoria_datos.py "<carpeta datos_crudos>"
# Sale con código 1 si algún chequeo FALLA: con FALLA no se extrae ni se corre nada que dependa de ese dato.
# AVISO = problema conocido y manejado (dice cómo). Columnas en MAYÚSCULAS y acceso directo d[col]: si falta una, se cae.
import gzip, os, sys
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
D = sys.argv[1]
OUT = os.path.join(D, "region_p2rx7"); os.makedirs(OUT, exist_ok=True)
CHR, INI, FIN = "12", 120_400_000, 122_700_000          # ventana cis ±1 Mb de P2RX7/P2RX4 (GRCh37)
SNP_REF = {"rs654856": 121603122, "rs507085": 121603118, "rs208303": 121602825}   # bloque top de P2RX7; posiciones GRCh37 esperadas

res = []
def chk(cod, ok, msg, aviso=False):
    res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))

def leer_cabecera(ruta):
    """Devuelve (lineas_meta, nombres_columnas, n_lineas_a_saltar) para formatos PGC con '##' y '#CHROM'."""
    meta, salto = [], 0
    with gzip.open(ruta, "rt", encoding="latin-1") as fh:
        for l in fh:
            if l.startswith("##"): meta.append(l.strip()); salto += 1; continue
            return meta, l.lstrip("#").strip().split(), salto + 1

# Cada GWAS: archivo, separador, columnas mapeadas a un estándar común.
G = {
 "TEPT":       ("gwas_pgc/eur_ptsd_pcs_v4_aug3_2021.vcf.gz", "\t",
                dict(CHR="CHROM", POS="POS", SNP="ID", EA="A1", OA="A2", EAF="FREQ", Z="Z", P="P", N="NEFF")),
 "ANSIEDAD_Q": ("gwas_pgc/pgc-anx2-gadsymptsquant-2026_eur.txt.gz", r"\s+",
                dict(CHR="CHR", POS="BP", SNP="SNP", EA="A1", OA="A2", EAF="FREQ", BETA="BETA", SE="SE", P="P", N="N")),
 "PANICO":     ("gwas_pgc/pgc-panic2019.vcf.tsv.gz", "\t",
                dict(CHR="CHROM", POS="POS", SNP="ID", EA="A1", OA="A2", EAF="FCON", BETA="BETA", SE="SE", P="PVAL", N="NEFFDIV2")),
 "DEPRESION":  ("gwas_pgc/pgc-mdd2025_no23andMe_eur_v3-49-24-11.tsv.gz", "\t",
                dict(CHR="CHROM", POS="POS", SNP="ID", EA="EA", OA="NEA", EAF="FCON", BETA="BETA", SE="SE", P="PVAL", N="NEFF")),
}
VALIDOS = set("ACGT")
region = {}
for nom, (rel, sep, m) in G.items():
    ruta = os.path.join(D, rel)
    meta, cols, salto = leer_cabecera(ruta) if nom != "ANSIEDAD_Q" else ([], None, 0)
    if meta:
        chk(f"B-{nom}", any('GRCh37' in x for x in meta), f"{nom}: cabecera declara GRCh37")
    else:
        chk(f"B-{nom}", False, f"{nom}: sin cabecera de build → se verifica por posición de los SNPs de referencia (chequeo R-{nom})", aviso=True)
    n_tot, p_mal, p_vacio, chr_vacio, partes = 0, 0, 0, set(), []
    for ch in pd.read_csv(ruta, sep=sep, skiprows=salto, names=cols, header=0 if cols is None else None,
                          chunksize=500_000, dtype=str, engine="c", encoding="latin-1"):
        ch.columns = [c.upper() for c in ch.columns]
        x = pd.DataFrame({k: ch[v.upper()] for k, v in m.items()})      # acceso directo: si falta columna, KeyError
        n_tot += len(x)
        p = pd.to_numeric(x["P"], errors="coerce")
        p_mal += int(((p <= 0) | (p > 1)).sum())
        p_vacio += int(p.isna().sum()); chr_vacio |= set(x.loc[p.isna(), "CHR"].astype(str).str.split().str[0])
        pos = pd.to_numeric(x["POS"], errors="coerce")
        partes.append(x[p.notna() & (x["CHR"].astype(str).str.replace("chr", "") == CHR) & (pos >= INI) & (pos <= FIN)])
    r = pd.concat(partes, ignore_index=True)
    for c in ("EA", "OA"): r[c] = r[c].str.upper()
    for c in [k for k in ("POS", "EAF", "BETA", "SE", "Z", "P", "N") if k in r]: r[c] = pd.to_numeric(r[c], errors="coerce")
    chk(f"P-{nom}", p_mal == 0, f"{nom}: {n_tot:,} variantes; P numérico fuera de (0,1]: {p_mal}")
    chk(f"L-{nom}", p_vacio == 0 or (p_vacio < 1e-4 * n_tot and CHR not in chr_vacio),
        f"{nom}: {p_vacio} líneas mal formadas (P ilegible; cromosomas {sorted(chr_vacio) or '-'}); fuera de la región → se excluyen", aviso=True)
    ref = r[r["SNP"].isin(SNP_REF)]
    ok_pos = len(ref) > 0 and all(int(q) == SNP_REF[s] for s, q in zip(ref["SNP"], ref["POS"]))
    chk(f"R-{nom}", ok_pos, f"{nom}: SNPs de referencia presentes {sorted(ref['SNP'])} con posición GRCh37 esperada: {ok_pos}")
    dup = r["SNP"].duplicated().sum()
    chk(f"U-{nom}", dup == 0, f"{nom}: rsID duplicados en la región: {dup}", aviso=dup > 0)
    if dup: r = r.drop_duplicates("SNP", keep=False)      # se marcan y se sacan ambos: no se elige uno a ciegas
    snv = r["EA"].isin(VALIDOS) & r["OA"].isin(VALIDOS)
    chk(f"A-{nom}", not (~snv).any(), f"{nom}: región {len(r)} variantes, {int((~snv).sum())} indels/no-SNV (se excluyen del MR, no del archivo)", aviso=(~snv).any())
    eff = ["BETA", "SE"] if "BETA" in r else ["Z"]
    chk(f"V-{nom}", r[eff].notna().all().all(), f"{nom}: sin efectos vacíos en la región ({'/'.join(eff)})")
    region[nom] = r[snv]

# ---------- Irritabilidad (Neale, UKB campo 1940): variante = chr:pos:ref:alt, sin rsID ----------
ruta = os.path.join(D, "gwas_ukb_neale/1940.gwas.imputed_v3.both_sexes.tsv.bgz")
partes, n_tot = [], 0
for ch in pd.read_csv(ruta, sep="\t", chunksize=1_000_000, dtype=str, compression="gzip"):
    ch.columns = [c.upper() for c in ch.columns]
    n_tot += len(ch)
    v = ch["VARIANT"].str.split(":", expand=True)
    sel = (v[0] == CHR) & (pd.to_numeric(v[1]) >= INI) & (pd.to_numeric(v[1]) <= FIN)
    if sel.any():
        s = ch[sel]; vv = v[sel]
        partes.append(pd.DataFrame({"CHR": vv[0], "POS": pd.to_numeric(vv[1]), "REF": vv[2], "ALT": vv[3],
                                    "BETA": pd.to_numeric(s["BETA"]), "SE": pd.to_numeric(s["SE"]), "P": pd.to_numeric(s["PVAL"]),
                                    "N": pd.to_numeric(s["N_COMPLETE_SAMPLES"]), "EAF": pd.to_numeric(s["MINOR_AF"]),
                                    "BAJA_CONF": s["LOW_CONFIDENCE_VARIANT"]}))
ir = pd.concat(partes, ignore_index=True)
chk("N-IRRIT", n_tot > 10_000_000, f"IRRITABILIDAD: {n_tot:,} variantes (Neale ronda 2)")
chk("V-IRRIT", ir["N"].eq(345231).all(), f"IRRITABILIDAD: N = 345 231 en toda la región ({ir['N'].unique()[:3]})", aviso=True)
bc = (ir["BAJA_CONF"] == "true").sum()
chk("Q-IRRIT", bc == 0, f"IRRITABILIDAD: {bc} variantes de baja confianza en la región → se excluyen", aviso=bc > 0)
chk("E-IRRIT", False, "IRRITABILIDAD: beta referido al alelo ALT (convención Neale; supuesto documentado, no verificado en el archivo)", aviso=True)
ir = ir[(ir["BAJA_CONF"] == "false") & ir["REF"].isin(VALIDOS) & ir["ALT"].isin(VALIDOS)]
# rsID por posición, usando la región de ansiedad (mismo build GRCh37, verificado arriba)
mapa = region["ANSIEDAD_Q"][["POS", "SNP", "EA", "OA"]]
ir = ir.merge(mapa, on="POS", how="inner")
ir = ir[((ir["ALT"] == ir["EA"]) & (ir["REF"] == ir["OA"])) | ((ir["ALT"] == ir["OA"]) & (ir["REF"] == ir["EA"]))]
ir = ir.drop_duplicates("SNP", keep=False)
ir = ir.rename(columns={"ALT": "EA_", "REF": "OA_"}).drop(columns=["EA", "OA"]).rename(columns={"EA_": "EA", "OA_": "OA"})
chk("M-IRRIT", len(ir) > 1000, f"IRRITABILIDAD: {len(ir)} variantes con rsID asignado por posición y alelos concordantes")
region["IRRITABILIDAD"] = ir

# ---------- Exposición: meta-eQTL de microglía ----------
me = pd.read_csv(os.path.join(D, "meta_eqtl/meta_microglia_P2RX7_P2RX4_NLRP3.csv"))
me.columns = [c.upper() for c in me.columns]
chk("U-META", not me.duplicated(["TRAIT", "VARIANT"]).any(), "META-eQTL: (gen, variante) únicos")
chk("V-META", me["ZSCORE"].notna().all() and me["WEIGHT"].gt(0).all(), "META-eQTL: Z y N válidos")
me = me[me["TRAIT"].isin(["P2RX7", "P2RX4"])].copy()
me["EA"], me["OA"] = me["ALLELE1"].str.upper(), me["ALLELE2"].str.upper()     # METAL: Z referido a Allele1
me = me[me["EA"].isin(VALIDOS) & me["OA"].isin(VALIDOS)]
chk("A-META", False, "META-eQTL: Z referido a Allele1 (convención METAL; supuesto documentado)", aviso=True)
chk("F-META", me["AF"].notna().all(), f"META-eQTL: frecuencia alélica presente en {me['AF'].notna().mean():.0%} de las variantes", aviso=True)

print("\n=== AUDITORÍA ===")
for e, c, msg in res: print(f"[{e}] {c}: {msg}")
n_f = sum(e == "FALLA" for e, _, _ in res); n_a = sum(e == "AVISO" for e, _, _ in res)
print(f"\nResumen: {len(res)-n_f-n_a} OK · {n_a} AVISO · {n_f} FALLA")
if n_f:
    print("Hay FALLAS: no se extrae la región ni se corre el MR."); sys.exit(1)
for nom, r in region.items(): r.to_csv(os.path.join(OUT, f"{nom}.csv"), index=False)
me.to_csv(os.path.join(OUT, "EXPOSICION_meta_eqtl.csv"), index=False)
print(f"Regiones guardadas en {OUT}")
