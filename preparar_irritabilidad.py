# C3 · Irritabilidad (Neale, UKB campo 1940) → formato LDSC. Neale trae "chr:pos:ref:alt" (GRCh37) sin rsID:
# se asigna rsID por posición + alelos usando los .bim de 1000G fase 3 (GRCh37), solo SNPs HM3 sin MHC.
# Reglas: fuera variantes de baja confianza, MAF ≤ 1 %, palindrómicos y posiciones con alelos que no calzan.
# Uso: python -P preparar_irritabilidad.py "<datos_crudos>"
import os, sys
import numpy as np, pandas as pd
sys.stdout.reconfigure(encoding="utf-8")
D = sys.argv[1]
hm3 = set(pd.read_csv(os.path.join(D, "ldsc_ref/hm3_no_MHC.list.txt"), header=None)[0])
bim = pd.concat([pd.read_csv(os.path.join(D, f"ldsc_ref/1000G_EUR_Phase3_plink/1000G.EUR.QC.{c}.bim"), sep="\t", header=None,
                             names=["CHR", "SNP", "CM", "POS", "B1", "B2"], dtype={"CHR": str}) for c in range(1, 23)])
bim = bim[bim["SNP"].isin(hm3)]
bim["K"] = bim["CHR"] + ":" + bim["POS"].astype(str)
bim = bim.drop_duplicates("K", keep=False)
res = []
def chk(cod, ok, msg, aviso=False): res.append(("OK   " if ok else ("AVISO" if aviso else "FALLA"), cod, msg))
chk("BIM", len(bim) > 1_100_000, f"1000G .bim ∩ HM3: {len(bim):,} posiciones únicas")
partes = []
for ch in pd.read_csv(os.path.join(D, "gwas_ukb_neale/1940.gwas.imputed_v3.both_sexes.tsv.bgz"), sep="\t", chunksize=2_000_000,
                      dtype=str, compression="gzip"):
    ch.columns = [c.upper() for c in ch.columns]
    v = ch["VARIANT"].str.split(":", expand=True)
    k = v[0] + ":" + v[1]
    sel = k.isin(bim["K"]) & (ch["LOW_CONFIDENCE_VARIANT"] == "false") & (pd.to_numeric(ch["MINOR_AF"]) > 0.01)
    if sel.any():
        partes.append(pd.DataFrame({"K": k[sel], "REF": v[2][sel], "ALT": v[3][sel], "BETA": pd.to_numeric(ch.loc[sel, "BETA"]),
                                    "SE": pd.to_numeric(ch.loc[sel, "SE"]), "N": pd.to_numeric(ch.loc[sel, "N_COMPLETE_SAMPLES"])}))
x = pd.concat(partes, ignore_index=True).merge(bim[["K", "SNP", "B1", "B2"]], on="K")
calza = ((x["REF"] == x["B1"]) & (x["ALT"] == x["B2"])) | ((x["REF"] == x["B2"]) & (x["ALT"] == x["B1"]))
chk("A-IRRIT", calza.mean() > 0.95, f"alelos Neale vs 1000G concordantes en {calza.mean():.1%} de las posiciones (las demás se excluyen)")
x = x[calza]
x = x[[frozenset((a, b)) not in ({frozenset('AT'), frozenset('CG')}) for a, b in zip(x["REF"], x["ALT"])]].drop_duplicates("SNP", keep=False)
x["Z"] = x["BETA"] / x["SE"]
x = x[np.isfinite(x["Z"])]
chk("H-IRRIT", len(x) > 900_000, f"recompensa_frustrada_irritabilidad: {len(x):,} SNPs HM3 utilizables")
chi2 = (x["Z"] ** 2).mean()
chk("C-IRRIT", chi2 > 1.02, f"media de χ² = {chi2:.3f}; N = {x['N'].median():,.0f}")
chk("E-IRRIT", False, "efecto referido a ALT (convención Neale); en S-LDSC de un rasgo el signo no afecta", aviso=True)
out = os.path.join(D, "ldsc_sumstats/recompensa_frustrada_irritabilidad.sumstats.gz")
x.rename(columns={"ALT": "A1", "REF": "A2"})[["SNP", "A1", "A2", "Z", "N"]].to_csv(out, sep="\t", index=False, compression="gzip")
print("\n=== AUDITORÍA IRRITABILIDAD ===")
for e_, c, m in res: print(f"[{e_}] {c}: {m}")
nf = sum(e_ == "FALLA" for e_, _, _ in res); na = sum(e_ == "AVISO" for e_, _, _ in res)
print(f"Resumen: {len(res)-nf-na} OK · {na} AVISO · {nf} FALLA"); sys.exit(1 if nf else 0)
