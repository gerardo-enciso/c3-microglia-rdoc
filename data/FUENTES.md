# Fuentes de datos y verificación

Ningún dato se redistribuye. Cada archivo se descarga de su fuente y se verifica con `SHA256SUMS.txt` (los archivos de Tabula Muris Senis coinciden además con el MD5 que publica figshare). Las rutas del `SHA256SUMS.txt` son relativas a la carpeta del proyecto (ver "Estructura" en el README). Estado de los enlaces: comprobados el 2026-12-03, salvo que se indique.

## GWAS (estadísticos resumidos, ancestría europea)

| Rol | Archivo | Fuente |
|---|---|---|
| Ansiedad generalizada (hipótesis) | `pgc-anx2-gadsymptsquant-2026_eur.txt.gz` | Skelton 2026. figshare: https://ndownloader.figshare.com/files/62613733 (README del GWAS: `.../files/62613727`) |
| TEPT (ancla) | `eur_ptsd_pcs_v4_aug3_2021.vcf.gz` | Nievergelt 2024. figshare: https://ndownloader.figshare.com/files/47850151 (README: `.../files/52065149`) |
| Depresión (pérdida) | `pgc-mdd2025_no23andMe_eur_v3-49-24-11.tsv.gz` | PGC-MDD 2025, versión sin 23andMe. Página de descargas del PGC: https://pgc.unc.edu/for-researchers/download-results/ |
| Pánico (descriptivo) | `pgc-panic2019.vcf.tsv.gz` | Forstner 2021. Página de descargas del PGC: https://pgc.unc.edu/for-researchers/download-results/ |
| Irritabilidad (recompensa frustrada) | `1940.gwas.imputed_v3.both_sexes.tsv.bgz` | Neale Lab, UK Biobank ronda 2, campo 1940. https://broad-ukb-sumstats-us-east-1.s3.amazonaws.com/round2/additive-tsvs/1940.gwas.imputed_v3.both_sexes.tsv.bgz |
| Alzheimer (control positivo) | `GCST90027158_buildGRCh38.tsv.gz` | Bellenguez 2022, GWAS Catalog GCST90027158. https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90027001-GCST90028000/GCST90027158/GCST90027158_buildGRCh38.tsv.gz |

## Atlas de expresión

| Atlas | Archivo | Fuente |
|---|---|---|
| Siletti 2023 (principal) | `siletti_agg.loom` (`adult_human_20221007_Pool_Clean.agg.loom`) | Enlace de los autores: https://www.dropbox.com/scl/fi/tptj8x85e2cxqeycfiuv2/adult_human_20221007_Pool_Clean.agg.loom?rlkey=ou88fbu0exgn6okh4h3hrqfub&st=4p0jfd91&dl=1 |
| Siletti: superclusters | `cluster_annotation.xlsx` | https://raw.githubusercontent.com/linnarsson-lab/adult-human-brain/main/tables/cluster_annotation.xlsx |
| Emani 2024 (replicación) | `emani_pseudobulk_expr.zip` | https://brainscope.gersteinlab.org/data/pseudobulk_expr.zip |
| Zeisel 2018 (ratón) | `4fae8193-5b72-4bbb-956e-a3532ef70c32.h5ad` | CELLxGENE: https://datasets.cellxgene.cziscience.com/4fae8193-5b72-4bbb-956e-a3532ef70c32.h5ad |
| Ortólogos ratón–humano | `HOM_MouseHumanSequence.rpt` | MGI: https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt |
| Tabula Muris Senis (edad) | `…-Brain_Myeloid.h5ad`, `…-Brain_Non-Myeloid.h5ad` | figshare 12654728 (doi 10.6084/m9.figshare.12654728.v1): archivos https://ndownloader.figshare.com/files/23872886 y https://ndownloader.figshare.com/files/23872787 |

## Referencias de LDSC, genes y MAGMA

| Insumo | Fuente |
|---|---|
| Baseline v1.2, pesos HM3 sin MHC, frecuencias, plink 1000G fase 3 y lista HM3 | Zenodo 10515792: `https://zenodo.org/records/10515792/files/<archivo>?download=1` con `1000G_Phase3_baseline_v1.2_ldscores.tgz`, `1000G_Phase3_weights_hm3_no_MHC.tgz`, `hm3_no_MHC.list.txt`, `1000G_Phase3_frq.tgz` y `1000G_Phase3_plinkfiles.tgz` |
| Coordenadas génicas NCBI37.3 | https://ctg.cncr.nl/software/MAGMA/aux_files/NCBI37.3.zip |
| MAGMA v1.10 (binario de Windows) | https://cncr.nl/research/magma/ (el enlace del binario es de la página; no se pudo verificar la URL directa) |
| Referencia 1000G EUR para MAGMA | https://ctg.cncr.nl/software/MAGMA/ref_data/g1000_eur.zip |
| ldsc (bifurcación CBIIT, Python 3) | https://github.com/CBIIT/ldsc, commit `1f09cf0c5e61a38a281016fefcc1e0583cc78402` |

## Descarga en paralelo (opcional)

Con `aria2c -x4 -d datos_crudos/<subcarpeta> <url>` o `aria2c -i lista.txt`. Después de descargar:

```powershell
sha256sum -c data/SHA256SUMS.txt
```
