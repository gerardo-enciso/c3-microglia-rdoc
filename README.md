# C3 · Enriquecimiento de heredabilidad por tipo celular en proxies de constructos RDoC de valencia negativa

Código de análisis del manuscrito. Se usan solo estadísticos resumidos de GWAS públicos y atlas de expresión públicos: no hay datos individuales.

## Entornos

| Entorno | Para qué | Versiones |
|---|---|---|
| `venv_ldsc` | ldsc (bifurcación CBIIT para Python 3, commit `1f09cf0c5e61a38a281016fefcc1e0583cc78402`) y los scripts que lo llaman (`correr_sldsc.py`, `correr_rg.py`, `contrastes_sldsc.py`, `edad_delta_tau.py`) | Python 3.12.4 · numpy 1.26.4 · pandas 2.2.3 · scipy 1.13.1 · bitarray 2.9.3 (`requirements-ldsc.txt`) |
| Python del sistema | Preparación, especificidad, auditorías y MAGMA | Python 3.12.4 · numpy 2.4.6 · pandas 3.0.6 · scipy 1.15.3 · h5py 3.16.0 (`requirements-prep.txt`) |
| MAGMA | Sensibilidad del método | v1.10 (Windows), referencia 1000G EUR del CTG Lab |

## Insumos (no se redistribuyen; se descargan de su fuente)

- **GWAS:**
  - ansiedad generalizada (PGC-ANX2, Skelton 2026);
  - depresión (PGC-MDD 2025, sin 23andMe, EUR);
  - TEPT (PGC-PTSD, Nievergelt 2024, EUR);
  - pánico (PGC 2019);
  - irritabilidad (Neale Lab, UK Biobank, campo 1940, ronda 2);
  - Alzheimer (Bellenguez 2022, GCST90027158).
- **Atlas:** Siletti 2023 (`adult_human_20221007_Pool_Clean.agg.loom`), Emani 2024 (pseudobulk de brainSCOPE), Zeisel 2018 (CELLxGENE) y Tabula Muris Senis (cerebro, FACS).
- **Referencias LDSC** (Zenodo 10515792): baseline v1.2, pesos HM3 sin MHC, frecuencias y plink de 1000G fase 3, lista HM3 sin MHC. Coordenadas génicas: NCBI37.3 `gene.loc`.
- Las URLs exactas y los hashes están en `datos_crudos/*/lista.txt` y `SHA256SUMS.txt`. Ruta esperada: `../datos_crudos/`.

## Orden de ejecución

Cada etapa tiene una auditoría con salida OK / AVISO / FALLA. Con una FALLA no se sigue.

1. `auditoria_datos.py`: integridad de los insumos.
2. `preparar_gwas_ldsc.py` y `preparar_irritabilidad.py`: GWAS al formato LDSC (HM3 sin MHC, sin palindrómicos, MAF > 1 %, INFO > 0,9).
3. `especificidad_celular.py`: especificidad por tipo celular (normalizar a 1e6, dividir por el total del gen) y top 10 % (Siletti y Emani). Ratón: `especificidad_raton.py` y `especificidad_tms.py`.
4. `anotaciones_ldsc.py`: genes del top 10 % ± 100 kb → anotaciones y LD scores; control de todos los genes.
5. `correr_sldsc.py`: S-LDSC (LDSC-SEG), baseline v1.2. Luego `auditar_resultados_sldsc.py`.
6. `auditar_controles.py` y `control_negativo_sets.py`: control positivo (Alzheimer) y negativo (20 conjuntos al azar).
7. `contrastes_sldsc.py` y `equivalencia_tau_star.py`: Δτ\* con jackknife sobre la diferencia; FDR global.
8. `correr_rg.py`: correlación genética.
9. Sensibilidades: `sensibilidad_umbral.py` (5 % y 20 %), `correr_magma.py` (MAGMA gene-set) y `edad_delta_tau.py` (edad, Tabula Muris Senis).

Cada regla de decisión está en el encabezado de su script, con fecha y hora, y se fijó antes de correr ese análisis.

## Licencia y cómo citar

MIT (ver `LICENSE`). Para citar, usa `CITATION.cff` o el DOI de Zenodo del release. Los datos de cada GWAS y atlas tienen sus propios términos de uso: hay que citar y reconocer a cada consorcio de origen.
