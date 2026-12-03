# C3 · Enriquecimiento de heredabilidad por tipo celular en proxies de constructos RDoC de valencia negativa

Código de análisis del manuscrito. Se usan solo estadísticos resumidos de GWAS públicos y atlas de expresión públicos: no hay datos individuales.

## Estructura esperada

Los scripts usan rutas relativas. Este repositorio se clona **como la carpeta `scripts`** de un proyecto:

```
proyecto/
├── scripts/          ← este repositorio
├── datos_crudos/     ← insumos descargados (no se redistribuyen)
└── herramientas/     ← ldsc (clon de CBIIT, con parche), venv_ldsc y NCBI37.3.gene.loc
```

```powershell
mkdir proyecto; cd proyecto
git clone https://github.com/gerardo-enciso/c3-microglia-rdoc scripts
mkdir datos_crudos, herramientas
```

## Entornos

| Entorno | Para qué | Versiones |
|---|---|---|
| `herramientas\venv_ldsc` | ldsc y los scripts que lo llaman (`correr_sldsc.py`, `correr_rg.py`, `contrastes_sldsc.py`, `edad_delta_tau.py`) | Python 3.12.4 · numpy 1.26.4 · pandas 2.2.3 · scipy 1.13.1 · bitarray 2.9.3 (`requirements-ldsc.txt`) |
| Python del sistema | Preparación, especificidad, anotaciones, auditorías y MAGMA | Python 3.12.4 · numpy 2.4.6 · pandas 3.0.6 · scipy 1.15.3 · h5py 3.16.0 · openpyxl 3.1.5 (`requirements-prep.txt`) |
| MAGMA | Sensibilidad del método | v1.10 (Windows), en `datos_crudos\magma\bin\magma.exe` |

```powershell
# ldsc: commit fijo + parche
git clone https://github.com/CBIIT/ldsc herramientas\ldsc
git -C herramientas\ldsc checkout 1f09cf0c5e61a38a281016fefcc1e0583cc78402
git -C herramientas\ldsc apply --ignore-whitespace ..\..\scripts\patches\ldsc-cts-deletevals.patch
python -m venv herramientas\venv_ldsc
herramientas\venv_ldsc\Scripts\python.exe -m pip install -r scripts\requirements-ldsc.txt
# entorno de preparación
python -m pip install -r scripts\requirements-prep.txt
```

**El parche es obligatorio.** Hace dos cosas en `--h2-cts`: corrige `.loc[:,1:]` por `.iloc[:,1:]` al armar la matriz de LD scores, y con `--print-delete-vals` guarda los valores por bloque del jackknife (`.coef_delete`), que usan los contrastes (`contrastes_sldsc.py`, `equivalencia_tau_star.py`, `edad_delta_tau.py`).

## Insumos

Todos son públicos y no se redistribuyen. **`data/FUENTES.md`** lista la fuente de cada archivo (URL o accesión) y **`data/SHA256SUMS.txt`** trae el hash de los archivos exactos que se usaron. Descarga cada uno en la subcarpeta de `datos_crudos` indicada allí (`gwas_pgc/`, `gwas_ukb_neale/`, `gwas_alzheimer/`, `atlas/`, `atlas/raton/`, `atlas/tms/`, `magma/`, `ldsc_ref/`) y `NCBI37.3.gene.loc` (del zip de NCBI37.3) en `herramientas/`. Para verificar, desde `proyecto/`:

```powershell
sha256sum -c scripts\data\SHA256SUMS.txt
```

Los archivos de `ldsc_ref/` (`.tgz`) se descomprimen en el mismo lugar.

## Orden de ejecución

Todo se corre desde `proyecto\scripts`. `PY` es `python -P`; `LDSC` es `..\herramientas\venv_ldsc\Scripts\python.exe`; `D` es `..\datos_crudos` y `H` es `..\herramientas`. Cada etapa tiene una auditoría con salida OK / AVISO / FALLA, y con una FALLA no se sigue.

| # | Paso | Comando |
|---|---|---|
| 1 | GWAS → formato LDSC (con la auditoría de los insumos) | `PY preparar_gwas_ldsc.py D` y `PY preparar_irritabilidad.py D` |
| 2 | Especificidad y top 10 % (Siletti y Emani) | `PY especificidad_celular.py D H` |
| 3 | Ratón y edad (post hoc) | `PY especificidad_raton.py D H` · `PY especificidad_raton.py D H mglpvm` (MGL + PVM unidos) · `PY especificidad_tms.py D H` |
| 4 | Conjuntos al azar (control negativo) | `PY control_negativo_sets.py D` |
| 5 | Umbrales 5 % y 20 % (sensibilidad) | `PY sensibilidad_umbral.py D` |
| 6 | Anotaciones, una corrida por atlas | `PY anotaciones_ldsc.py D H <atlas>` con `<atlas>` en `siletti`, `emani`, `raton`, `raton_mglpvm`, `azar`, `siletti_p5`, `siletti_p20`, `emani_p5`, `emani_p20`, `tms_joven`, `tms_viejo` |
| 7 | S-LDSC (LD scores y enriquecimiento) | `LDSC correr_sldsc.py D H` (por defecto Siletti y Emani) y `LDSC correr_sldsc.py D H raton raton_mglpvm azar siletti_p5 siletti_p20 emani_p5 emani_p20` |
| 8 | Auditoría y controles | `PY auditar_resultados_sldsc.py D` y `PY auditar_controles.py D` |
| 9 | Contrastes entre proxies | `LDSC contrastes_sldsc.py D H` y `PY equivalencia_tau_star.py D` |
| 10 | Correlación genética | `PY filtrar_sumstats_rg.py D` y luego `LDSC correr_rg.py D H` |
| 11 | MAGMA (sensibilidad del método) | `PY correr_magma.py` |
| 12 | Edad (Δτ\* viejo − joven) | `LDSC edad_delta_tau.py D H` (calcula sus propios LD scores de `tms_joven` y `tms_viejo`) |

Cada regla de decisión está en el encabezado de su script, con fecha, y se fijó antes de correr ese análisis. Los resultados se escriben en `datos_crudos\resultados_*`.

## Licencia y cómo citar

MIT (ver `LICENSE`). Para citar, usa `CITATION.cff` o la cita de abajo (DOI de Zenodo del release v1.0.0). Los datos de cada GWAS y atlas tienen sus propios términos de uso: hay que citar y reconocer a cada consorcio de origen.

> Enciso Ark, G. F. (2026). *C3: cell-type heritability enrichment for negative-valence RDoC proxies (analysis code)* (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24788442
