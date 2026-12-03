# C3 · Enriquecimiento de heredabilidad por tipo celular en proxies de constructos RDoC de valencia negativa

Código de análisis del manuscrito. Se usan solo estadísticos resumidos de GWAS públicos y atlas de expresión públicos: no hay datos individuales.

## Estructura esperada

Los scripts usan rutas relativas. Este repositorio se clona **como la carpeta `scripts`** de un proyecto:

```
proyecto/
├── scripts/          ← este repositorio
├── datos_crudos/     ← insumos descargados (no se redistribuyen)
└── herramientas/     ← ldsc (clon de CBIIT), venv_ldsc y NCBI37.3.gene.loc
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
| Python del sistema | Preparación, especificidad, auditorías y MAGMA | Python 3.12.4 · numpy 2.4.6 · pandas 3.0.6 · scipy 1.15.3 · h5py 3.16.0 · openpyxl 3.1.5 · pyarrow 26.0.1 (`requirements-prep.txt`) |
| MAGMA | Sensibilidad del método | v1.10 (Windows), en `datos_crudos\magma\bin\magma.exe` |

```powershell
# entorno de ldsc
git clone https://github.com/CBIIT/ldsc herramientas\ldsc
git -C herramientas\ldsc checkout 1f09cf0c5e61a38a281016fefcc1e0583cc78402
python -m venv herramientas\venv_ldsc
herramientas\venv_ldsc\Scripts\python.exe -m pip install -r scripts\requirements-ldsc.txt
# entorno de preparación
python -m pip install -r scripts\requirements-prep.txt
```

## Insumos

Todos son públicos y no se redistribuyen. **`data/FUENTES.md`** lista la fuente de cada archivo (URL o accesión) y **`data/SHA256SUMS.txt`** trae el hash de los archivos exactos que se usaron. Descarga cada uno en la subcarpeta de `datos_crudos` indicada allí (`gwas_pgc/`, `gwas_ukb_neale/`, `gwas_alzheimer/`, `atlas/`, `atlas/raton/`, `atlas/tms/`, `magma/`, `ldsc_ref/`) y `NCBI37.3.gene.loc` (del zip de NCBI37.3) en `herramientas/`. Para verificar, desde `proyecto/`:

```powershell
sha256sum -c scripts\data\SHA256SUMS.txt
```

Los archivos de `ldsc_ref/` (`.tgz`) se descomprimen en el mismo lugar.

## Orden de ejecución

Todo se corre desde `proyecto\scripts`. Cada etapa tiene una auditoría con salida OK / AVISO / FALLA, y con una FALLA no se sigue. `PY` es `python -P`; `LDSC` es `..\herramientas\venv_ldsc\Scripts\python.exe`.

| # | Paso | Comando |
|---|---|---|
| 1 | Auditoría de insumos | `PY auditoria_datos.py ..\datos_crudos` |
| 2 | GWAS → formato LDSC | `PY preparar_gwas_ldsc.py ..\datos_crudos` y `PY preparar_irritabilidad.py ..\datos_crudos` |
| 3 | Especificidad y top 10 % (Siletti y Emani) | `PY especificidad_celular.py ..\datos_crudos ..\herramientas` |
| 3b | Ratón y edad (post hoc) | `PY especificidad_raton.py ..\datos_crudos ..\herramientas` (con `mglpvm` para MGL + PVM unidos) · `PY especificidad_tms.py ..\datos_crudos ..\herramientas` |
| 4 | Anotaciones y LD scores | `PY anotaciones_ldsc.py ..\datos_crudos ..\herramientas siletti` y `... emani` |
| 5 | S-LDSC y su auditoría | `LDSC correr_sldsc.py ..\datos_crudos ..\herramientas` y luego `PY auditar_resultados_sldsc.py ..\datos_crudos` |
| 6 | Controles | `PY control_negativo_sets.py ..\datos_crudos` (conjuntos al azar; luego `correr_sldsc.py ... azar`) y `PY auditar_controles.py ..\datos_crudos` |
| 7 | Contrastes entre proxies | `LDSC contrastes_sldsc.py ..\datos_crudos ..\herramientas` y `PY equivalencia_tau_star.py ..\datos_crudos` |
| 8 | Correlación genética | `LDSC correr_rg.py ..\datos_crudos ..\herramientas` |
| 9 | Sensibilidades | `PY sensibilidad_umbral.py ..\datos_crudos` (luego pasos 4 y 5 con los nombres `siletti_p5`, `siletti_p20`, `emani_p5`, `emani_p20`) · `python correr_magma.py` · `LDSC edad_delta_tau.py ..\datos_crudos ..\herramientas` |

Cada regla de decisión está en el encabezado de su script, con fecha y hora, y se fijó antes de correr ese análisis. Los resultados se escriben en `datos_crudos\resultados_*`.

## Licencia y cómo citar

MIT (ver `LICENSE`). Para citar, usa `CITATION.cff` o el DOI de Zenodo del release. Los datos de cada GWAS y atlas tienen sus propios términos de uso: hay que citar y reconocer a cada consorcio de origen.
