# benchmark/

Estado de los scripts tras la revisión del código (rama `revision-base`).

## Vigentes (utilidades de datos)

| Script | Para qué sirve |
|---|---|
| `descargar_bigg.py` | Descarga un modelo de BiGG y lo guarda como SBML |
| `fetch_keio.py`, `fetch_essential_genes.py`, `build_keio_labeled.py` | Obtienen y preparan los datos experimentales de Keio (`data/`) |

## Desactualizados: **sus resultados NO son válidos con la versión actual**

Se escribieron para el código anterior y se rehacen en la fase de regeneración de resultados.
Antes de usarlos o citarlos hay que revisarlos. Ejemplos de lo que cambió:

- El umbral mínimo de crecimiento ya no es absoluto (0.05): ahora es el 10 % del crecimiento del WT.
  `validate_literature.py` aún fija `UMBRAL_BIO = 0.05`.
- El fitness se redondea a 1e-6 y la evaluación usa un contexto reversible (mismos valores, desempates estables).
- El medio de cultivo es explícito (`medios.py`) y un WT que no crece detiene la ejecución con error.
- El CLI usa un generador de azar propio por `--seed` (reproducible entre máquinas).

`adversarial_test.py`, `benchmark_metaboengineer.py`, `benchmark_straindesign.py`, `benchmark_straindesign_robust.py`,
`common.py`, `compare_results.py`, `pipeline_design.py`, `seeding_experiment.py`, `test_kj060_extendido.py`,
`validate_essentiality_universal.py`, `validate_k13_seeding.py`, `validate_literature.py`, `verify_kj060_extendido.py`.

## Qué usar mientras tanto

`python auditoria.py -m <modelo> -q <EX_producto> --ambiente anaerobio --semillas 10` ejecuta las funciones reales de la
herramienta (esencialidad con cruce independiente, escaneo de knockouts únicos, búsqueda multi-semilla, reproducibilidad)
y guarda un reporte con proveniencia en `reportes/`.

Los scripts eliminados siguen disponibles en el tag `v0.2.8-previo`.
