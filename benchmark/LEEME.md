# benchmark/ — estado real de los scripts

Actualizado en `fase5-correcciones` (Pasos 2.3–2.5).

Este directorio mezcla utilidades de datos, benchmarks y validaciones. No todos son
intercambiables: cada uno tiene su propia entrada/salida y algunos dependen de modelos o
paquetes que no están en `requirements.txt`. Lee la columna de estado/requisitos antes de
ejecutarlos.

## Convenciones comunes

- El modelo por defecto de las validaciones es `modelos/iML1515.xml`. **No está incluido en el
  repositorio**: se descarga con `descargar_bigg.py` (iJN1463, no iML1515), desde la web de
  BiGG, o con `cobra.io.load_model("iML1515")` si hay red. Si no existe,
  `validate_literature.py` falla al leerlo.
- Los datos de Keio/esencialidad están en `data/` (`keio_complete.csv`,
  `keio_essential.csv`, `keio_labeled.csv`, `essential_iML1515.csv`,
  `essential_iMM904.csv`). `keio_labeled.csv` se regenera con `build_keio_labeled.py`.
- Resultados: `benchmark/results/` (JSON/CSV de los benchmarks) y `reportes/` (JSON/MD de
  auditorías y validaciones), según el script.
- Fitness = producción mínima garantizada del producto a 100% del crecimiento del mutante
  (`evaluar_bacteria`), redondeada a 1e-6. Un KO que no conserva el 10% de `mu(WT)` devuelve
  -1e6. La línea base del WT es `linea_base_wt` (mismo protocolo sin KO).
- El umbral de viabilidad es relativo: `mu_min = 10% * mu(WT)`
  (`FRACCION_CRECIMIENTO_MIN`), no un absoluto 0.05.

## Scripts vigentes

| Script | Qué hace | Entrada / salida | Estado y notas |
|---|---|---|---|
| `adversarial_test.py` | Batería manual de entradas inválidas (`evaluar_bacteria`, `configurar_ambiente`, `cargar_modelo_universal`, `generar_mapa_universal`) y clasificación S0/S1/S2/S3. | Usa iML1515; stdout. | Manual, no pytest. Requiere iML1515/caché. Siempre sale 0; si falta un módulo opcional (p. ej. pyvis para el mapa) puede reportar S0. |
| `benchmark_metaboengineer.py` | Benchmark GA vs OptKnock-exacto sobre iML1515; mide producción @90%/@100%, ratio y tiempo. | `--model`, `--target`, `--k`, `--gens`, `--pop`, `--mut`, `--seed`, `--anaerobic`, `--method`. Escribe `benchmark/results/metaboengineer.json`. | Usa la ruta interactiva `disenar_cepa_ia`/`optknock_exacto_milp` con `Prompt`/`IntPrompt` parcheados. Desde 2.3 esa ruta internamente usa `buscar_diseno` y exporta el diseño minimizado. Requiere iML1515 y GLPK; el parche de `generar_documento_markdown` requiere el módulo opcional de reportes. |
| `benchmark_straindesign.py` | OptKnock real con el paquete `straindesign` (MILP/heurístico), cualquier SBML, k y límite de tiempo. | `--model`, `--target`, `--k`, `--anaerobic`, `--time-limit`, `--max-solutions`, `--solver`, `--default-medium`. Escribe `benchmark/results/straindesign.json`. | Requiere `straindesign` (no está en `requirements.txt`) y un solver. Con `--default-medium` usa el SBML; si no, `configurar_ambiente` con el medio del archivo (no nombres de `medios.py`). |
| `benchmark_straindesign_robust.py` | RobustKnock con compresión de red (`straindesign`), similar al anterior. | `--model`, `--target`, `--k`, `--min-growth`, etc. Escribe `benchmark/results/straindesign_robust.json`. | Requiere `straindesign`. `--min-growth` es absoluto (default 0.05), no el umbral relativo del 10%. Usa el medio del archivo. |
| `build_keio_labeled.py` | Cruza `keio_complete.csv` y `keio_essential.csv` y escribe `data/keio_labeled.csv` (`gene`, `essential`). | `data/*.csv` -> `data/keio_labeled.csv`. | Utilidad de datos; pandas. |
| `common.py` | Utilidades compartidas: carga iML1515, `production_metrics` @90%/@100%, `wt_baseline`, `save_results`, `Timer`. | Módulo importado por los benchmarks; no se ejecuta solo. | No es un script. |
| `compare_results.py` | Lee `benchmark/results/*.json` y genera una tabla comparativa + `benchmark/results/comparison.csv`. | JSON de `benchmark_metaboengineer.py`. | Espera las claves `genes`, `fitness_interno`, `prod_max_at_90pct`, `prod_min_at_100pct`, `mutant_growth_90pct`, `time_s`. |
| `descargar_bigg.py` | Descarga iJN1463 desde BiGG y guarda `iJN1463.xml` en el cwd. | Red -> `iJN1463.xml`. | Utilidad simple/legacy; no descarga iML1515 ni usa `medios.py`. |
| `fetch_essential_genes.py` | Descarga CSVs de genes esenciales de iML1515/iMM904 (MetNetComp/DBgDel) a `data/essential_<model>.csv`. | Red -> `data/`. | Requiere internet; URLs externas. |
| `fetch_keio.py` | Descarga `ecoli_essential_genes.csv` del repositorio de COBRApy a `data/keio_monk_essential.csv`. | Red -> `data/`. | Requiere internet; el nombre del archivo no coincide con `keio_essential.csv`. |
| `pipeline_design.py` | Pipeline asistido: carga SBML, configura ambiente, opcional seeding, GA con `disenar_cepa_ia` (Prompts parcheados), refinamiento leave-one-out y veredicto. | `--modelo`, `--target`, `--biomasa`, `--ambiente`, `--seed`, `--k`, `--gens`, `--pop`, `--seeding`. | Usa la ruta interactiva (desde 2.3 internamente `buscar_diseno`). No exporta JSON; imprime. Su `safe_evaluate` usa el umbral absoluto 0.05 en la ruta WT, no el 10% relativo. |
| `seeding_experiment.py` | Experimento de seeding con familias KJ060 e inyección de semillas; parchea `_evolucionar` y `disenar_cepa_ia`. | iML1515 (`iML1515.xml` en el cwd); stdout. | Usa la ruta interactiva (internamente `buscar_diseno`); el parche de `_evolucionar` sigue aplicando porque `buscar_diseno` la llama. El diseño exportado es el minimizado. Requiere iML1515. |
| `test_kj060_extendido.py` | Evalúa familias completas de isozimas de KJ060 con una `fitness_fva_min` local (umbral absoluto 0.05) e imprime una tabla acumulada. | `iML1515.xml` en el cwd; stdout. | **Legado**: reimplementa el fitness con el umbral antiguo 0.05 absoluto, no `evaluar_bacteria`/10% relativo. No citar como validación actual. |
| `validate_essentiality_universal.py` | Valida esencialidad del modelo vs CSV Keio: `single_gene_deletion`, umbral relativo (default 10% WT), aborta si el WT no crece, escribe JSON en `reportes/`. | `--model`, `--data`, `--threshold`, `--default-medium`, `--rich-medium`. | Vigente y autocontenido (no usa GA). Si no se pasa `--default-medium`/`--rich-medium`, usa el medio del SBML (no nombres de `medios.py`). |
| `validate_k13_seeding.py` | Valida seeding con una semilla de 13 genes; usa `me._evolucionar` directamente (no `buscar_diseno`), exporta JSON y corre `analisis_profundo`. | `--modelo`, `--quimico`, `--ambiente`, `--generaciones`, `--poblacion`, `--seed`. | Vigente, pero depende de una función privada (`_evolucionar`) y no hace minimización ni el gate de línea base. |
| `validate_literature.py` | Validación Jantama 2008 sobre iML1515 anaerobio, target `EX_succ_e`: baselines WT/atpB/KJ060/KJ060+atpG con `evaluar_bacteria`/`linea_base_wt`, GA k=5/pop=50/gens=20 en 5 semillas vía `buscar_diseno`, re-cálculo directo y criterios A/B/C. | `modelos/iML1515.xml`; stdout. | **Vigente y actualizado en 2.4**: sin `fitness_fva_min` y sin patches; llamadas directas. Requiere iML1515 y GLPK. Ver nota del criterio C abajo. |
| `verify_kj060_extendido.py` | Verifica el diseño de 13 KO: crecimiento del mutante y FVA-min a 100%/90% con una `fitness_fva_min` local (umbral absoluto 0.05). | `iML1515.xml` en el cwd; stdout. | **Legado**: usa la reimplementación con el umbral antiguo 0.05 absoluto. No citar como validación actual. |

## Qué cambió en esta fase (2.3–2.5)

### 2.3 — Menú interactivo y gate de éxito (A4)

- `buscar_diseno(modelo, quimico, k, generaciones, poblacion, rng, ...)` centraliza: pool
  ordenado, `mu_min` del 10% de WT, GA, minimización de pasajeros y línea base. Devuelve
  `genes_busqueda`, `genes_minimos`, `fitness` (minimizado), `fitness_busqueda`,
  `linea_base`, `mu_min` y `evaluaciones_unicas`.
- `disenar_cepa_ia` y `analisis_integral` ya no duplican el GA: conservan solo los `Prompt`
  de usuario (químico, generaciones, población, genes a apagar) y llaman a `buscar_diseno`.
- El menú (`main`) pide medio y curación al arrancar (opciones de `medios.py`, más
  `archivo`/`ninguna`), los aplica con `configurar_ambiente` y luego entra al bucle.
- Gate: un diseño se anuncia como éxito solo si `fitness > linea_base + 1e-6`, sobre el
  diseño minimizado. Si no, imprime WARN, no exporta/análisis y devuelve `exito: False`.
  Si el GA no produce ningún diseño viable (`-1e6`), imprime ERROR.
- El diseño anunciado/exportado es el minimizado (`genes_minimos`/`fitness`), no el GA con
  pasajeros.

### 2.4 — `validate_literature.py` (A3)

- Eliminada `fitness_fva_min` (reimplementación con umbral absoluto 0.05). Las baselines y
  el re-cálculo usan `me.evaluar_bacteria(model, genes, target, biomass,
  mu_min=me.crecimiento_minimo(model, biomass))`; el WT usa `me.linea_base_wt`
  (equivalente con `mu_ko = mu_WT`; `evaluar_bacteria` rechaza lista vacía).
- `run_ga` llama directamente a `me.buscar_diseno(model, target, K, GENS, POP, rng)`.
  Se eliminaron los 7 patches (`Prompt`, `IntPrompt`, export, `analisis_profundo`,
  `generar_documento_markdown`, `get_organism_id`, `traducir_gen_uniprot`) y los falsos
  `Prompt`/`IntPrompt`.
- Criterios: A paridad (fitness interno vs re-cálculo directo), B solapamiento con
  KJ060+atpG, C conteo de semillas que superan el baseline fuerte.

## Criterio C — nota de sensibilidad (importante)

El criterio C cuenta semillas que superan al baseline fuerte KJ060+atpG. En la ejecución
documentada (iML1515 anaerobio, `EX_succ_e`, k=5/pop=50/gens=20, 5 semillas) el script
actual, con `>` estricto (`r['f_rec'] > f_kj060_atp`), reporta **3/5**:

- semilla 42: 1.642510
- semilla 100: 1.556810
- semilla 2024: 10.390917
- semillas 7 y 13: 1.556154 (por debajo del baseline 1.556200)

No hay igualdad exacta en esta ejecución, así que `>=` daría también 3/5. El conteo no es
invariante al baseline ni al redondeo: si cambian esos valores, revise la desigualdad y el
conjunto de diseños antes de presentarlo como una afirmación de robustez.

## Artefactos y scripts no vigentes

- `literatura_run4.log` es un log capturado de la versión anterior, no un script. Con 2.4
  `validate_literature.py` regenera el resultado con iML1515; el log conserva la traza de run4.
- `benchmark/results/` y `reportes/` son salidas, no código.
- Los scripts eliminados (`best_of_n.py`, `confirmar_par.py`, `diagnose_*.py`,
  `distill_design.py`, `loo_seed42.py`, `run_ga_k13.py`, `smoke_test_integral.py`,
  `test_atpf.py`, `test_k4_pure.py`, `test_leave_one_out.py`, `valle_viabilidad.py`) están
  en el tag `v0.2.8-previo`; no usar estos nombres como vigentes.

## Diagnóstico cameo OptGene (Tarea 4)

`cameo` (`OptGene`) devolvía 0 diseños en `textbook` e `iML1515` (y sí en `iCN900`) en el entorno `.venv_benchmark`.

**Versiones del entorno (`.venv_benchmark\Scripts\python.exe`):** Python 3.12.10, cameo 0.13.6, cobra 0.29.1, optlang 1.9.1, numpy 2.6.0, solver = `optlang.glpk_interface` (GLPK). No hay módulos `cplex` ni `glpk` de Python instalados.

**Causa raíz: incompatibilidad cameo 0.13.6 / cobra 0.29.1, mal parcheada.** `cobra.manipulation.delete.find_gene_knockout_reactions` fue eliminado en cobra ≥0.29; `cameo.strain_design.heuristic.evolutionary.processing` lo importa en tiempo de carga, por lo que `import cameo` falla salvo que se reponga. El reposicionamiento que hacía `benchmark/comparar_cameo_straindesign.py` (en `_ejecutar_cameo`) tenía la lógica invertida: devolvía las reacciones que siguen activas tras el knockout en lugar de las inactivadas. Como `process_gene_knockout_solution` apaga las reacciones devueltas, apagaba todas las activas → cada candidato quedaba infactible → `Solver status is 'infeasible'` → 0 diseños en todos los casos.

**Evidencia (log completo: `resultados/comparacion_herramientas/cameo_textbook_diagnostico.log`):** con el parche invertido, las 6 corridas (medio por defecto y anaerobio, `max_evaluations=5000` y `500`, `growth_coupled=True/False`, `plot=True/False`) terminan en `No solutions found` / `Solver status is 'infeasible'` y `data_frame` con 0 filas. Con el parche corregido (log: `cameo_textbook_diagnostico_corregido.log`) el mismo ejemplo de la documentación (textbook, objetivo `EX_ac_e`, biomasa `Biomass_Ecoli_core`, `max_evaluations=5000`, medio por defecto aerobio) devuelve **3 diseños**; bajo anaerobio (el medio que usa el script de comparación) devuelve 0, resultado biológico (sin knockout que mejore el rendimiento de acetato en anaerobiosis), no incompatibilidad.

**Parámetros descartados como causa:** `max_evaluations` (5000 vs 500), `growth_coupled` (límite de crecimiento), `plot`, y medio/ambiente (aerobio vs anaerobio): todos daban 0 con el parche invertido, por lo que ninguno era la causa. La causa es la incompatibilidad del reposicionamiento de `find_gene_knockout_reactions`.

**Corrección aplicada** en `benchmark/comparar_cameo_straindesign.py` (`_ejecutar_cameo`): el helper ahora devuelve las reacciones cuyo GPR evalúa a falso tras aplicar los KO.

## Ejecución típica

```bash
# Validación literaria (requiere modelos/iML1515.xml)
python benchmark/validate_literature.py

# Benchmark GA vs OptKnock-exacto (requiere iML1515 y GLPK)
python benchmark/benchmark_metaboengineer.py --method both --target EX_succ_e \
  --model modelos/iML1515.xml --anaerobic --gens 20 --pop 50 --mut 5 --seed 42

# Esencialidad contra Keio (requiere modelo y CSV)
python benchmark/validate_essentiality_universal.py \
  --model modelos/iML1515.xml --data data/keio_essential.csv --threshold 0.1
```

Notas de ruta: `seeding_experiment.py`, `test_kj060_extendido.py` y
`verify_kj060_extendido.py` esperan `iML1515.xml` en el cwd; `validate_literature.py` y
`validate_essentiality_universal.py` esperan la ruta indicada con `--model`/la ruta por defecto
`modelos/iML1515.xml`. `benchmark_metaboengineer.py` puede cargar iML1515 por COBRApy si
`--model` no se indica (requiere red/caché).