> **Required Notice:** Copyright Diego San Miguel Crisantos (https://github.com/diegosancriss16-tech/MetaboEngineer-Pro)

# 🧬 MetaboEngineer Pro (v0.3.1)

> Suite integral de ingeniería metabólica y biología sintética para el diseño racional de cepas microbianas. 100% source-available (uso académico) y auditable.

[![Python](https://img.shields.io/badge/Python-3.10%2B-blue.svg)](https://www.python.org/)
[![License: PolyForm Noncommercial](https://img.shields.io/badge/License-PolyForm%20Noncommercial%201.0.0-blue.svg)](https://polyformproject.org/licenses/noncommercial/1.0.0/)
[![Status](https://img.shields.io/badge/Status-Beta-orange.svg)]()
[![Version](https://img.shields.io/badge/Version-v0.3.1-brightgreen.svg)]()
[![COBRApy](https://img.shields.io/badge/COBRApy-%E2%89%A50.29-blue.svg)](https://opencobra.github.io/cobrapy/)
[![eQuilibrator](https://img.shields.io/badge/eQuilibrator-%E2%89%A50.4-purple.svg)](https://equilibrator.weizmann.ac.il/)
[![Tests](https://github.com/diegosancriss16-tech/MetaboEngineer-Pro/actions/workflows/tests.yml/badge.svg)](https://github.com/diegosancriss16-tech/MetaboEngineer-Pro/actions/workflows/tests.yml)

**MetaboEngineer Pro** integra algoritmos genéticos (con mutación real y reproducibilidad determinista), acoplamiento de crecimiento (OptKnock), validación termodinámica (eQuilibrator) y extracción de datos genómicos (UniProt/Rhea) en una sola interfaz. Implementa un **Filtro de Esencialidad validado gen-a-gen** y simulación de ambientes aerobios/anaerobios con cálculo dinámico de rendimiento biológico.



## 📋 Tabla de Contenidos

- [Características](#-características)
- [Metodología Híbrida y Acoplamiento](#-metodología-híbrida-y-acoplamiento)
- [Validación Biológica y Universalidad](#-validación-biológica-y-universalidad)
- [⚖️ Comparación con otras herramientas (cameo y StrainDesign)](#-comparación-con-otras-herramientas-cameo-y-strainsdesign)
- [Robustez Adversaria y Seguridad de Datos](#-robustez-adversaria-y-seguridad-de-datos)
- [Resultados del GA (Epistasis y Óptimos Globales)](#-resultados-del-ga-epistasis-y-óptimos-globales)
- [Comparación con la cepa KJ060 (in silico)](#-comparación-con-la-cepa-kj060-in-silico)
- [Instalación](#-instalación)
- [Uso rápido y Pipeline de Diseño](#-uso-rápido-y-pipeline-de-diseño)
- [Limitaciones conocidas](#-limitaciones-conocidas)
- [Roadmap](#-roadmap)
- [Citación y Predecesores](#-citación-y-predecesores)
- [Licencia](#-licencia)

---

## ✨ Características

| Módulo | Descripción |
|---|---|
| **Búsqueda heurística (GA)** | Algoritmo genético con cruce y mutación (libre de duplicados) y orden determinista para reproducibilidad. |
| **OptKnock por enumeración (k≤2)** | Enumeración exhaustiva sobre candidatos acotados (genes activos en el WT). No es un MILP exacto ni garantiza el óptimo global. |
| **Filtro de Esencialidad** | Validado gen-a-gen contra datos experimentales (Keio). Implementa **Caché inteligente** (reduce el tiempo de cómputo de 6 horas a segundos). |
| **Ambientes Controlados** | Simulación estricta de condiciones **aerobias** (bloqueo de fermentación) o **anaerobias** (bloqueo de O2). |
| **Pipeline de Diseño** | Script automatizado de 5 etapas (Explorar -> Destilar -> Verificar -> Documentar) listo para laboratorio. |
| **Termodinámica** | ΔG' de reacciones vía eQuilibrator (evaluando el sentido del flujo). |
| **Reporte científico** | Generación automática de reporte `.md` con UniProt + Rhea + cálculo dinámico mol/mol. |
| **Universal** | *E. coli*, *B. subtilis*, *P. putida*, *S. cerevisiae* y cualquier modelo SBML. |

---

## 🔬 Metodología Híbrida y Acoplamiento

La herramienta utiliza enumeración exhaustiva sobre candidatos acotados para k ≤ 2 y un GA para k ≥ 3. Para el diseño de cepas acopladas, implementamos un fitness basado en la **producción mínima garantizada a 100% del crecimiento máximo (FVA-mínimo)**.

**⚠️ Caveat Biológico (El problema del *Knife-Edge*):**
El acoplamiento basado en optimización energética (ATP sintasa) es extremadamente frágil: la garantía de `atpB` colapsa si la célula crece por debajo de su óptimo (1.5562 @ 100% → 0.0337 @ 90%, retención 2.2%). En contraste, el diseño experimental de Jantama (bloqueo de sumideros redox) retiene el 81.9% de su acoplamiento a 90% del crecimiento — **37× más robusto** que la estrategia computacional clásica.

---

## 📊 Validación Biológica y Universalidad

Para validar el motor de esencialidad, comparamos `single_gene_deletion` contra el dataset de Keio (1,323 genes en común). Mostramos el trade-off completo sin *cherry-picking*:

| Condición experimental | Genes comparables | Precisión | Recall | F1-Score | Accuracy |
|---|---|---|---|---|---|
| **M9 glucosa (mínimo)** | 1,323 | 0.4348 | 0.7273 | 0.5442 | 0.8987 |

🔗 Fuente: [`resultados/keio/validacion_keio.txt`](resultados/keio/validacion_keio.txt) — TP 80, FN 30, FP 104, TN 1109

### 🦠 C. difficile (iCN900) vs Tn-seq (Dembek et al. 2015)

Validación de esencialidad cruzando iCN900 con la lista positiva de esenciales de *C. difficile* R20291 (Dembek et al. 2015): 402 esenciales + 33 ambiguos (435 genes únicos tras normalizar variantes de locus 1914A/B y 3473A/B). De estos, **23 genes esenciales** se mapearon a iCN900 (3 por ortología del PDF de Dembek et al., 20 por nombre enzimático único contra iCN900.xml; 3 genes ambiguos reportados aparte y excluidos del recall).

El CSV de Dembek et al. (2015) es una **lista positiva**, no el genoma completo de R20291 (~3.800 genes): un gen ausente del CSV no se interpreta como no-esencial. Asumir que los genes ausentes son "no esenciales" introduciría falsos negativos y falsos positivos artificiales, por lo que **no es interpretable una matriz de confusión binaria / MCC sobre los 900 genes de iCN900** y solo se reporta el **recall (sensibilidad)** sobre los esenciales experimentales mapeados, que es la métrica válida con los datos disponibles.

| Medio | N (esenciales mapeados) | TP | FN | Recall | IC 95 % (bootstrap 1.000) |
|---|---|---|---|---|---|
| cdmm_like (primario) | 23 | 5 | 18 | 0.2174 | [0.0435, 0.3913] |
| aminoacidos (sensibilidad) | 23 | 7 | 16 | 0.3043 | [0.1304, 0.4783] |

**Falsos negativos:** los 18 esenciales mapeados predichos no esenciales se agrupan en tres categorías funcionales: 10 por *limitación del modelo en tRNA/biomasa* (SERTRS/SERTRS2, CYSTRS, THRTRS, TYRTRS, ASNTRS, LEUTRS, FMETTRS, TRPTRS, VALTRS y METTRS), 5 por *redundancia por isoenzimas/rutas alternativas* (ADK1/DADK, DHPS2/DHPS2_2, ENO, PGK y PGI/PGI1c) y 3 por *efecto del medio o mapeo* (ADA/CSND/DADA, XYLI2 y FTHFLi). Listado completo de falsos negativos y detalles de mapeo: [`resultados/validacion_tnseq/validacion_tnseq_iCN900.md`](resultados/validacion_tnseq/validacion_tnseq_iCN900.md).

Esta clasificación es una **hipótesis funcional basada en la anotación de `iCN900.xml`**, no una verificación experimental individual de cada gen: no se ha medido en laboratorio la causa de cada falso negativo, sino que se infiere de la reacción/enzima asignada en la reconstrucción. La verificación experimental individual de cada caso queda fuera del alcance de este análisis.

🔗 Fuente: [`resultados/validacion_tnseq/validacion_tnseq_iCN900.md`](resultados/validacion_tnseq/validacion_tnseq_iCN900.md)

## ⚖️ Comparación con otras herramientas (cameo y StrainDesign)

Comparación de MetaboEngineer-Pro frente a **cameo** y **StrainDesign** bajo el juez único de **FVA-mínimo** (producción mínima garantizada al 100 % del crecimiento máximo). cameo y StrainDesign optimizan la producción máxima en el óptimo de crecimiento (juicio optimista), que puede colapsar a 0,0 cuando se exige flujo mínimo garantizado. Los recuentos son diseños únicos (deduplicados por conjunto de genes) y coinciden con `disenos_evaluados` de los JSON.

El reporte final incluye dos criterios: **A** (producción garantizada al 100 % del crecimiento máximo) y **B** (producción máxima en el óptimo de crecimiento). `Tasa > base` ya está en porcentaje en ambos criterios; `Dep. reversibilidad` y `Artefacto probable` replican el valor crudo del JSON/reporte como fracción (no se multiplicaron por 100); `Techo` y `% del techo` son los valores del reporte final (el porcentaje ya está en escala 0-100). Las corridas 20261230 finales corrigieron el adaptador cameo/cobra: en las tablas, cameo aparece con artefacto probable `-` (no aplica/no evaluado) y los valores 0.1111/0.1818/0.0833 de dependencia/artefacto corresponden a MetaboEngineer-Pro, no a cameo.

### textbook / anaerobio (e_coli_core, EX_lac__D_e)

| Escenario / Medio | Herramienta | Diseños evaluados | Tasa > base (criterio A) | Tasa > base (criterio B) | Dep. reversibilidad (%) | Artefacto probable (%) | Producción garantizada (criterio A) | Producción máxima (criterio B) | Techo | % del techo | Reproducibilidad | Tiempo (s) | Estado / Notas |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| textbook / anaerobio | cameo | 1 | 0.0 | 100.0 | 0.0 | 0.0 | 0.0 | 10.106827 | 19.678304 | 51.36 | 0.0 | 5.6357 |  |
| textbook / anaerobio | StrainDesign | 45 | 2.22 | 22.22 | 0.0222 | 0.0222 | 17.758027 | 17.758027 | 19.678304 | 90.24 | 0.0 | 3.1445 |  |
| textbook / anaerobio | MetaboEngineer-Pro | 6 | 33.33 | 33.33 | 0.3333 | 0.3333 | 17.888381 | 17.888381 | 19.678304 | 90.9 | 0.0 | 37.025 |  |
| textbook / anaerobio | Silvestre (criterio B) | 1 | - | - | - | - | - | 0.0 | 19.678304 | 0.0 | - | 0.0 | línea base B (medida): silvestre sin knockouts, produccion maxima a su crecimiento optimo |

**Lectura de textbook.** En la corrida final 20261231_221327, StrainDesign devuelve 45 diseños, pero solo 1 (b1241+b0351, 17.758027 mmol/gDW/h) supera la base bajo FVA-mínimo (2.22 % = 1/45); los otros 44 no mantienen producción por encima de la base. cameo devuelve 1 diseño (s0001+b3736) con producción garantizada 0.0 y producción máxima 10.106827, 0.0 % > base en criterio A y 100.0 % en criterio B, 51.36 % del techo, reproducibilidad 0.0 y 5.6357 s. MetaboEngineer-Pro devuelve 6 diseños, 33.33 % > base, mejor producción garantizada 17.888381 y producción máxima 17.888381, con 90.9 % del techo, reproducibilidad 0.0 y 37.025 s. La línea base B (Silvestre) es 0.0.

### iCN900 (cdmm_like y mdm, acetato)

| Medio / Curación | Herramienta | Diseños evaluados | Tasa > base (criterio A) | Tasa > base (criterio B) | Dep. reversibilidad (%) | Artefacto probable (%) | Producción garantizada (criterio A) | Producción máxima (criterio B) | Techo | % del techo | Reproducibilidad | Tiempo (s) | Estado / Notas |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| icn900 / cdmm_like (sin curacion) | cameo | 16 | 43.75 | 100.0 | 0.0 | 0.0 | 5.13098 | 51.987645 | 100.474316 | 51.74 | 0.5 | 218.9713 |  |
| icn900 / cdmm_like (sin curacion) | StrainDesign | 0 | - | - | - | - | - | - | 100.474316 | - | - | 8.8532 | no se pudo comparar (StrainDesign devolvio 1 diseno(s) sin knockouts evaluables; 0 disenos evaluados; crudo=[[]]) |
| icn900 / cdmm_like (sin curacion) | MetaboEngineer-Pro | 15 | 100.0 | 100.0 | 0.0 | 0.0 | 73.965142 | 73.965142 | 100.474316 | 73.62 | 0.0 | 457.2809 |  |
| icn900 / cdmm_like (sin curacion) | Silvestre (criterio B) | 1 | - | - | - | - | - | 14.743165 | 100.474316 | 14.67 | - | 0.0 | línea base B (medida): silvestre sin knockouts, produccion maxima a su crecimiento optimo |
| icn900 / cdmm_like (amid_irreversible) | cameo | 16 | 100.0 | 100.0 | 0.125 | 0.125 | 51.987645 | 51.987645 | 100.474316 | 51.74 | 0.4375 | 212.9578 |  |
| icn900 / cdmm_like (amid_irreversible) | StrainDesign | 0 | - | - | - | - | - | - | 100.474316 | - | - | 7.6133 | no se pudo comparar (StrainDesign devolvio 1 diseno(s) sin knockouts evaluables; 0 disenos evaluados; crudo=[[]]) |
| icn900 / cdmm_like (amid_irreversible) | MetaboEngineer-Pro | 15 | 100.0 | 100.0 | 0.0 | 0.0 | 73.965142 | 73.965142 | 100.474316 | 73.62 | 0.0 | 485.1397 |  |
| icn900 / cdmm_like (amid_irreversible) | Silvestre (criterio B) | 1 | - | - | - | - | - | 14.743165 | 100.474316 | 14.67 | - | 0.0 | línea base B (medida): silvestre sin knockouts, produccion maxima a su crecimiento optimo |
| icn900 / mdm (sin curacion) | cameo | 23 | 100.0 | 100.0 | 0.0435 | 0.0435 | 16.796791 | 24.717674 | 36.701364 | 67.35 | 0.5652 | 222.0969 |  |
| icn900 / mdm (sin curacion) | StrainDesign | 0 | - | - | - | - | - | - | 36.701364 | - | - | 8.1724 | no se pudo comparar (StrainDesign devolvio 1 diseno(s) sin knockouts evaluables; 0 disenos evaluados; crudo=[[]]) |
| icn900 / mdm (sin curacion) | MetaboEngineer-Pro | 15 | 100.0 | 100.0 | 0.0 | 0.0 | 25.806036 | 27.993875 | 36.701364 | 76.27 | 0.0 | 325.6402 |  |
| icn900 / mdm (sin curacion) | Silvestre (criterio B) | 1 | - | - | - | - | - | 7.013636 | 36.701364 | 19.11 | - | 0.0 | línea base B (medida): silvestre sin knockouts, produccion maxima a su crecimiento optimo |
| icn900 / mdm (amid_irreversible) | cameo | 23 | 100.0 | 100.0 | 0.0435 | 0.0435 | 24.717674 | 24.717674 | 36.701364 | 67.35 | 0.5652 | 190.6501 |  |
| icn900 / mdm (amid_irreversible) | StrainDesign | 0 | - | - | - | - | - | - | 36.701364 | - | - | 7.2145 | no se pudo comparar (StrainDesign devolvio 1 diseno(s) sin knockouts evaluables; 0 disenos evaluados; crudo=[[]]) |
| icn900 / mdm (amid_irreversible) | MetaboEngineer-Pro | 15 | 100.0 | 100.0 | 0.0 | 0.0 | 27.993875 | 27.993875 | 36.701364 | 76.27 | 0.0 | 513.7112 |  |
| icn900 / mdm (amid_irreversible) | Silvestre (criterio B) | 1 | - | - | - | - | - | 7.013636 | 36.701364 | 19.11 | - | 0.0 | línea base B (medida): silvestre sin knockouts, produccion maxima a su crecimiento optimo |

**Lectura de iCN900.** En la corrida final 20261231_225855, cameo devuelve 16 diseños en cdmm_like y 23 en mdm (sin curación o con curación): en cdmm_like sin curación tiene 43.75 % > base en criterio A, 100.0 % en B, producción garantizada 5.13098 y máxima 51.987645, con 51.74 % del techo, reproducibilidad 0.5 y 218.9713 s; en cdmm_like con curación, 100.0/100.0 %, 51.987645/51.987645, 51.74 %, 0.4375 y 212.9578 s. En mdm sin curación, 100.0/100.0 %, 16.796791/24.717674, 67.35 %, 0.5652 y 222.0969 s; en mdm con curación, 100.0/100.0 %, 24.717674/24.717674, 67.35 %, 0.5652 y 190.6501 s. StrainDesign no devolvió diseños evaluables (0) en las cuatro condiciones, con la nota cruda `no se pudo comparar (StrainDesign devolvio 1 diseno(s) sin knockouts evaluables; 0 disenos evaluados; crudo=[[]])`. MetaboEngineer-Pro devuelve 15/15/15/15 diseños; las tasas > base son 100.0 % en todos los casos; las producciones garantizadas son 73.965142 / 73.965142 / 25.806036 / 27.993875; los techos son 100.474316 / 100.474316 / 36.701364 / 36.701364, y los porcentajes del techo son 73.62 % / 73.62 % / 76.27 % / 76.27 %. La dependencia de reversibilidad y el artefacto probable de MetaboEngineer son 0.0/0.0 en todos los casos; cameo muestra 0.0/0.0 en cdmm_like sin curación, 0.125/0.125 en cdmm_like con curación y 0.0435/0.0435 en ambas condiciones de mdm. Los tiempos de MetaboEngineer son 457.2809, 485.1397, 325.6402 y 513.7112 s.

### iML1515 / anaerobio (succinato)

| Escenario / Medio | Herramienta | Diseños evaluados | Tasa > base (criterio A) | Tasa > base (criterio B) | Dep. reversibilidad (%) | Artefacto probable (%) | Producción garantizada (criterio A) | Producción máxima (criterio B) | Techo | % del techo | Reproducibilidad | Tiempo (s) | Estado / Notas |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| iml1515 / anaerobio | cameo | 6 | 83.33 | 100.0 | 0.8333 | 0.0 | 1.556154 | 8.890197 | 16.26593 | 54.66 | 0.1667 | 522.3461 |  |
| iml1515 / anaerobio | StrainDesign | 50 | 0.0 | 0.0 | 0.0 | 0.0 | - | 0.0 | 16.26593 | 0.0 | 0.0 | 86.0298 | 50 disenos evaluados con FVA-minimo garantizado = 0.0 bajo el juez unico |
| iml1515 / anaerobio | MetaboEngineer-Pro | 14 | 100.0 | 100.0 | 0.2857 | 0.0 | 10.805575 | 12.388535 | 16.26593 | 76.16 | 0.0714 | 871.8421 |  |
| iml1515 / anaerobio | Silvestre (criterio B) | 1 | - | - | - | - | - | 0.052562 | 16.26593 | 0.32 | - | 0.0 | línea base B (medida): silvestre sin knockouts, produccion maxima a su crecimiento optimo |

**Diagnóstico y lectura de iML1515.** En la corrida final 20261231_232503, StrainDesign devuelve 50 diseños evaluados, pero ninguno supera la base (0.0 % > base en ambos criterios; su producción garantizada es - bajo el juez único y su producción máxima es 0.0). cameo devuelve 6 diseños, con 83.33 % > base en criterio A, 100.0 % en B, producción garantizada 1.556154 y máxima 8.890197, 0.8333 de dependencia de reversibilidad, 0.0 de artefacto probable, 54.66 % del techo, reproducibilidad 0.1667 y 522.3461 s. MetaboEngineer-Pro devuelve 14 diseños, con 100.0 % > base, 0.2857 de dependencia de reversibilidad, 0.0 de artefacto probable, mejor producción garantizada 10.805575 mmol/gDW/h, producción máxima 12.388535, techo 16.26593 (76.16 % del techo), reproducibilidad 0.0714 y 871.8421 s. La línea base B (Silvestre) es 0.052562.

### Diagnóstico textbook (`diagnostico_textbook.md`)

Corrida sobre el modelo textbook (95 reacciones, 137 genes), ambiente anaerobio, producto `EX_lac__D_e`. Producción evaluada de `['b1241', 'b0351']`: 17.758027; línea base WT: 0.0; μ(WT): 0.21166294973531055; μ_min (10 %): 0.021166294973531057.

**Escaneo exhaustivo de parejas (k=2):**

| Poda | Pool (genes) | Descartados | Evaluadas C(n,2) | Superan línea base | ¿b1241+b0351? | Posición en 'parejas' | Posición en 'top10' | Fitness del par |
|---|---|---|---|---|---|---|---|---|
| activos | 62 | 65 | 1891 | 1 | Sí | 1 | — | 17.758027 |
| ninguna | 127 | 0 | 8001 | 1 | Sí | 1 | — | 17.758027 |

Con `poda='ninguna'` el número de combinaciones es C(127,2) con n=127 genes no esenciales: 8001. Con `poda='activos'` el pool es 62 genes y se descartan 65 genes no esenciales no activos. En ambas podas la pareja se recupera en la posición 1 de 'parejas'.

**Búsqueda GA (rejilla reducida: 2 configuraciones × 3 seeds):**

| k | poblacion | generaciones | seeds con fitness > baseline (/3) |
|---|---|---|---|
| 2 | 100 | 60 | 2 |
| 4 | 50 | 60 | 2 |

**Hecho de esta corrida:** con `poda='ninguna'` se evalúan 8001 parejas y se recupera `['b1241', 'b0351']` en la posición 1 de 'parejas'; con `poda='activos'` el pool es 62 genes (se descartan 65) y la pareja también se recupera en la posición 1. La rejilla GA se redujo a dos configuraciones y tres seeds por tiempo de cómputo; no es una rejilla exhaustiva.

**Hipótesis (no comprobada en esta corrida):** la reducción del pool por `poda='activos'` puede afectar la cobertura de combinaciones con genes no esenciales no activos; en este textbook la pareja siguió recuperándose, por lo que esa exclusión no se observa. Esta frase es una hipótesis, no un hecho verificado.

🔗 Fuentes:
- [`comparacion_20261231_221327.md`](resultados/comparacion_herramientas/comparacion_20261231_221327.md) — textbook / anaerobio (corrida final).
- [`comparacion_20261231_225855.md`](resultados/comparacion_herramientas/comparacion_20261231_225855.md) — iCN900 / cdmm_like y mdm (corrida final).
- [`comparacion_20261231_232503.md`](resultados/comparacion_herramientas/comparacion_20261231_232503.md) — iML1515 / anaerobio (corrida final).
- [`diagnostico_textbook.md`](resultados/comparacion_herramientas/diagnostico_textbook.md) — diagnóstico textbook (hecho de esta corrida y hipótesis).

Las corridas 20261229_* y las intermedias 20261230_151833/153607/160619 están en `resultados/obsoletos/` con su `LEEME.md`; no se usan para las tablas de esta sección.

## 🧫 C. difficile (iCN900): Producción y costo de crecimiento

Comparación de 4 medios anaerobios, 100 semillas por medio, con y sin curación del modelo.

### Sin curación

| Medio | μ(WT) | Mejor KO único (producción) | Mejor diseño GA (producción) | μ / μ(WT) |
|---|---|---|---|---|
| aminoacidos | 0.1121 | CD630_27370 = 12.73 | CD630_29540, CD630_11750, CD630_27370 = 55.87 | 0.22 |
| cdmm_like | 0.1864 | CD630_27370 = 14.74 | CD630_29540, CD630_11750, CD630_27370 = 72.94 | 0.25 |
| glucosa_definido | 0.0812 | CD630_29540 = 13.32 | CD630_29540, CD630_27370, CD630_10110 = 30.24 | 0.46 |
| mdm | 0.0621 | CD630_29540 = 16.80 | CD630_01120, CD630_27370, CD630_29580, CD630_03970 = 25.27 | 0.45 |

🔗 Fuente: [`resultados/cdifficile/sin_curacion/comparacion_medios_iCN900_EX_ac_e_20261226_234750.md`](resultados/cdifficile/sin_curacion/comparacion_medios_iCN900_EX_ac_e_20261226_234750.md)

### Con curación

| Medio | Línea base WT | Mejor KO único (producción) | Mejor diseño GA (producción) | μ / μ(WT) |
|---|---|---|---|---|
| aminoacidos | 12.7339 | CD630_29540 = 34.03 | CD630_29550, CD630_34030, CD630_01790, CD630_11750 = 59.79 | 0.16 |
| cdmm_like | 14.7432 | CD630_29540 = 49.48 | CD630_21640, CD630_11750, CD630_29540 = 73.47 | 0.24 |
| glucosa_definido | 6.5242 | CD630_29540 = 29.98 | CD630_29560, CD630_23350, CD630_19930, CD630_05800 = 33.12 | 0.39 |
| mdm | 7.0136 | CD630_29540 = 24.72 | CD630_05800, CD630_19930, CD630_29580 = 28.22 | 0.36 |

🔗 Fuente: [`resultados/cdifficile/con_curacion/comparacion_medios_iCN900_EX_ac_e_20261227_001311.md`](resultados/cdifficile/con_curacion/comparacion_medios_iCN900_EX_ac_e_20261227_001311.md)

### Validación Cruzada Multi-Organismo

Para garantizar que el motor de diseño es **operativo en múltiples organismos**, se ejecutó el pipeline completo en tres especies filogenéticamente distantes:

| Organismo | Modelo | Reacciones | Biomasa Detectada | IDs de Genes | Resultado |
|---|---|---|---|---|---|
| *Escherichia coli* | iML1515 | 2712 | `BIOMASS_Ec_iML1515...` | `bXXXX` | ✅ Pipeline operativo. Diseño computacional frágil (atpB); diseño robusto: ptsH + atpD |
| *Bacillus subtilis* | iYO844 | 1250 | `BIOMASS_BS_10` | `BSUXXXX` | ⚠️ GA se quedó corto (honesto) |
| *Pseudomonas putida* | iJN1463 | 2927 | `BIOMASS_KT2440_Core2` | `PP_XXXX` | ⚠️ GA se quedó corto (honesto) |

---

## 🛡️ Robustez Adversaria y Seguridad de Datos

Como herramienta científica, el software debe fallar de forma segura ante entradas inválidas (evitando "silencios mortales" que generen datos falsos). Se implementó una suite de 10 pruebas adversariales en `benchmark/adversarial_test.py`.

| Categoría | Descripción | Resultado |
|---|---|---|
| **S3** | Rechazo limpio (valida antes de calcular) | **9/10** |
| **S2** | Degradación graciosa (atrapa el error y avisa) | **1/10** |
| **S1** | Silencio mortal (devuelve datos falsos) | **0** ✅ |
| **S0** | Crash (error no controlado) | **0** ✅ |

**Certificación:** El software rechaza limpiamente químicos inexistentes, genes con errores tipográficos, ambientes inválidos y modelos corruptos. En las 10 pruebas adversariales no se detectaron fallos silenciosos (S1) ni crashes (S0); esto no constituye una garantía general, solo cobertura de los casos probados.

---

## 🧬 Resultados del GA (iML1515 → EX_succ_e, anaerobio)

Auditoría completa con **100 semillas**: 100/100 superan la línea base del WT (0.0526; IC 95 % 96–100 %), fitness mediana 10.39, máximo 10.81, 71 diseños mínimos distintos y μ/μ(WT) entre 0.44 y 0.71 según semilla.

🔗 Fuente: [`resultados/ecoli/auditoria_iML1515_EX_succ_e_20261227_010934.md`](resultados/ecoli/auditoria_iML1515_EX_succ_e_20261227_010934.md)

### Escaneo de KO únicos vs. escaneo de parejas

| Análisis | Evaluados | Superan línea base WT (0.0526) | Mejor diseño | Fitness |
|---|---|---|---|---|
| KO únicos (exhaustivo) | 1,316 | 8 | b3731 | 1.5562 |
| Parejas con b3731 | 1,315 | 17 socios mejoran | b3731 + b2415 | 10.8056 |
| **pgi + atpD** (b4025 + b3731) | — | — | **b4025 + b3731** | **10.3909** |

El hallazgo `pgi + atpD` (b4025 + b3731, 10.3909) se sitúa por debajo del mejor par del escaneo exhaustivo de parejas (b3731 + b2415, 10.8056), pero confirma el mismo núcleo biológico: captación de glucosa (PTS/PGI) + ATP sintasa.

---

## 🔬 Comparación con la cepa KJ060 (in silico)

Validación con literatura: `KJ060+atpG` (5 KOs de Jantama et al. 2008 + atpG). Con 5 semillas GA (k=5, pop=50, gens=20), **5/5 semillas superan a `KJ060+atpG`** (mejor fitness 10.81 vs 1.56).

🔗 Fuente: [`resultados/kj060/literatura_run5.log`](resultados/kj060/literatura_run5.log)

| Diseño | k | FVA-min @100% | FVA-min @90% | μ | Retención | Fuente |
|---|---|---|---|---|---|---|
| WT | 0 | 0.0526 | — | 0.1575 | — | — |
| atpB (óptimo in silico k=1) | 1 | 1.5562 | 0.0337 | — | 2.2 % ❌ | — |
| KJ060 familias de isoenzimas (10 genes, sin atpE) | 10 | 7.7872 | 6.3805 | 0.0665 | 81.9 % | — |
| Las mismas + atpE (11 genes) | 11 | 7.1434 | 5.6754 | 0.0596 | 79.5 % | — |
| Núcleo Destilado (in silico) | 4 | 10.1242 | 7.9986 | 0.1071 | 79.0 % ✅ | — |
| Núcleo de 2 genes (ptsH + atpD) | 2 | 10.8056 | 9.0970 | 0.0695 | 84.2 % ✅ | — |
| **KJ060+atpG (literatura)** | **6** | **1.5562** | — | — | — | [`resultados/kj060/literatura_run5.log`](resultados/kj060/literatura_run5.log) |

**Criterios pre-registrados:** A (paridad fitness interno==local): PASS; B (recuperación vs KJ060+atpG): mejor semilla overlap_gen=0/6, overlap_reaccion=1/2; C (calidad): 5/5 semillas superan a KJ060+atpG (mejor fitness=10.8057 vs KJ060+atpG=1.5562).

*(Nota: El valor original de 7.7988 citado en versiones anteriores de este documento no pudo reproducirse y ha sido retirado. El diseño de Jantama original es ΔldhA ΔadhE ΔackA Δ(focA-pflB), por lo que el atpE no pertenece a KJ060).*

**El Valle de Aptitud y las Soluciones Alternativas:** Los primeros 7 knockouts de KJ060 empeoran el fitness (0.0394 y 0.0305), lo que constituye un valle epistático para llegar al diseño de 13 genes. El GA sembrado logró cruzarlo inyectando los escalones intermedios. Sin embargo, el GA puro (sin seeding) **no cruza el valle**, sino que encuentra **soluciones alternativas compactas** (como el núcleo de 2 genes `ptsH+atpD` o el de 4 genes) que sortean el valle por otra ruta metabólica. Esto sugiere que el paisaje de aptitud admite varias soluciones compactas, aunque con 1 de 5 semillas la evidencia es limitada.

---

## 🚀 Instalación

```bash
# 1. Clona el repositorio
git clone https://github.com/diegosancriss16-tech/MetaboEngineer-Pro.git
cd MetaboEngineer-Pro

# 2. Crea y activa entorno virtual
python -m venv venv
# Windows:
venv\Scripts\activate
# Linux/Mac:
source venv/bin/activate

# 3. Instala dependencias
pip install -r requirements.txt

# 4. Ejecuta
python metabo_engineer.py
Nota sobre el modelo: iML1515.xml ya no se distribuye con el repositorio. Descárgalo de BiGG (bigg.ucsd.edu → iML1515 → SBML) y colócalo en la raíz del proyecto, o deja que la herramienta lo descargue la primera vez.
```

## ⚡ Uso rápido y Pipeline de Diseño
Menú interactivo:

```bash
python metabo_engineer.py
```
CLI experto:

```bash
python cli_experto.py --modelo iML1515 --quimico EX_succ_e --ambiente anaerobio --metodo ia --generaciones 20 --poblacion 50 --seed 42
```
Pipeline de Diseño (listo para el laboratorio): el script benchmark/pipeline_design.py automatiza el flujo de trabajo de un investigador (5 etapas: Validación → GA → Destilación LOO → Verificación biológica → Veredicto).

```bash
# Uso estándar (descubre la biomasa automáticamente)
python benchmark/pipeline_design.py --modelo iML1515.xml --target EX_succ_e --ambiente anaerobio --seed 100

# Uso con seeding manual (para forzar genes conocidos)
python benchmark/pipeline_design.py --modelo iML1515.xml --target EX_succ_e --ambiente anaerobio --seeding b3738,b0002
```
## ⚠️ Limitaciones conocidas
Resultados in silico: ningún diseño publicado en este repositorio ha sido validado experimentalmente. Los valores son predicciones del modelo iML1515 en condiciones anaerobias con glucosa a 10 mmol/gDW/h.

Alcance multiorganismo: la herramienta está validada en E. coli y es operativa en otros organismos (levadura, B. subtilis, P. putida). Topologías metabólicas distintas pueden requerir ajustes en los parámetros del GA para superar óptimos locales.

BiGG puede fallar: el servidor tiene caídas intermitentes. Usa la descarga manual si es necesario.

OptKnock heurístico: usamos un GA y una enumeración sobre candidatos acotados, no una optimización bilevel exacta (MILP).

Dependencia de parámetros y azar: el GA puro encontró una solución compacta (núcleo de 2 genes) en 1 de 5 semillas con k=4, población 50 y 15 generaciones. Con presupuestos pequeños (k=3, población 20) converge a óptimos locales como la ATP sintasa.

Cinética ausente: los parámetros kcat/Km no están incluidos por defecto (requieren API de pago de BRENDA) y han sido removidos de los reportes automáticos para evitar confusiones.

Artefacto termodinámico en ATPS4r: el cálculo de eQuilibrator para la ATP sintasa (ATPS4r) da un ΔG' positivo (~52 kJ/mol) porque no incluye el potencial electroquímico de membrana. No es un error del código, sino una limitación metodológica del cálculo puramente estequiométrico.

eQuilibrator: requiere conexión a internet para descargar compuestos.

Margen de viabilidad: el núcleo de 4 genes tiene μ = 0.1071 (2.14× sobre el umbral de viabilidad de 0.05) y el de 2 genes μ = 0.0695 (1.4×). Con restricciones de glucosa severas (glucosa 5), el μ del núcleo de 4 genes cae a 0.0256.

## 🗺️ Roadmap (v0.3.1 y más allá)
☑ FBA + algoritmo genético
☑ OptKnock híbrido
☑ Termodinámica universal
☑ Reportes científicos
☑ Caché + indexación de modelos (reducción de tiempo 6 h → segundos)
☑ CLI experto con argparse
☑ Tests con pytest + CI
☑ Docker
☑ Filtro universal de esencialidad
☑ Simulación aerobia/anaerobia
☑ Validación gen-a-gen contra Keio
☑ Benchmark de solvers (GLPK, SCIP, HiGHS)
☑ Validación KJ060 in silico (familias de isozimas, k=13)
☑ Caracterización del valle de aptitud (5 intermedios, todos viables)
☑ Leave-one-out del diseño epistático (atpF + nrdD)
☑ GA con mutación real y reproducibilidad determinista
☑ GA puro k=4: solución compacta en 1 de 5 semillas (10.8049), reducida por destilación LOO a un núcleo de 2 genes (ptsH + atpD, 10.8056)
☑ Seeding + destilación LOO iterativa: núcleo de 4 genes (10.12)
☑ Suite de pruebas adversariales (0 fallos S0/S1 en los casos probados)
☑ Pipeline de diseño asistido (pipeline_design.py)
□ Validación con ≥30 semillas: ampliar el experimento del GA puro (k=4) para confirmar si el éxito del 1/5 es estadísticamente significativo.
□ Contraste con Jantama (2022): comparar los resultados en fase estacionaria (biomasa = 0) y microaerobiosis con el paper (0.48-0.52 mol/mol) para cerrar la brecha in silico/in vivo.
□ Análisis de flujos (MOMA/ROOM): evaluar la robustez del núcleo de 2 genes (ptsH + atpD) bajo MOMA/ROOM y sin bucles en FBA.
□ Leave-family-out del diseño minimal
□ Restricciones enzimáticas: integración con ECMpy (licencia MIT)
□ Publicación: preprint en bioRxiv documentando el benchmark, la validación y el valle de aptitud
## 📚 Citación y Predecesores
```bibtex
@software{metaboengineer2025,
  author  = {San Miguel Crisantos, Diego},
  title   = {MetaboEngineer Pro: A Suite for Metabolic Engineering and Synthetic Biology},
  year    = {2025},
  version = {v0.3.1},
  url     = {https://github.com/diegosancriss16-tech/MetaboEngineer-Pro}
}
```
OptGene: Patil, K. R., et al. (2005). BMC Bioinformatics, 6(1), 308.

OptKnock: Burgard, A. P., et al. (2003). Biotechnology and Bioengineering, 84(6), 647-657.

COBRApy: Ebrahim, A., et al. (2013). BMC Systems Biology, 7(1), 74.

Keio Collection: Baba, T., et al. (2006). Molecular Systems Biology, 2(1), 2006-0008.

iML1515: Monk, J. M., et al. (2017). Nature Biotechnology, 35(10), 904-908.

Jantama et al.: Jantama, K., et al. (2008). Biotechnology and Bioengineering, 99(5), 1140-1153.

eQuilibrator: Beber, M. E., et al. (2022). eQuilibrator 3.0: a database solution for thermodynamic constant estimation. Nucleic Acids Research, 50(D1), D603-D609.

## 📄 Licencia
Este proyecto está licenciado bajo la PolyForm Noncommercial License 1.0.0.

Required Notice: Copyright Diego San Miguel Crisantos (https://github.com/diegosancriss16-tech/MetaboEngineer-Pro)

✅ Lo que puedes hacer gratis
Usar la herramienta para investigación académica, docencia o uso personal.

Modificar el código, hacer fork y crear nuevas versiones.

Compartir el código con otras personas.

Usarla en universidades, instituciones públicas u organizaciones sin fines de lucro.

❌ Lo que NO puedes hacer sin permiso
Vender la herramienta o un servicio basado en ella.

Usarla dentro de una empresa con fines comerciales.

Ofrecer servicios de consultoría pagados que la utilicen.

💼 ¿Necesitas uso comercial?
Si tu empresa u organización quiere usar MetaboEngineer Pro con fines comerciales, contáctame para acordar una licencia comercial:
📧 diegosancriss16@gmail.com

⚠️ Nota sobre "Open Source": esta licencia es source-available, no OSI-Open-Source. El código es público, auditable y modificable, pero el uso comercial requiere permiso. Ver LICENSE para el texto legal completo.