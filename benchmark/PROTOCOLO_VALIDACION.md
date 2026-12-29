# Protocolo de validación y comparación — MetaboEngineer-Pro

**Fecha de pre-registro:** 28 de diciembre de 2026
**Estado:** Pre-registrado antes de ejecutar los experimentos. Ningún parámetro, entrada ni criterio de éxito puede modificarse una vez iniciada la ejecución.

---

## Sección A — Protocolo de validación experimental con Tn-seq (*C. difficile* 630)

### Referencia experimental

- Dembek et al. (2015), *mBio*.
- Cepa experimental de esencialidad: *C. difficile* R20291 (datos de Tn-seq).
- Los datos de esencialidad de R20291 se mapean contra el modelo metabólico de la cepa 630 (`iCN900.xml`).
- Genes mapeados a IDs `CD630_xxxxx` presentes en `iCN900.xml` (vía ortología PDF + nombre enzimático).

### Parámetros del modelo (fijados de antemano)

- Modelo: `iCN900.xml` (900 genes, 1229 reacciones).
- Ambiente: anaerobio.
- Medio primario: `cdmm_like`.
- Medio secundario (sensibilidad declarada): `aminoacidos`.
- Curación: `amid_irreversible`.
- Umbral de esencialidad: `FRACCION_LETAL_KEIO = 0.05` (5 % de `mu(WT)`).

### Regla de comparación

Solo se evalúan los genes presentes simultáneamente en `iCN900.xml` y en el dataset experimental de Dembek et al. (2015), reportando la cobertura (intersección / genes experimentales).

### Métricas pre-registradas

- Precisión, Recall, F1.
- Coeficiente de Correlación de Matthews (MCC).
- Intervalos de confianza al 95 % por remuestreo bootstrap (1.000 réplicas sobre los genes).
- Clasificación individual de falsos positivos (FP) y falsos negativos (FN).

### Criterio de éxito pre-registrado

- MCC > 0 con intervalo de confianza al 95 % que no cruce el cero.
- F1 comparable al de *E. coli* / Keio (~0.54).

---

## Sección B — Protocolo de comparación con `cameo` y `straindesign`

### Herramientas a comparar

Ejecutadas en entorno separado `.venv_benchmark`:

- `cameo` (OptGene y OptKnock).
- `straindesign` (OptKnock y MCS).
- `MetaboEngineer-Pro` (GA y parejas exhaustivas `k <= 2`).

### Entradas idénticas (fijadas de antemano)

1. `iCN900.xml` → `EX_ac_e` (anaerobio, medio `cdmm_like` y `mdm`, `mu_min = 10 %` de `mu(WT)`).
2. `iML1515.xml` → `EX_succ_e` (anaerobio, medio estándar de `iML1515`, `mu_min = 10 %` de `mu(WT)`).

### Presupuesto y semillas

- Mismo máximo de deleciones: `k <= 4` en GA/OptGene; `k <= 2` en métodos exactos/parejas.
- Presupuesto equivalente de evaluaciones.
- 10 semillas fijas (`1..10`) para los métodos estocásticos.

### Juez único

Todos los diseños propuestos por las tres herramientas serán reevaluados con `metabo_engineer.evaluar_bacteria` (misma línea base con tolerancia del 1 % y mismo `mu_min`) y auditados con el Chequeo 10 (dependencia de reversibilidad).

### Tabla de métricas a reportar

- Tasa de diseños que superan la línea base.
- Fracción que depende de artefactos de reversibilidad (Chequeo 10).
- Mejor producción garantizada con crecimiento mínimo.
- Reproducibilidad entre corridas.
- Tiempo de ejecución (segundos).

## Desviaciones documentadas del protocolo (29-dic-2026)

- El MCC binario pre-registrado sobre los 900 genes se reemplazo por **Recall / Sensibilidad sobre los esenciales experimentales mapeados**, porque el material suplementario CSV disponible contiene unicamente la lista positiva de 402 esenciales + 33 ambiguos de R20291, no el genoma completo de ~3.800 genes. Asumir a los genes ausentes como no esenciales introduciria falsos negativos/positivos artificiales, haciendo no interpretable el MCC binario.

---

*Documento pre-registrado el 28 de diciembre de 2026. Sin modificaciones posteriores permitidas.*
