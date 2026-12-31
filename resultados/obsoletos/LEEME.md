# Reportes obsoletos

Esta carpeta contiene corridas anteriores o incompletas que no se usan en `README.md` ni en las tablas finales. Las corridas finales de 2026-12-30 están en `resultados/comparacion_herramientas/`:

- `comparacion_20261230_162630.md` — textbook / anaerobio.
- `comparacion_20261230_165931.md` — iCN900 / cdmm_like y mdm.
- `comparacion_20261230_172402.md` — iML1515 / anaerobio.

## Por qué quedaron estas corridas

| Archivo | Motivo |
|---|---|
| `comparacion_20261229_172458.md` / `.json` | Generadas con el adaptador cameo/cobra invertido (`find_gene_knockout_reactions`); invalidas. |
| `comparacion_20261229_173745.md` / `.json` | Ídem: adaptador cameo/cobra invertido; invalidas. |
| `comparacion_20261229_174922.md` / `.json` | Ídem: adaptador cameo/cobra invertido; invalidas. |
| `comparacion_20261229_202933.md` / `.json` | Ídem: adaptador cameo/cobra invertido; invalidas. |
| `comparacion_20261230_151833.md` / `.json` | Corrida intermedia de textbook, antes de la corrida final con cameo corregido y columnas `Techo` / `% del techo`; reemplazada por `comparacion_20261230_162630.md`. |
| `comparacion_20261230_153607.md` / `.json` | Corrida intermedia de iCN900, antes de la corrida final con cameo corregido y columnas `Techo` / `% del techo`; reemplazada por `comparacion_20261230_165931.md`. |
| `comparacion_20261230_160619.md` / `.json` | Corrida de textbook en la que cameo no estaba instalado y StrainDesign no encontró soluciones en k<=3; reemplazada por la corrida final `comparacion_20261230_162630.md`. |

Ninguno de estos archivos debe usarse para las cifras de `README.md`.