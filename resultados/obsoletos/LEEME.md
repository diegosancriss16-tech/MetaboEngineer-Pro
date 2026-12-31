# Reportes obsoletos

Esta carpeta contiene corridas anteriores o incompletas que no se usan en `README.md` ni en las tablas finales. Las corridas finales de 2026-12-30 están en `resultados/comparacion_herramientas/`:

- `comparacion_20261230_213623.json` / `.md` — textbook / anaerobio.
- `comparacion_20261230_220106.json` / `.md` — iCN900 / cdmm_like y mdm.
- `comparacion_20261230_222131.json` / `.md` — iML1515 / anaerobio.

## Corridas obsoletas

Estas corridas ya no se usan para las cifras de `README.md`:

| Archivo | Motivo |
|---|---|
| `comparacion_20261230_162630.json` / `.md` | Corrida intermedia de textbook, antes de la corrida final con el adaptador cameo corregido y las columnas `Techo` / `% del techo`; reemplazada por `comparacion_20261230_213623`. |
| `comparacion_20261230_165931.json` / `.md` | Corrida intermedia de iCN900, antes de la corrida final con el adaptador cameo corregido y las columnas `Techo` / `% del techo`; reemplazada por `comparacion_20261230_220106`. |
| `comparacion_20261230_172402.json` / `.md` | Corrida intermedia de iML1515, antes de la corrida final; reemplazada por `comparacion_20261230_222131`. |

## Por qué quedaron estas corridas

| Archivo | Motivo |
|---|---|
| `comparacion_20261229_172458.md` / `.json` | Generadas con el adaptador cameo/cobra invertido (`find_gene_knockout_reactions`); invalidas. |
| `comparacion_20261229_173745.md` / `.json` | Ídem: adaptador cameo/cobra invertido; invalidas. |
| `comparacion_20261229_174922.md` / `.json` | Ídem: adaptador cameo/cobra invertido; invalidas. |
| `comparacion_20261229_202933.md` / `.json` | Ídem: adaptador cameo/cobra invertido; invalidas. |
| `comparacion_20261230_151833.md` / `.json` | Corrida intermedia de textbook, antes de la corrida final con cameo corregido y columnas `Techo` / `% del techo`; reemplazada por `comparacion_20261230_162630.md` (obsoleta, reemplazada por `comparacion_20261230_213623`). |
| `comparacion_20261230_153607.md` / `.json` | Corrida intermedia de iCN900, antes de la corrida final con cameo corregido y columnas `Techo` / `% del techo`; reemplazada por `comparacion_20261230_165931.md` (obsoleta, reemplazada por `comparacion_20261230_220106`). |
| `comparacion_20261230_160619.md` / `.json` | Corrida de textbook en la que cameo no estaba instalado y StrainDesign no encontró soluciones en k<=3; reemplazada por `comparacion_20261230_162630.md` (obsoleta, reemplazada por `comparacion_20261230_213623`). |

Ninguno de estos archivos debe usarse para las cifras de `README.md`.