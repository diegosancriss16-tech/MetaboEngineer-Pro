# Reportes obsoletos

Esta carpeta contiene corridas anteriores o incompletas que no se usan en `README.md` ni en las tablas finales. Las corridas finales de 2026-12-31 están en `resultados/comparacion_herramientas/`:

- `comparacion_20261231_221327.json` / `.md` — textbook / anaerobio.
- `comparacion_20261231_225855.json` / `.md` — iCN900 / cdmm_like y mdm.
- `comparacion_20261231_232503.json` / `.md` — iML1515 / anaerobio.

Las corridas finales anteriores de 2026-12-30 quedaron obsoletas:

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
| `comparacion_20261230_213623.json` / `.md` | Corrida final anterior de textbook, reemplazada por `comparacion_20261231_221327`. |
| `comparacion_20261230_220106.json` / `.md` | Corrida final anterior de iCN900, reemplazada por `comparacion_20261231_225855`. |
| `comparacion_20261230_222131.json` / `.md` | Corrida final anterior de iML1515, reemplazada por `comparacion_20261231_232503`. |
| `comparacion_20261231_205932.json` / `.md` | Corrida intermedia de textbook antes del parsing de tuplas anidadas de cameo (el gen se leyó como `('s0001', 'b3736')` y falló); reemplazada por `comparacion_20261231_221327`. |
| `comparacion_20261231_212307.json` / `.md` | Corrida intermedia de iCN900 antes del parsing de tuplas anidadas de cameo y de registrar la nota cruda `crudo=[[]]` de StrainDesign; reemplazada por `comparacion_20261231_225855`. |
| `comparacion_20261231_214131.json` / `.md` | Corrida intermedia de iML1515 antes del parsing de tuplas anidadas de cameo y con 53 disenos evaluados de StrainDesign; reemplazada por `comparacion_20261231_232503` (50 disenos evaluados). |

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