# Diagnóstico textbook

- diseño ['b1241','b0351'] producción evaluada: 17.758027
- baseline: 0.0
- posición en escaneo completo: None (total 8)

## Búsqueda GA

| k | poblacion | generaciones | seeds con fitness > baseline (/10) |
|---|---|---|---|
| 2 | 20 | 10 | 0 |
| 2 | 20 | 30 | 2 |
| 2 | 20 | 60 | 3 |
| 2 | 50 | 10 | 2 |
| 2 | 50 | 30 | 3 |
| 2 | 50 | 60 | 4 |
| 2 | 100 | 10 | 3 |
| 2 | 100 | 30 | 4 |
| 2 | 100 | 60 | 7 |
| 4 | 20 | 10 | 0 |
| 4 | 20 | 30 | 1 |
| 4 | 20 | 60 | 3 |
| 4 | 50 | 10 | 1 |
| 4 | 50 | 30 | 4 |
| 4 | 50 | 60 | 4 |
| 4 | 100 | 10 | 3 |
| 4 | 100 | 30 | 4 |
| 4 | 100 | 60 | 4 |

## Conclusión (hipótesis)

Hipótesis: el fallo no se explica solo por presupuesto, porque incluso con k=4 y poblaciones/generaciones altas la pareja no se recupera sistemáticamente; probablemente el GA no explora esa combinación o el criterio de evaluación difiere del de StrainDesign.
