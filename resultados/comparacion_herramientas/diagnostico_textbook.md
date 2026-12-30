# Diagnóstico textbook

- modelo: textbook (95 reacciones, 137 genes), ambiente anaerobio
- producto: EX_lac__D_e
- producción evaluada de ['b1241', 'b0351']: 17.758027
- línea base WT: 0.0
- mu(WT): 0.21166294973531055; mu_min (10 %): 0.021166294973531057

## Escaneo exhaustivo de parejas (k=2)

| Poda | Pool (genes) | Descartados | Evaluadas C(n,2) | Superan línea base | ¿b1241+b0351? | Posición en 'parejas' | Posición en 'top10' | Fitness del par |
|---|---|---|---|---|---|---|---|---|
| activos | 62 | 65 | 1891 | 1 | Sí | 1 | — | 17.758027 |
| ninguna | 127 | 0 | 8001 | 1 | Sí | 1 | — | 17.758027 |

Con `poda='ninguna'` el número de combinaciones es C(n,2) con n = 127 genes no esenciales: 8001. Con `poda='activos'` el pool es 62 genes y se descartan 65 genes no esenciales no activos.

## Búsqueda GA (rejilla reducida: 2 configuraciones × 3 seeds)

| k | poblacion | generaciones | seeds con fitness > baseline (/3) |
|---|---|---|---|
| 2 | 100 | 60 | 2 |
| 4 | 50 | 60 | 2 |

## Conclusión

Hecho de esta corrida: con `poda='ninguna'` el escaneo evalúa C(n,2) con n=127 genes no esenciales (8001 parejas) y recupera la pareja ['b1241', 'b0351'] en la posición 1 de 'parejas'.
Con `poda='activos'` el pool es 62 genes y se descartan 65 genes no esenciales no activos; recupera la pareja ['b1241', 'b0351'] en la posición 1 de 'parejas'.

Hipótesis (no comprobada en esta corrida): la reducción del pool por `poda='activos'` puede afectar la cobertura de combinaciones con genes no esenciales no activos; en este textbook la pareja siguió recuperándose, por lo que esa exclusión no se observa. La rejilla GA se redujo a dos configuraciones y tres seeds por tiempo de cómputo; no es una rejilla exhaustiva.
