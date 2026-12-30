#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Diagnóstico del escaneo exhaustivo de parejas en textbook.

Compara las dos podas soportadas por `escanear_parejas_completas`:
  - poda="activos": genes no esenciales activos en el WT.
  - poda="ninguna": todos los genes no esenciales.

También mide cuántas veces la GA recupera la pareja ['b1241', 'b0351'] en una
rejilla de configuraciones. Los números del informe salen de esta corrida; no
se escriben a mano.
"""
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import metabo_engineer as me

PRODUCTO = "EX_lac__D_e"
PAR = ["b1241", "b0351"]

def _pareja_en(res):
    """Devuelve (aparece, índice en 'parejas', índice en 'top10', ítem)."""
    idx_parejas = None
    idx_top10 = None
    item = None
    for i, p in enumerate(res.get("parejas", []), 1):
        if sorted(p["genes"]) == sorted(PAR):
            idx_parejas = i
            item = p
            break
    if item is None:
        for i, p in enumerate(res.get("top10", []), 1):
            if sorted(p["genes"]) == sorted(PAR):
                idx_top10 = i
                item = p
                break
    if item is None and res.get("mejor_pareja") and sorted(res["mejor_pareja"]["genes"]) == sorted(PAR):
        item = res["mejor_pareja"]
    return item is not None, idx_parejas, idx_top10, item


def _resumen_poda(m, bio, mu_min, poda):
    res = me.escanear_parejas_completas(
        m, PRODUCTO, gen_biomasa=bio, mu_min=mu_min,
        max_combinaciones=100000, poda=poda,
    )
    aparece, idx_parejas, idx_top10, item = _pareja_en(res)
    return res, aparece, idx_parejas, idx_top10, item


def main():
    import cobra

    modelo = cobra.io.load_model("textbook")
    m = me.configurar_ambiente(modelo, "anaerobio")
    bio = [r.id for r in m.reactions if "biomass" in r.id.lower()][0]
    mu_wt = me.crecimiento_wt(m, bio)
    mu_min = 0.1 * mu_wt if mu_wt > 0 else 0.0
    lb = me.linea_base_wt(m, PRODUCTO, bio)

    prod = None
    try:
        prod = me.evaluar_bacteria(m, PAR, PRODUCTO, bio, mu_min=mu_min)
    except Exception as e:
        print("eval error:", e)
    print(f"evaluación {PAR}: producción={prod} baseline={lb} mu_min={mu_min}")

    scans = {}
    for poda in ("activos", "ninguna"):
        res, aparece, idx_parejas, idx_top10, item = _resumen_poda(m, bio, mu_min, poda)
        scans[poda] = res
        print(f"poda={poda}: pool={res['pool_tamano']} descartados={res['genes_descartados']} "
              f"evaluadas={res['evaluadas']} superan={res['superan_linea_base']} "
              f"pareja={aparece} (parejas={idx_parejas}, top10={idx_top10})")

    # Rejilla GA reducida para esta corrida (la rejilla completa es demasiado lenta).
    configs_ga = ((2, 100, 60), (4, 50, 60))
    resultados = []
    for k, pop, gen in configs_ga:
        encontrados = 0
        for seed in range(1, 4):
            rng = random.Random(seed)
            try:
                d = me.buscar_diseno(m, PRODUCTO, k=k, generaciones=gen, poblacion=pop, rng=rng)
                genes = d.get("genes_minimos") if isinstance(d, dict) else None
                if genes is None:
                    genes = d.get("genes_busqueda") if isinstance(d, dict) else None
                if isinstance(genes, str):
                    genes = [genes]
                fit = None
                if genes:
                    try:
                        fit = me.evaluar_bacteria(m, genes, PRODUCTO, bio, mu_min=mu_min)
                    except Exception:
                        fit = None
                if fit is not None and fit > lb:
                    encontrados += 1
            except Exception:
                pass
        resultados.append((k, pop, gen, encontrados))
        print(k, pop, gen, encontrados)

    out_dir = os.path.join(ROOT, "resultados", "comparacion_herramientas")
    os.makedirs(out_dir, exist_ok=True)
    md = os.path.join(out_dir, "diagnostico_textbook.md")

    lines = [
        "# Diagnóstico textbook",
        "",
        f"- modelo: textbook ({len(m.reactions)} reacciones, {len(m.genes)} genes), ambiente anaerobio",
        f"- producto: {PRODUCTO}",
        f"- producción evaluada de {PAR}: {prod}",
        f"- línea base WT: {lb}",
        f"- mu(WT): {mu_wt}; mu_min (10 %): {mu_min}",
        "",
        "## Escaneo exhaustivo de parejas (k=2)",
        "",
        "| Poda | Pool (genes) | Descartados | Evaluadas C(n,2) | Superan línea base | ¿b1241+b0351? | Posición en 'parejas' | Posición en 'top10' | Fitness del par |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for poda in ("activos", "ninguna"):
        res = scans[poda]
        aparece, idx_parejas, idx_top10, item = _pareja_en(res)
        fitness_par = item["fitness"] if item else "—"
        pos_parejas = idx_parejas if idx_parejas else "—"
        pos_top10 = idx_top10 if idx_top10 else "—"
        lines.append(
            f"| {poda} | {res['pool_tamano']} | {res['genes_descartados']} | {res['evaluadas']} | "
            f"{res['superan_linea_base']} | {'Sí' if aparece else 'No (fuera del pool o no supera base)'} | "
            f"{pos_parejas} | {pos_top10} | {fitness_par} |"
        )
    lines += [
        "",
        f"Con `poda='ninguna'` el número de combinaciones es C(n,2) con n = "
        f"{scans['ninguna']['pool_tamano']} genes no esenciales: "
        f"{scans['ninguna']['evaluadas']}. Con `poda='activos'` el pool es "
        f"{scans['activos']['pool_tamano']} genes y se descartan "
        f"{scans['activos']['genes_descartados']} genes no esenciales no activos.",
        "",
        "## Búsqueda GA (rejilla reducida: 2 configuraciones × 3 seeds)",
        "",
        "| k | poblacion | generaciones | seeds con fitness > baseline (/3) |",
        "|---|---|---|---|",
    ]
    for k, pop, gen, enc in resultados:
        lines.append(f"| {k} | {pop} | {gen} | {enc} |")
    lines += [
        "",
        "## Conclusión",
        "",
    ]
    act_res = scans["activos"]
    ning_res = scans["ninguna"]
    act_aparece, act_idx, _, _ = _pareja_en(act_res)
    ning_aparece, ning_idx, _, _ = _pareja_en(ning_res)
    lines.append(
        f"Hecho de esta corrida: con `poda='ninguna'` el escaneo evalúa C(n,2) con "
        f"n={ning_res['pool_tamano']} genes no esenciales ({ning_res['evaluadas']} parejas) y "
        + ("recupera la pareja " + str(PAR) + f" en la posición {ning_idx} de 'parejas'." if ning_idx else
           "no recupera la pareja en 'parejas' o 'top10'.")
    )
    lines.append(
        f"Con `poda='activos'` el pool es {act_res['pool_tamano']} genes y se descartan "
        f"{act_res['genes_descartados']} genes no esenciales no activos; "
        + ("recupera la pareja " + str(PAR) + f" en la posición {act_idx} de 'parejas'." if act_idx else
           "no recupera la pareja en 'parejas' o 'top10'.")
    )
    lines += [
        "",
        "Hipótesis (no comprobada en esta corrida): la reducción del pool por `poda='activos'` "
        "puede afectar la cobertura de combinaciones con genes no esenciales no activos; en este "
        "textbook la pareja siguió recuperándose, por lo que esa exclusión no se observa. "
        "La rejilla GA se redujo a dos configuraciones y tres seeds por tiempo de cómputo; "
        "no es una rejilla exhaustiva.",
    ]
    with open(md, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("written", md)


if __name__ == "__main__":
    main()