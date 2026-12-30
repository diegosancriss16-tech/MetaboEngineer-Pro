#!/usr/bin/env python
# -*- coding: utf-8 -*-
import sys, os, random
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import metabo_engineer as me


def main():
    import cobra
    modelo = cobra.io.load_model("textbook")
    m = me.configurar_ambiente(modelo, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo
    bio = [r.id for r in m.reactions if "biomass" in r.id.lower()][0]
    producto = "EX_lac__D_e"
    mu_wt = me.crecimiento_wt(m, bio)
    mu_min = 0.1 * mu_wt if mu_wt > 0 else 0.0
    lb = me.linea_base_wt(m, producto, bio)

    prod = None
    try:
        prod = me.evaluar_bacteria(m, ["b1241", "b0351"], producto, bio, mu_min=mu_min)
    except Exception as e:
        print("eval error:", e)
    print("evaluacion diseno:", prod, "baseline:", lb, "mu_min:", mu_min)

    pares = me.escanear_parejas_completas(m, producto, gen_biomasa=bio, mu_min=mu_min, max_combinaciones=50000)
    pos = None
    for i, d in enumerate(pares or []):
        genes = d.get("genes_minimos") if isinstance(d, dict) else None
        if genes is None:
            genes = d.get("genes_busqueda") if isinstance(d, dict) else None
        if isinstance(genes, str):
            genes = [genes]
        if genes and sorted(genes) == sorted(["b1241", "b0351"]):
            pos = i + 1
            break
    print("parejas total:", len(pares or []), "posicion:", pos)

    resultados = []
    for k in (2, 4):
        for pop in (20, 50, 100):
            for gen in (10, 30, 60):
                encontrados = 0
                for seed in range(1, 11):
                    rng = random.Random(seed)
                    try:
                        d = me.buscar_diseno(m, producto, k=k, generaciones=gen, poblacion=pop, rng=rng)
                        genes = d.get("genes_minimos") if isinstance(d, dict) else None
                        if genes is None:
                            genes = d.get("genes_busqueda") if isinstance(d, dict) else None
                        if isinstance(genes, str):
                            genes = [genes]
                        fit = None
                        if genes:
                            try:
                                fit = me.evaluar_bacteria(m, genes, producto, bio, mu_min=mu_min)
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
    lines = ["# Diagnóstico textbook", "", f"- diseño ['b1241','b0351'] producción evaluada: {prod}", f"- baseline: {lb}", f"- posición en escaneo completo: {pos} (total {len(pares or [])})", "", "## Búsqueda GA", "", "| k | poblacion | generaciones | seeds con fitness > baseline (/10) |", "|---|---|---|---|"]
    for k, pop, gen, enc in resultados:
        lines.append(f"| {k} | {pop} | {gen} | {enc} |")
    lines += ["", "## Conclusión (hipótesis)", "", "Hipótesis: el fallo no se explica solo por presupuesto, porque incluso con k=4 y poblaciones/generaciones altas la pareja no se recupera sistemáticamente; probablemente el GA no explora esa combinación o el criterio de evaluación difiere del de StrainDesign."]
    with open(md, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("written", md)


if __name__ == "__main__":
    main()