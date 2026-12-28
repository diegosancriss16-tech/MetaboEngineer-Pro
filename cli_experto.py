#!/usr/bin/env python
# -*- coding: utf-8 -*-

import argparse
import logging
import os
import sys
import random
import traceback
from datetime import datetime
from pathlib import Path

import metabo_engineer as me


from metabo_engineer import (
    _detectar_gen_biomasa,
    cargar_modelo_universal,
    evaluar_bacteria,
    configurar_ambiente,
    traducir_gen_uniprot,
    analisis_profundo,
    inyectar_ruta_heterologa,
    exportar_cepa_sbml,
    __version__,
)
from medios import obtener_medio, obtener_curacion, cargar_configuracion_yaml
from metabo_engineer import (_taxon_uniprot, minimizar_diseno, construir_proveniencia,
                             _exportar_resultado_json, crecimiento_minimo, linea_base_wt, buscar_diseno)

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cli_experto.py",
        description="MetaboEngineer Pro - CLI no interactivo."
    )
    parser.add_argument("-m", "--modelo", required=True)
    parser.add_argument("-q", "--quimico", required=True)
    parser.add_argument("--metodo", choices=["ia", "integral"], default="ia")
    parser.add_argument("--ambiente", choices=["aerobio", "anaerobio"], default="aerobio")
    parser.add_argument("--medio", default=None,
                        help="Nombre de un medio definido en medios.py (por defecto: el del modelo, si existe).")
    parser.add_argument("--curacion", default=None,
                        help="Nombre de una curacion de reacciones definida en medios.py (opcional; nunca se aplica sola).")
    parser.add_argument("--config-medios", default=None,
                        help="Ruta a un YAML con medios y curaciones personalizados (ej. config/medios_personalizados.yaml). "
                             "--medio/--curacion seleccionan la entrada dentro del YAML (por defecto la primera entrada).")
    parser.add_argument("--generaciones", type=int, default=10)
    parser.add_argument("--poblacion", type=int, default=20)
    parser.add_argument("--mutaciones", type=int, default=4)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--inyectar", action="store_true")
    parser.add_argument("--parejas-completas", action="store_true",
                        help="Ejecuta el escaneo exhaustivo de parejas k=2 (optimo exacto) y lo compara con el diseno del GA.")
    parser.add_argument("--exportar-sbml", action="store_true",
                        help="Exporta la mejor cepa disenada a SBML dentro de reportes/ (knockouts aplicados sobre copia del modelo).")
    return parser

def setup_logging():
    os.makedirs("logs", exist_ok=True)
    log_file = f"logs/cli_{datetime.now():%Y%m%d_%H%M%S}.log"
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", handlers=[logging.FileHandler(log_file, encoding="utf-8")])
    return log_file

def metodo_ia(modelo, quimico, args):
    rng = random.Random(getattr(args, "seed", None))
    res = buscar_diseno(modelo, quimico, getattr(args, "mutaciones", 4), args.generaciones, args.poblacion, rng, crossover_split=3)
    mejor = {"genes": res["genes_busqueda"], "fitness": res["fitness_busqueda"]}
    modelo._buscar_diseno_result = res
    return mejor

def evaluador_de(metodo, modelo, quimico, gen_biomasa, mu_min):
    """Misma funcion de fitness que usa la busqueda (ia/integral), con cache propio (para minimizar y re-evaluar).

    `metodo` se acepta por compatibilidad; hoy solo existe el evaluador de produccion garantizada.
    """
    cache = {}
    return lambda g: evaluar_bacteria(modelo, list(g), quimico, gen_biomasa, _cache=cache, mu_min=mu_min)


FITNESS_FALLO_TOTAL = -1e5  # evaluar_bacteria devuelve -1e6 cuando una evaluacion falla


def verificar_resultado(mejor, metodo, linea_base=0.0):
    """Imprime el estado del resultado y devuelve el codigo de salida (0 = hay acoplamiento)."""
    if mejor["fitness"] <= FITNESS_FALLO_TOTAL:
        print("[ERROR] Ningun diseno conservo el crecimiento minimo exigido (fitness = -1e6). "
              "Reduce los genes a apagar o revisa el medio y el quimico objetivo.", file=sys.stderr)
        return 5
    if linea_base > 0 and mejor["fitness"] <= linea_base + 1e-6:
        print(f"\n[WARN] {metodo.upper()} no supera la linea base del WT ({linea_base:.4f} mmol/gDW/h; el organismo silvestre "
              "ya produce eso): no hay diseno que analizar. Prueba con mas generaciones, poblacion o genes a apagar.")
        return 1
    if mejor["fitness"] <= 0:
        print(f"\n[WARN] {metodo.upper()} termino sin encontrar acoplamiento (fitness 0): "
              "no hay diseno que analizar. Prueba con mas generaciones, poblacion o genes a apagar.")
        return 1
    else:
        print(f"\n[OK] {metodo.upper()} completado")
    return 0


def main():
    parser = build_parser()
    args = parser.parse_args()
    log_file = setup_logging()
    
    if args.seed is None: args.seed = random.randint(0, 999999)
    random.seed(args.seed)
    print(f"[INFO] Seed: {args.seed}")

    print(f"[INFO] Cargando modelo '{args.modelo}'...")
    try:
        modelo, mensaje = cargar_modelo_universal(args.modelo)
        print(f"[OK] {mensaje} | {len(modelo.reactions)} reacciones")
    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr); return 2

    print(f"[INFO] Configurando ambiente: {args.ambiente.upper()}...")
    try:
        config_yaml_usado = None
        curacion_desde_yaml = False
        if args.config_medios:
            config_yaml_usado = args.config_medios
            cfg = cargar_configuracion_yaml(args.config_medios, modelo)
            medios_yaml = cfg["medios"]
            if not medios_yaml:
                raise ValueError(f"El YAML '{args.config_medios}' no define ningun medio.")
            nombre_yaml = args.medio or next(iter(medios_yaml))
            if nombre_yaml not in medios_yaml:
                raise ValueError(f"Medio '{nombre_yaml}' no esta en el YAML '{args.config_medios}'. "
                                 f"Disponibles: {', '.join(sorted(medios_yaml))}.")
            medio = medios_yaml[nombre_yaml]["limites"]
            nombre_medio = f"{nombre_yaml} (yaml: {args.config_medios})"
            curaciones_yaml = cfg["curaciones"]
            if curaciones_yaml:
                nombre_cur = args.curacion or next(iter(curaciones_yaml))
                if nombre_cur not in curaciones_yaml:
                    raise ValueError(f"Curacion '{nombre_cur}' no esta en el YAML '{args.config_medios}'. "
                                     f"Disponibles: {', '.join(sorted(curaciones_yaml))}.")
                curacion = curaciones_yaml[nombre_cur]["reacciones"]
                nombre_curacion = f"{nombre_cur} (yaml: {args.config_medios})"
                curacion_desde_yaml = True
            else:
                nombre_curacion, curacion = None, None
        else:
            nombre_medio, medio = obtener_medio(args.modelo, args.medio)
            nombre_curacion, curacion = obtener_curacion(args.modelo, args.curacion)
        modelo = configurar_ambiente(modelo, args.ambiente, medio=medio, nombre_medio=nombre_medio,
                                     curacion=curacion, nombre_curacion=nombre_curacion)
    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr); return 2

    if args.quimico not in modelo.reactions:
        if args.inyectar and args.quimico == "EX_caft_e":
            print(f"[INFO] Inyectando ruta heterologa para {args.quimico}...")
            modelo, args.quimico = inyectar_ruta_heterologa(modelo, args.quimico)
            if modelo is None: return 3
        else:
            print(f"[ERROR] '{args.quimico}' no existe. Usa --inyectar.", file=sys.stderr); return 3

    print(f"[INFO] Ejecutando metodo '{args.metodo}'...")

    try:
        if args.metodo == "ia":
            mejor = metodo_ia(modelo, args.quimico, args)
        elif args.metodo == "integral":
            mejor = metodo_ia(modelo, args.quimico, args)
    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr); logging.error(traceback.format_exc()); return 4

    gen_biomasa = _detectar_gen_biomasa(modelo)
    # La linea base del WT solo se define para el fitness de produccion garantizada (ia/integral).
    linea_base = linea_base_wt(modelo, args.quimico, gen_biomasa)
    codigo = verificar_resultado(mejor, args.metodo, linea_base)
    if codigo != 0:
        return codigo

    mu_min = crecimiento_minimo(modelo, gen_biomasa)
    evaluar = evaluador_de(args.metodo, modelo, args.quimico, gen_biomasa, mu_min)
    genes_busqueda = list(mejor["genes"])
    genes_min = minimizar_diseno(genes_busqueda, evaluar)
    mejor = {"genes": genes_min, "fitness": evaluar(genes_min)}
    if len(genes_min) < len(genes_busqueda):
        pasajeros = [g for g in genes_busqueda if g not in genes_min]
        print(f"\n[INFO] Diseno minimizado: bastan {len(genes_min)} de {len(genes_busqueda)} genes. "
              f"Pasajeros (no aportan): {', '.join(pasajeros)}")

    if args.exportar_sbml:
        try:
            ruta_sbml = exportar_cepa_sbml(
                modelo, mejor["genes"],
                str(Path("reportes") / f"cepa_{args.modelo}_{args.quimico}_{datetime.now():%Y%m%d_%H%M%S}.xml"),
                metadatos={"quimico": args.quimico, "ambiente": args.ambiente,
                           "medio": nombre_medio, "curacion": nombre_curacion,
                           "semilla": args.seed, "fitness": mejor["fitness"],
                           "version": __version__},
            )
            print(f"\n[OK] Cepa disenada exportada a SBML: {ruta_sbml}")
        except Exception as e:
            print(f"\n[WARN] No se pudo exportar la cepa a SBML: {e}")

    print(f"     Fitness: {mejor['fitness']:.4f} mmol/gDW/h" + (f"  (linea base del WT: {linea_base:.4f})" if linea_base > 0 else ""))
    print(f"     Genes ({len(mejor['genes'])}): {', '.join(mejor['genes'])}")

    id_uniprot = _taxon_uniprot(args.modelo)
    print(f"\n[INFO] Traduciendo genes (taxon={id_uniprot})...")
    for g in mejor["genes"]:
        nombre, funcion = traducir_gen_uniprot(g, id_uniprot)
        print(f"       {g:>15} | {nombre:<15} | {funcion[:50]}")

    metricas = None
    if args.parejas_completas:
        try:
            gen_biomasa = _detectar_gen_biomasa(modelo)
            res_pc = me.escanear_parejas_completas(modelo, args.quimico, gen_biomasa=gen_biomasa)
            print(f"\n[INFO] Parejas exhaustivas (k=2): {res_pc['evaluadas']:,} pares evaluados, "
                  f"mejor pareja = {', '.join(res_pc['mejor_pareja']['genes'])} = {res_pc['mejor_pareja']['fitness']:.4f} "
                  f"({res_pc['superan_linea_base']} superan la linea base del WT)")
            if metricas is None:
                metricas = {}
            metricas["parejas_completas"] = res_pc
        except Exception as e:
            print(f"[WARN] Parejas exhaustivas fallo: {e}")
    try:
        print("\n[INFO] Analisis profundo + termodinamica...")
        metricas = analisis_profundo(modelo, gen_biomasa, mejor["genes"], args.quimico)
    except Exception as e:
        print(f"[WARN] Analisis profundo fallo: {e}")

    try:
        parametros = {"metodo": args.metodo, "generaciones": args.generaciones, "poblacion": args.poblacion, "mutaciones": args.mutaciones}
        res = getattr(modelo, "_buscar_diseno_result", None)
        if res is not None and "evaluaciones_unicas" in res:
            parametros["evaluaciones_unicas"] = res["evaluaciones_unicas"]
        prov = construir_proveniencia(args.modelo, modelo, args.ambiente, nombre_medio, gen_biomasa, args.seed, parametros,
                                      nombre_curacion=nombre_curacion, curacion=curacion)
        if config_yaml_usado:
            prov.setdefault("medio", {})["origen"] = f"yaml:{config_yaml_usado}"
            if curacion_desde_yaml and prov.get("curacion"):
                prov["curacion"]["origen"] = f"yaml:{config_yaml_usado}"
        ruta = _exportar_resultado_json(args.modelo, args.quimico, args.metodo, mejor["genes"], mejor["fitness"], args.seed,
                                        parametros_extra=parametros, metricas=metricas, proveniencia=prov,
                                        genes_busqueda=genes_busqueda)
        print(f"\n[OK] Resultado reproducible guardado: {ruta}")
    except Exception as e:
        print(f"[WARN] No se pudo guardar el resultado: {e}")

    if args.metodo == "integral":
        try:
            from reporte_investigador import generar_documento_markdown
            print("\n[INFO] Generando reporte cientifico...")
            generar_documento_markdown(modelo, args.modelo, args.quimico, mejor["genes"], mejor["fitness"])
        except Exception as e:
            print(f"[WARN] Reporte fallo: {e}")

    print(f"\n[OK] Sesion completada. Log: {log_file}")
    return 0

if __name__ == "__main__":
    try: sys.exit(main())
    except KeyboardInterrupt: sys.exit(130)