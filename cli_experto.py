#!/usr/bin/env python
# -*- coding: utf-8 -*-
import warnings
warnings.filterwarnings("ignore")

import argparse
import logging
import os
import sys
import random
import traceback
from datetime import datetime

from metabo_engineer import (
    _detectar_gen_biomasa,
    _evolucionar,
    cargar_modelo_universal,
    evaluar_acoplamiento_fva,
    evaluar_bacteria,
    genes_candidatos_activos,
    configurar_ambiente,
    obtener_genes_no_esenciales,
    get_organism_id,
    traducir_gen_uniprot,
    analisis_profundo,
    inyectar_ruta_heterologa
)
from medios import obtener_medio, obtener_curacion
from metabo_engineer import (_anunciar_umbral, _taxon_uniprot, minimizar_diseno, construir_proveniencia,
                             _exportar_resultado_json, crecimiento_minimo, linea_base_wt)

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cli_experto.py",
        description="MetaboEngineer Pro - CLI no interactivo."
    )
    parser.add_argument("-m", "--modelo", required=True)
    parser.add_argument("-q", "--quimico", required=True)
    parser.add_argument("--metodo", choices=["ia", "optknock", "integral"], default="ia")
    parser.add_argument("--ambiente", choices=["aerobio", "anaerobio"], default="aerobio")
    parser.add_argument("--medio", default=None,
                        help="Nombre de un medio definido en medios.py (por defecto: el del modelo, si existe).")
    parser.add_argument("--curacion", default=None,
                        help="Nombre de una curacion de reacciones definida en medios.py (opcional; nunca se aplica sola).")
    parser.add_argument("--generaciones", type=int, default=10)
    parser.add_argument("--poblacion", type=int, default=20)
    parser.add_argument("--mutaciones", type=int, default=4)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--inyectar", action="store_true")
    return parser

def setup_logging():
    os.makedirs("logs", exist_ok=True)
    log_file = f"logs/cli_{datetime.now():%Y%m%d_%H%M%S}.log"
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", handlers=[logging.FileHandler(log_file, encoding="utf-8")])
    return log_file

def metodo_ia(modelo, quimico, args):
    gen_biomasa = _detectar_gen_biomasa(modelo)
    modelo.reactions.get_by_id(quimico).bounds = (0, 1000.0)

    # Pool ordenado + generador propio: el resultado depende SOLO de --seed, no del orden de los genes
    # en el SBML ni de cuantas veces las librerias hayan consumido el generador global de random.
    todos_los_genes = sorted(obtener_genes_no_esenciales(modelo, gen_biomasa))
    mu_min = _anunciar_umbral(modelo, gen_biomasa)
    cache = {}
    return _evolucionar(
        todos_los_genes, args.mutaciones, args.generaciones, args.poblacion,
        lambda g: evaluar_bacteria(modelo, g, quimico, gen_biomasa, _cache=cache, mu_min=mu_min),
        crossover_split=3,
        rng=random.Random(getattr(args, "seed", None)),
    )

def metodo_optknock(modelo, quimico, args):
    gen_biomasa = _detectar_gen_biomasa(modelo)
    modelo.reactions.get_by_id(quimico).bounds = (0, 1000.0)

    genes_candidatos = genes_candidatos_activos(modelo)
    if len(genes_candidatos) < 2:
        raise RuntimeError("Pocos genes activos.")

    mu_min = _anunciar_umbral(modelo, gen_biomasa)
    cache = {}
    return _evolucionar(
        genes_candidatos, args.mutaciones, args.generaciones, args.poblacion,
        lambda g: evaluar_acoplamiento_fva(modelo, g, quimico, gen_biomasa, _cache=cache, mu_min=mu_min),
        crossover_split=2,
        rng=random.Random(getattr(args, "seed", None)),
    )

def evaluador_de(metodo, modelo, quimico, gen_biomasa, mu_min):
    """Misma funcion de fitness que uso la busqueda, con cache propio (para minimizar y re-evaluar)."""
    cache = {}
    if metodo == "optknock":
        return lambda g: evaluar_acoplamiento_fva(modelo, list(g), quimico, gen_biomasa, _cache=cache, mu_min=mu_min)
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
        elif args.metodo == "optknock":
            mejor = metodo_optknock(modelo, args.quimico, args)
        elif args.metodo == "integral":
            mejor = metodo_ia(modelo, args.quimico, args)
    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr); logging.error(traceback.format_exc()); return 4

    gen_biomasa = _detectar_gen_biomasa(modelo)
    # La linea base del WT solo se define para el fitness de produccion garantizada (ia/integral).
    linea_base = 0.0 if args.metodo == "optknock" else linea_base_wt(modelo, args.quimico, gen_biomasa)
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

    print(f"     Fitness: {mejor['fitness']:.4f} mmol/gDW/h" + (f"  (linea base del WT: {linea_base:.4f})" if linea_base > 0 else ""))
    print(f"     Genes ({len(mejor['genes'])}): {', '.join(mejor['genes'])}")

    id_uniprot = _taxon_uniprot(args.modelo)
    print(f"\n[INFO] Traduciendo genes (taxon={id_uniprot})...")
    for g in mejor["genes"]:
        nombre, funcion = traducir_gen_uniprot(g, id_uniprot)
        print(f"       {g:>15} | {nombre:<15} | {funcion[:50]}")

    metricas = None
    try:
        print("\n[INFO] Analisis profundo + termodinamica...")
        metricas = analisis_profundo(modelo, gen_biomasa, mejor["genes"], args.quimico)
    except Exception as e:
        print(f"[WARN] Analisis profundo fallo: {e}")

    try:
        parametros = {"metodo": args.metodo, "generaciones": args.generaciones, "poblacion": args.poblacion, "mutaciones": args.mutaciones}
        prov = construir_proveniencia(args.modelo, modelo, args.ambiente, nombre_medio, gen_biomasa, args.seed, parametros,
                                      nombre_curacion=nombre_curacion, curacion=curacion)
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