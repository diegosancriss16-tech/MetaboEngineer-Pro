#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
CLI unificado `metabo` de MetaboEngineer Pro.

Subcomandos:
    metabo design    diseno de cepa (delega en cli_experto.py)
    metabo audit     auditoria reproducible (delega en auditoria.py)
    metabo compare   comparacion de medios

Los CLI originales (cli_experto.py, auditoria.py) se mantienen completamente compatibles.
"""

import argparse
import sys

import auditoria
import cli_experto


def _ejecutar_cli_experto(argv_design):
    """Ejecuta cli_experto.main con argv sustituido y lo restaura al salir."""
    previo = sys.argv
    sys.argv = ["cli_experto.py"] + argv_design
    try:
        return cli_experto.main()
    finally:
        sys.argv = previo


def cmd_design(args):
    argv = ["-m", args.modelo, "-q", args.quimico,
            "--metodo", args.metodo,
            "--ambiente", args.ambiente,
            "--generaciones", str(args.generaciones),
            "--poblacion", str(args.poblacion),
            "--mutaciones", str(args.mutaciones)]
    if args.medio:
        argv += ["--medio", args.medio]
    if args.curacion:
        argv += ["--curacion", args.curacion]
    if args.config_medios:
        argv += ["--config-medios", args.config_medios]
    if args.seed is not None:
        argv += ["--seed", str(args.seed)]
    if args.inyectar:
        argv.append("--inyectar")
    if args.parejas_completas:
        argv.append("--parejas-completas")
    if args.exportar_sbml:
        argv.append("--exportar-sbml")
    return _ejecutar_cli_experto(argv)


def cmd_audit(args):
    argv = ["-m", args.modelo, "-q", args.quimico,
            "--ambiente", args.ambiente,
            "--semillas", str(args.semillas),
            "--generaciones", str(args.generaciones),
            "--poblacion", str(args.poblacion),
            "--mutaciones", str(args.mutaciones),
            "--workers", str(args.workers)]
    if args.medio:
        argv += ["--medio", args.medio]
    if args.curacion:
        argv += ["--curacion", args.curacion]
    if args.config_medios:
        argv += ["--config-medios", args.config_medios]
    if args.sin_escaneo:
        argv.append("--sin-escaneo")
    if args.parejas:
        argv.append("--parejas")
    if args.parejas_completas:
        argv.append("--parejas-completas")
    if args.comparar_exacto:
        argv.append("--comparar-exacto")
    if args.exportar_sbml:
        argv.append("--exportar-sbml")
    return auditoria.main(argv)


def cmd_compare(args):
    """Compara varios medios sobre el mismo modelo y producto."""
    if args.medios.strip().lower() == "todos":
        nombres = "todos"
    else:
        nombres = [n.strip() for n in args.medios.split(",") if n.strip()]
    resultados = auditoria.comparar_medios(
        args.modelo, args.quimico, args.ambiente, nombres,
        semillas=args.semillas, generaciones=args.generaciones,
        poblacion=args.poblacion, mutaciones=args.mutaciones,
        escaneo=not args.sin_escaneo, nombre_curacion=args.curacion,
        config_medios=args.config_medios, workers=args.workers,
        exportar_sbml=args.exportar_sbml)
    for r in resultados:
        auditoria.escribir_reporte(r)
    md, js = auditoria.escribir_comparacion(resultados, args.modelo, args.quimico)
    print(f"\nTabla comparativa: {md}\nDatos:            {js}")
    print("VEREDICTOS: " + ", ".join(f"{r['medio']}={r['veredicto']}" for r in resultados))
    return 1 if any(r["veredicto"] == "FALLO" for r in resultados) else 0


def build_parser():
    parser = argparse.ArgumentParser(
        prog="metabo",
        description="MetaboEngineer Pro: CLI unificado (design, audit, compare).")
    sub = parser.add_subparsers(dest="comando", required=True)

    p_design = sub.add_parser("design", help="Disenar una cepa (delega en cli_experto.py).")
    p_design.add_argument("-m", "--modelo", required=True)
    p_design.add_argument("-q", "--quimico", required=True)
    p_design.add_argument("--metodo", choices=["ia", "integral"], default="ia")
    p_design.add_argument("--ambiente", choices=["aerobio", "anaerobio"], default="aerobio")
    p_design.add_argument("--medio", default=None,
                          help="Nombre de un medio definido en medios.py.")
    p_design.add_argument("--curacion", default=None,
                          help="Nombre de una curacion definida en medios.py.")
    p_design.add_argument("--config-medios", default=None,
                          help="Ruta a un YAML con medios y curaciones personalizados.")
    p_design.add_argument("--generaciones", type=int, default=10)
    p_design.add_argument("--poblacion", type=int, default=20)
    p_design.add_argument("--mutaciones", type=int, default=4)
    p_design.add_argument("--seed", type=int, default=None,
                          help="Semilla aleatoria (por defecto: autogenerada).")
    p_design.add_argument("--inyectar", action="store_true",
                          help="Inyecta la ruta heterologa de cafeina si aplica.")
    p_design.add_argument("--parejas-completas", action="store_true",
                          help="Anade escaneo exhaustivo de parejas k=2.")
    p_design.add_argument("--exportar-sbml", action="store_true",
                          help="Exporta la mejor cepa disenada a SBML en reportes/.")
    p_design.set_defaults(func=cmd_design)

    p_audit = sub.add_parser("audit", help="Auditoria reproducible (delega en auditoria.py).")
    p_audit.add_argument("-m", "--modelo", required=True)
    p_audit.add_argument("-q", "--quimico", required=True)
    p_audit.add_argument("--ambiente", choices=["aerobio", "anaerobio"], default="anaerobio")
    p_audit.add_argument("--medio", default=None)
    p_audit.add_argument("--curacion", default=None)
    p_audit.add_argument("--config-medios", default=None)
    p_audit.add_argument("--semillas", type=int, default=10)
    p_audit.add_argument("--generaciones", type=int, default=10)
    p_audit.add_argument("--poblacion", type=int, default=20)
    p_audit.add_argument("--mutaciones", type=int, default=4)
    p_audit.add_argument("--sin-escaneo", action="store_true", help="Omite el escaneo de KO unicos.")
    p_audit.add_argument("--parejas", action="store_true")
    p_audit.add_argument("--parejas-completas", action="store_true")
    p_audit.add_argument("--comparar-exacto", action="store_true")
    p_audit.add_argument("--workers", type=int, default=1,
                         help="Semillas en paralelo con ProcessPoolExecutor cuando > 1.")
    p_audit.add_argument("--exportar-sbml", action="store_true",
                         help="Exporta la mejor cepa disenada a SBML en reportes/.")
    p_audit.set_defaults(func=cmd_audit)

    p_compare = sub.add_parser("compare", help="Comparar medios o disenos.")
    p_compare.add_argument("-m", "--modelo", required=True)
    p_compare.add_argument("-q", "--quimico", required=True)
    p_compare.add_argument("--ambiente", choices=["aerobio", "anaerobio"], default="anaerobio")
    p_compare.add_argument("--medios", required=True,
                           help="Lista de medios separada por comas o 'todos'.")
    p_compare.add_argument("--config-medios", default=None)
    p_compare.add_argument("--semillas", type=int, default=10)
    p_compare.add_argument("--generaciones", type=int, default=10)
    p_compare.add_argument("--poblacion", type=int, default=20)
    p_compare.add_argument("--mutaciones", type=int, default=4)
    p_compare.add_argument("--sin-escaneo", action="store_true")
    p_compare.add_argument("--workers", type=int, default=1)
    p_compare.add_argument("--exportar-sbml", action="store_true")
    p_compare.set_defaults(func=cmd_compare)

    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)
