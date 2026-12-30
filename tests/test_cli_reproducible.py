"""Reproducibilidad del CLI: la misma --seed debe dar el mismo diseno, aunque las librerias
(lectura de SBML, solvers...) consuman el generador global de `random` de forma distinta
en cada version o maquina.
"""
import argparse
import random
import sys

import pytest

import cli_experto

PROD = "EX_succ_e"


def _args(seed):
    return argparse.Namespace(mutaciones=2, generaciones=3, poblacion=8, seed=seed)


@pytest.fixture
def entorno(modelo_textbook, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                 # el cache de esencialidad se escribe en ./benchmark/results
    return modelo_textbook


def test_metodo_optknock_rechazado_por_el_cli():
    """--metodo optknock dejo de ser una opcion valida: el CLI debe rechazarlo."""
    parser = cli_experto.build_parser()
    with pytest.raises(SystemExit) as excinfo:
        parser.parse_args(["-m", "textbook", "-q", "EX_succ_e", "--metodo", "optknock"])
    assert excinfo.value.code == 2


def test_cli_parejas_completas_sin_nameerror(monkeypatch, capsys):
    monkeypatch.setattr(cli_experto, "cargar_modelo_universal", lambda m: (__import__("cobra").io.load_model("textbook"), "Modelo 'textbook' cargado desde bundle COBRApy."))
    # El GA devuelve un diseno viable fijo para forzar la entrada al bloque `if args.parejas_completas:`.
    # `metodo_ia` lee `buscar_diseno` desde el espacio de nombres de `cli_experto`, por eso se parchea ahi.
    monkeypatch.setattr(cli_experto, "buscar_diseno", lambda *a, **k: {
        "genes_busqueda": ["b0720"],
        "fitness_busqueda": 0.5,
        "genes": ["b0720"],
        "genes_minimos": ["b0720"],
        "fitness": 0.5,
        "linea_base": 0.0,
        "mu_min": 0.08,
        "evaluaciones_unicas": 10,
    })
    monkeypatch.setattr(sys, "argv", ["cli_experto.py", "-m", "textbook", "-q", "EX_succ_e", "--parejas-completas"])
    rc = cli_experto.main()
    assert rc == 0
    capturado = capsys.readouterr()
    assert "NameError" not in (capturado.out + capturado.err)


def test_metodo_ia_no_depende_del_generador_global(entorno):
    random.seed(1)
    a = cli_experto.metodo_ia(entorno.copy(), PROD, _args(7))
    random.seed(999)
    for _ in range(37):                         # simula una libreria que consume el generador global
        random.random()
    b = cli_experto.metodo_ia(entorno.copy(), PROD, _args(7))
    assert a["genes"] == b["genes"] and a["fitness"] == b["fitness"]


