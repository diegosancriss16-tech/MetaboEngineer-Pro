"""Reproducibilidad del CLI: la misma --seed debe dar el mismo diseno, aunque las librerias
(lectura de SBML, solvers...) consuman el generador global de `random` de forma distinta
en cada version o maquina.
"""
import argparse
import random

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


def test_metodo_ia_no_depende_del_generador_global(entorno):
    random.seed(1)
    a = cli_experto.metodo_ia(entorno.copy(), PROD, _args(7))
    random.seed(999)
    for _ in range(37):                         # simula una libreria que consume el generador global
        random.random()
    b = cli_experto.metodo_ia(entorno.copy(), PROD, _args(7))
    assert a["genes"] == b["genes"] and a["fitness"] == b["fitness"]


