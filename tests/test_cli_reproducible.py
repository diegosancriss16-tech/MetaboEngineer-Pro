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


def test_metodo_ia_no_depende_del_generador_global(entorno):
    random.seed(1)
    a = cli_experto.metodo_ia(entorno.copy(), PROD, _args(7))
    random.seed(999)
    for _ in range(37):                         # simula una libreria que consume el generador global
        random.random()
    b = cli_experto.metodo_ia(entorno.copy(), PROD, _args(7))
    assert a["genes"] == b["genes"] and a["fitness"] == b["fitness"]


def test_metodo_optknock_no_depende_del_generador_global(entorno):
    random.seed(1)
    a = cli_experto.metodo_optknock(entorno.copy(), PROD, _args(7))
    random.seed(999)
    for _ in range(37):
        random.random()
    b = cli_experto.metodo_optknock(entorno.copy(), PROD, _args(7))
    assert a["genes"] == b["genes"] and a["fitness"] == b["fitness"]
