"""Correcciones de la revision externa: docstring, YAML, menu y taxon de P. putida."""
import contextlib
import inspect
import io
from pathlib import Path

import pandas as pd

import metabo_engineer as me
import organismos

ROOT = Path(__file__).resolve().parents[1]


def test_docstring_clasificar_esencialidad_devuelve_lista():
    doc = inspect.getdoc(me._clasificar_esencialidad)
    assert "Devuelve una lista" in doc
    assert "no esenciales" in doc
    assert "Devuelve (set(esenciales)" not in doc


class _Gen:
    def __init__(self, gen_id):
        self.id = gen_id


class _Rxn:
    def __init__(self, rxn_id):
        self.id = rxn_id
        self.bounds = (0.0, 1000.0)
        self.gene_reaction_rule = ""


class _ModeloFake:
    def __init__(self):
        self.id = "modelo_test"
        self.reactions = [_Rxn("RXN1")]
        self.genes = [_Gen("gene_esencial"), _Gen("gene_no_essential")]
        self.solver = None
        self.objective = None

    def copy(self):
        return _ModeloFake()

    def slim_optimize(self, error_value=0.0):
        return 1.0

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def test_clasificar_esencialidad_devuelve_lista_de_no_esenciales(monkeypatch, tmp_path):
    monkeypatch.setattr(me, "DIRECTORIO_DATOS", tmp_path)
    monkeypatch.setattr(me, "_detectar_ambiente_modelo", lambda modelo: "ambiente")
    monkeypatch.setattr(
        me,
        "single_gene_deletion",
        lambda *args, **kwargs: pd.DataFrame({
            "ids": [["gene_esencial"], ["gene_no_essential"]],
            "growth": [0.0, 1.0],
        }),
    )

    salida = io.StringIO()
    with contextlib.redirect_stdout(salida):
        resultado = me._clasificar_esencialidad(_ModeloFake(), "BIOMASS", 0.1)

    assert isinstance(resultado, list)
    assert resultado == ["gene_no_essential"]


def test_yaml_corrige_erratas():
    texto = (ROOT / "config" / "medios_personalizados.yaml").read_text(encoding="utf-8")
    assert "cenotico" not in texto.lower()
    assert "cetotico" in texto.lower()
    assert "Citato sintasa" not in texto
    assert "Sintasa de citrato" in texto


def test_menu_usa_tope_k3():
    source = (ROOT / "metabo_engineer.py").read_text(encoding="utf-8")
    assert "Enumeración Exhaustiva (k≤3)" in source
    assert "k≤2" not in source


def test_taxon_p_putida_kt2440():
    assert organismos.get_organism_id("iJN1463") == "160488"
    assert organismos.taxon_conocido("iJN1463") is True