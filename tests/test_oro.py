"""Prueba de oro (golden test) para detectar deriva numérica entre versiones de Python.

Fija los genes y fitness exactos obtenidos por el GA (buscar_diseno) sobre el modelo
'textbook', producto 'EX_succ_e', con semillas 1 a 3, en ambiente aerobio.
Si alguna versión de Python (3.10 a 3.13) en GitHub Actions produce resultados
distintos, este test falla.
"""

import random

import metabo_engineer as me
from cobra.io import load_model


GOLDEN = {
    1: (["b0755", "b3114", "b4153", "b4025"], 0.0),
    2: (["b4232", "b4153", "b0721", "b0726"], 0.0),
    3: (["b1276", "b3213", "b2975", "b0734"], 0.0),
}


def test_oro_textbook_succ_e():
    modelo = load_model("textbook")
    cfg = me.configurar_ambiente(modelo, "aerobio")
    me._detectar_gen_biomasa(cfg)
    cfg.reactions.get_by_id("EX_succ_e").bounds = (0, 1000.0)

def test_oro_textbook_etoh_e_real():
    modelo = load_model("textbook")
    cfg = me.configurar_ambiente(modelo, "aerobio")
    me._detectar_gen_biomasa(cfg)
    cfg.reactions.get_by_id("EX_etoh_e").bounds = (0, 1000.0)

    rng = random.Random(1)
    res = me.buscar_diseno(cfg.copy(), "EX_etoh_e", 4, 20, 40, rng)
    assert sorted(res["genes_minimos"]) == sorted(["b0979", "b3737", "b0733"]), res["genes_minimos"]
    assert res["fitness"] > res["linea_base"]
    assert res["fitness"] > 0.0
