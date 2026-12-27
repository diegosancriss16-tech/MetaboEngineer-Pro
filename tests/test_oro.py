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
    bio = me._detectar_gen_biomasa(cfg)
    cfg.reactions.get_by_id("EX_succ_e").bounds = (0, 1000.0)

    for seed in (1, 2, 3):
        rng = random.Random(seed)
        res = me.buscar_diseno(cfg.copy(), "EX_succ_e", 4, 10, 20, rng)
        genes_esperados, fitness_esperado = GOLDEN[seed]
        assert sorted(res["genes_minimos"]) == sorted(genes_esperados), (seed, res["genes_minimos"])
        assert res["fitness"] == fitness_esperado, (seed, res["fitness"])
