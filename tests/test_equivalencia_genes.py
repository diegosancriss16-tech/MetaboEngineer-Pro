import pytest
import metabo_engineer as me


def test_agrupar_colapsa(modelo_textbook):
    grupos = me.agrupar_genes_equivalentes(modelo_textbook, [g.id for g in modelo_textbook.genes])
    assert isinstance(grupos, dict)


def test_normalizar_identifica_mismo():
    mapa = {"g1": ["g1", "g2"]}
    assert me.normalizar_diseno_equivalente(["g1"], mapa) == me.normalizar_diseno_equivalente(["g2"], mapa)
