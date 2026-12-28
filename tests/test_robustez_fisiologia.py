import copy

import pytest

import metabo_engineer as me


def test_modo_robusto_le_estandar(modelo_textbook):
    bio = [r.id for r in modelo_textbook.reactions if "biomass" in r.id.lower()][0]
    m = modelo_textbook.copy()
    m.reactions.EX_ac_e.bounds = (0, 1000.0)
    genes = ["b0720"] if "b0720" in m.genes else [list(m.genes)[0].id]
    est = me.evaluar_bacteria(m.copy(), genes, "EX_ac_e", bio, modo_fitness="estandar")
    rob = me.evaluar_bacteria(m.copy(), genes, "EX_ac_e", bio, modo_fitness="robusto_90")
    assert rob <= est + 1e-9


def test_envolvente_no_mutates(modelo_textbook):
    bio = [r.id for r in modelo_textbook.reactions if "biomass" in r.id.lower()][0]
    m = modelo_textbook.copy()
    m.reactions.EX_ac_e.bounds = (0, 1000.0)
    snap = copy.deepcopy(m)
    pts = me.calcular_envolvente_produccion(m, "EX_ac_e", [], puntos=6)
    assert len(pts) == 6
    assert pts[0]["fraccion_mu"] == 0.0
    # model unchanged
    assert m.reactions.get_by_id(bio).lower_bound == snap.reactions.get_by_id(bio).lower_bound


def test_validar_fisiologia(modelo_textbook):
    bio = [r.id for r in modelo_textbook.reactions if "biomass" in r.id.lower()][0]
    m = modelo_textbook.copy()
    m.reactions.EX_ac_e.bounds = (0, 1000.0)
    res = me.validar_diseno_fisiologico(m, "EX_ac_e", [])
    assert "pfba" in res or "pfba_produccion" in res
    assert "moma_lineal" in res or "moma_lineal_produccion" in res