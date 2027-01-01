import logging

import pytest
from cobra.io import load_model

import metabo_engineer as me


@pytest.fixture(scope="module")
def modelo_textbook():
    return load_model("textbook")


def test_pfba_exige_crecimiento_minimo(modelo_textbook, monkeypatch):
    """pFBA no debe reportar produccion con crecimiento 0 para b0351+b1241."""
    m = modelo_textbook.copy()
    bio = me._detectar_gen_biomasa(m)
    mu_min = me.crecimiento_minimo(m, bio)
    cotas = {}
    original_pfba = me._pfba

    def pfba_capturada(modelo, **kwargs):
        cotas["biomasa"] = modelo.reactions.get_by_id(bio).lower_bound
        return original_pfba(modelo, **kwargs)

    monkeypatch.setattr(me, "_pfba", pfba_capturada)

    res = me.validar_diseno_fisiologico(m, "EX_ac_e", ["b0351", "b1241"])
    assert cotas["biomasa"] == pytest.approx(mu_min, abs=1e-9)
    assert res["pfba"] < 20.0  # antes daba 20.0 con crecimiento 0


def test_moma_falla_devuelve_none_y_registra_error(modelo_textbook, monkeypatch, caplog):
    """Un fallo de MOMA debe devolver None y registrarse, no convertirse en 0.0 silencioso."""
    m = modelo_textbook.copy()

    def falla(*args, **kwargs):
        raise RuntimeError("MOMA simulado fallido")

    monkeypatch.setattr(me, "_moma", falla)
    with caplog.at_level(logging.ERROR):
        res = me.validar_diseno_fisiologico(m, "EX_ac_e", ["b0351", "b1241"])
    assert res["moma_lineal"] is None
    assert res["moma_lineal_produccion"] is None
    assert any("MOMA" in record.message for record in caplog.records)