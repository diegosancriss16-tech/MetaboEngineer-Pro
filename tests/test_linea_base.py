"""Linea base del WT: un diseno solo es mejora si SUPERA lo que el organismo silvestre ya produce."""
import pytest

import cli_experto
import metabo_engineer as me


def _anaerobio(modelo_textbook, q="EX_ac_e"):
    with __import__("contextlib").redirect_stdout(__import__("io").StringIO()):
        m = me.configurar_ambiente(modelo_textbook, "anaerobio")
    m.reactions.get_by_id(q).bounds = (0, 1000.0)
    return m, me._detectar_gen_biomasa(m)


def test_wt_con_fermentacion_obligada_tiene_linea_base_positiva(modelo_textbook):
    m, bio = _anaerobio(modelo_textbook)
    assert me.linea_base_wt(m, "EX_ac_e", bio) == pytest.approx(8.5036, abs=1e-3)


def test_wt_sin_produccion_obligada_tiene_linea_base_cero(modelo_textbook):
    m, bio = _anaerobio(modelo_textbook, "EX_succ_e")
    assert me.linea_base_wt(m, "EX_succ_e", bio) == 0.0


def test_linea_base_no_modifica_el_modelo(modelo_textbook):
    m, bio = _anaerobio(modelo_textbook)
    antes = ({r.id: r.bounds for r in m.reactions}, m.objective_direction, str(m.objective.expression))
    me.linea_base_wt(m, "EX_ac_e", bio)
    assert ({r.id: r.bounds for r in m.reactions}, m.objective_direction, str(m.objective.expression)) == antes


def test_linea_base_en_modelo_muerto_lanza(modelo_textbook):
    m = modelo_textbook.copy()
    for ex in m.exchanges:
        if ex.lower_bound < 0:
            ex.lower_bound = 0.0
    m.reactions.ATPM.lower_bound = 0.0
    with pytest.raises(me.ModeloNoViableError):
        me.linea_base_wt(m, "EX_succ_e", me._detectar_gen_biomasa(m))


def test_linea_base_en_modelo_infactible_lanza(modelo_textbook):
    from cobra import Reaction, Metabolite
    m = modelo_textbook.copy()
    met = Metabolite("X_INF_TEST")
    rxn = Reaction("RX_INF_TEST")
    rxn.add_metabolites({met: 1.0})
    rxn.bounds = (5.0, 10.0)  # produce X_INF_test pero nadie lo consume: LP infactible
    m.add_reactions([rxn])
    with pytest.raises(me.ModeloNoViableError):
        me.linea_base_wt(m, "EX_succ_e", me._detectar_gen_biomasa(m))


def test_linea_base_usa_cota_marginalmente_por_debajo_de_mu(modelo_textbook):
    m, bio = _anaerobio(modelo_textbook)
    import inspect
    src = inspect.getsource(me.linea_base_wt)
    assert "mu * (1 - 1e-9)" in src


def test_un_diseno_que_solo_iguala_al_wt_no_es_exito(capsys):
    assert cli_experto.verificar_resultado({"fitness": 8.5036, "genes": ["g"]}, "ia", linea_base=8.5036) == 1
    out = capsys.readouterr().out
    assert "linea base del WT" in out and "no hay diseno que analizar" in out


def test_un_diseno_por_debajo_de_la_linea_base_tampoco(capsys):
    assert cli_experto.verificar_resultado({"fitness": 3.0, "genes": ["g"]}, "ia", linea_base=8.5) == 1


def test_un_diseno_que_supera_la_linea_base_es_exito(capsys):
    assert cli_experto.verificar_resultado({"fitness": 9.0, "genes": ["g"]}, "ia", linea_base=8.5) == 0
    assert "[OK]" in capsys.readouterr().out


def test_sin_linea_base_el_comportamiento_anterior_se_mantiene(capsys):
    assert cli_experto.verificar_resultado({"fitness": 0.0, "genes": ["g"]}, "ia") == 1
    assert cli_experto.verificar_resultado({"fitness": 0.5, "genes": ["g"]}, "ia") == 0


def test_analisis_profundo_informa_linea_base_y_mejora(modelo_textbook, monkeypatch, capsys):
    m, bio = _anaerobio(modelo_textbook)
    monkeypatch.setattr(me, "analizar_termodinamica_cepa", lambda *a, **k: None)
    met = me.analisis_profundo(m, bio, [], "EX_ac_e")
    assert met["linea_base_wt"] == pytest.approx(8.5036, abs=1e-3)
    assert met["mejora_sobre_wt"] == pytest.approx(0.0, abs=1e-6)                  # sin KO: igual al WT
    assert "Linea base del WT" in capsys.readouterr().out
