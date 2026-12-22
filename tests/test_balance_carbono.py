"""Balance de carbono: el rendimiento no debe atribuirse a una sola fuente cuando el medio tiene varias."""
import pytest

import metabo_engineer as me

PROD = "EX_ac_e"


@pytest.fixture
def m(modelo_textbook):
    return modelo_textbook.copy()


def test_una_sola_fuente_organica(m):
    b = me.balance_carbono(m, PROD, 5.0)
    assert b["fuentes"] == {"EX_glc__D_e": 60.0}              # 10 mmol x 6 C
    assert b["suministro"] == 60.0
    assert b["producto_c"] == 10.0                            # 5 mmol de acetato x 2 C
    assert b["fraccion"] == pytest.approx(10.0 / 60.0)


def test_co2_no_cuenta_como_suministro_organico(m):
    b = me.balance_carbono(m, PROD, 1.0)
    assert "EX_co2_e" in b["no_contabilizadas"] and "EX_co2_e" not in b["fuentes"]


def test_co2_finito_tambien_se_excluye(m):
    m.reactions.EX_co2_e.lower_bound = -5.0
    b = me.balance_carbono(m, PROD, 1.0)
    assert "EX_co2_e" in b["no_contabilizadas"] and b["suministro"] == 60.0


def test_varias_fuentes_se_suman(m):
    m.reactions.EX_fru_e.lower_bound = -5.0                   # 5 mmol x 6 C = 30
    b = me.balance_carbono(m, PROD, 3.0)
    assert set(b["fuentes"]) == {"EX_glc__D_e", "EX_fru_e"}
    assert b["suministro"] == 90.0 and b["fraccion"] == pytest.approx(6.0 / 90.0)


def test_fuente_organica_ilimitada_no_se_inventa_un_suministro(m):
    m.reactions.EX_glc__D_e.lower_bound = -1000.0
    b = me.balance_carbono(m, PROD, 3.0)
    assert b["suministro"] == 0.0 and b["fraccion"] is None
    assert "EX_glc__D_e" in b["no_contabilizadas"]


def test_metabolito_sin_formula_se_avisa(m):
    m.metabolites.glc__D_e.formula = None
    b = me.balance_carbono(m, PROD, 3.0)
    assert "EX_glc__D_e" in b["sin_formula"] and b["fraccion"] is None


def test_producto_sin_formula_no_inventa_fraccion(m):
    m.metabolites.ac_e.formula = None
    b = me.balance_carbono(m, PROD, 3.0)
    assert b["producto_c"] is None and b["fraccion"] is None


# ---------- lo que imprime analisis_profundo ----------
def _analizar(m, capsys):
    m.reactions.get_by_id("EX_succ_e").bounds = (0, 1000.0)
    me.analisis_profundo(m, me._detectar_gen_biomasa(m), [], "EX_succ_e")
    return capsys.readouterr().out


def test_analisis_muestra_crecimiento_del_diseno_y_balance(m, capsys):
    salida = _analizar(m, capsys)
    assert "Crecimiento del diseño" in salida and "100% del WT" in salida
    assert "C-mmol" in salida and "Carbono en producto" in salida


def test_rendimiento_por_glucosa_solo_si_glucosa_es_la_fuente(m, capsys):
    assert "Rendimiento sobre glucosa" in _analizar(m, capsys)          # textbook: solo glucosa


def test_rendimiento_por_glucosa_se_omite_con_varias_fuentes(m, capsys):
    m.reactions.EX_fru_e.lower_bound = -10.0                            # glucosa = 50% del carbono
    salida = _analizar(m, capsys)
    assert "Rendimiento sobre glucosa" not in salida and "mol/mol" not in salida
    assert "C-mmol" in salida
