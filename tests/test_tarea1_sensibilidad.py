import pytest
from cobra.io import load_model

import metabo_engineer as me


@pytest.fixture(scope="module")
def modelo_textbook():
    return load_model("textbook")


def test_diseno_neutro_b0008_no_supera_linea_base(modelo_textbook):
    """b0008 es un knock-out neutro: no debe marcarse como supera_linea_base=True."""
    resultado = me.analizar_sensibilidad(modelo_textbook, "EX_for_e", ["b0008"])
    assert resultado["escenarios"], "La analisis devolvio escenarios vacios."
    invalidos = [e for e in resultado["escenarios"] if e["supera_linea_base"]]
    assert not invalidos, f"Diseño neutro marcado como supera linea base: {invalidos}"


def test_no_devuelve_claves_en_none(modelo_textbook):
    """El resultado no debe contener claves con valor None."""
    resultado = me.analizar_sensibilidad(modelo_textbook, "EX_for_e", ["b0008"])

    def revisar(valor, ruta):
        if isinstance(valor, dict):
            for clave, hijo in valor.items():
                assert hijo is not None, f"{ruta}.{clave} no debe ser None"
                revisar(hijo, f"{ruta}.{clave}")
        elif isinstance(valor, list):
            for indice, hijo in enumerate(valor):
                revisar(hijo, f"{ruta}[{indice}]")

    revisar(resultado, "resultado")


def test_supera_linea_base_usa_la_linea_base_del_escenario(modelo_textbook, monkeypatch):
    """La comparacion es contra la linea base del escenario, no contra prod > 0."""
    modelo = modelo_textbook.copy()
    modelo.reactions.EX_o2_e.bounds = (0, 0)  # anaerobio: el diseno produce lactato
    monkeypatch.setattr(me, "linea_base_wt", lambda *args, **kwargs: 1000.0)

    resultado = me.analizar_sensibilidad(modelo, "EX_lac__D_e", ["b1241", "b0351"])
    assert any(e["produccion_garantizada"] > 0 for e in resultado["escenarios"])
    assert all(not e["supera_linea_base"] for e in resultado["escenarios"])