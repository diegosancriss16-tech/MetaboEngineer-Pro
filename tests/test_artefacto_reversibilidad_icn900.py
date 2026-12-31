import importlib.util
import os

import pytest

import medios
import metabo_engineer as me

ICN900 = __import__("pathlib").Path("modelos") / "iCN900.xml"


def _requisitos_disponibles():
    """Exige el modelo y equilibrator_api; en CI, una omision es un fallo."""
    if not ICN900.exists():
        if os.environ.get("CI") is not None:
            pytest.fail("modelos/iCN900.xml no esta disponible en CI", pytrace=False)
        pytest.skip("modelos/iCN900.xml no disponible")

    if importlib.util.find_spec("equilibrator_api") is None:
        if os.environ.get("CI") is not None:
            pytest.fail("equilibrator_api no esta instalado en CI", pytrace=False)
        pytest.skip("equilibrator_api no instalado")


def _modelo_sin_curacion():
    modelo, _ = me.cargar_modelo_universal(str(ICN900))
    _nombre, medio = medios.obtener_medio("iCN900", "cdmm_like")
    return me.configurar_ambiente(modelo, "anaerobio", medio=medio)


def _modelo_con_curacion():
    modelo, _ = me.cargar_modelo_universal(str(ICN900))
    _nombre, medio = medios.obtener_medio("iCN900", "cdmm_like")
    _cn, curacion = medios.obtener_curacion("iCN900", "amid_irreversible")
    return me.configurar_ambiente(modelo, "anaerobio", medio=medio, curacion=curacion, nombre_curacion=_cn)


def test_icn900_sin_curacion_cd630_27370_es_dependiente_y_artefacto():
    _requisitos_disponibles()
    import equilibrator_api  # noqa: F401

    m = _modelo_sin_curacion()
    bio = me._detectar_gen_biomasa(m)
    r = me.analisis_reversibilidad(m, "EX_ac_e", bio, ["CD630_27370"])
    assert r["dependiente"] is True
    assert r["artefacto_probable"] is True


def test_icn900_con_curacion_cd630_27370_no_es_artefacto():
    _requisitos_disponibles()

    m = _modelo_con_curacion()
    bio = me._detectar_gen_biomasa(m)
    base = me.linea_base_wt(m, "EX_ac_e", bio)
    assert base != 0.0
    r = me.analisis_reversibilidad(m, "EX_ac_e", bio, ["CD630_27370"])
    assert r["dependiente"] is False or r["artefacto_probable"] is False
    assert r["artefacto_probable"] is False
