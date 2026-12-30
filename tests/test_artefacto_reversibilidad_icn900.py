import pytest

import medios
import metabo_engineer as me

ICN900 = __import__("pathlib").Path("modelos") / "iCN900.xml"


def _modelo_sin_curacion():
    modelo, _ = me.cargar_modelo_universal(str(ICN900))
    _nombre, medio = medios.obtener_medio("iCN900", "cdmm_like")
    return me.configurar_ambiente(modelo, "anaerobio", medio=medio)


def _modelo_con_curacion():
    modelo, _ = me.cargar_modelo_universal(str(ICN900))
    _nombre, medio = medios.obtener_medio("iCN900", "cdmm_like")
    _cn, curacion = medios.obtener_curacion("iCN900", "amid_irreversible")
    return me.configurar_ambiente(modelo, "anaerobio", medio=medio, curacion=curacion, nombre_curacion=_cn)


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_icn900_sin_curacion_cd630_27370_es_dependiente_y_artefacto():
    m = _modelo_sin_curacion()
    bio = me._detectar_gen_biomasa(m)
    r = me.analisis_reversibilidad(m, "EX_ac_e", bio, ["CD630_27370"])
    assert r["dependiente"] is True
    try:
        import equilibrator_api  # noqa: F401
    except ImportError:
        pytest.skip("equilibrator_api no instalado")
    assert r["artefacto_probable"] is True


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_icn900_con_curacion_cd630_27370_no_es_artefacto():
    m = _modelo_con_curacion()
    bio = me._detectar_gen_biomasa(m)
    base = me.linea_base_wt(m, "EX_ac_e", bio)
    assert base != 0.0
    r = me.analisis_reversibilidad(m, "EX_ac_e", bio, ["CD630_27370"])
    assert r["dependiente"] is False or r["artefacto_probable"] is False
    assert r["artefacto_probable"] is False
