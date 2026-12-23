"""La auditoria debe poder FALLAR (detectar los problemas que antes pasaban en silencio) y nunca caerse."""
import json
from pathlib import Path

import pytest

import auditoria
import metabo_engineer as me

ICN900 = Path("modelos") / "iCN900.xml"
RAPIDO = dict(semillas=2, generaciones=2, poblacion=6, mutaciones=2)


@pytest.fixture(autouse=True)
def _en_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)          # cache de esencialidad y reportes se escriben en el cwd


def _estados(res):
    return {c["nombre"].split(".")[0]: c["estado"] for c in res["checks"]}


def test_auditoria_completa_sobre_textbook():
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", **RAPIDO)
    e = _estados(res)
    assert len(res["checks"]) == 9
    assert res["veredicto"] in ("OK", "CON AVISOS")
    assert e["1"] == e["2"] == e["3"] == e["4"] == e["5"] == "OK"
    assert e["9"] == "OK"                                           # reproducibilidad
    assert "proveniencia" in res and res["proveniencia"]["modelo"]["id"] == "textbook"


def test_modelo_muerto_falla_y_omite_el_resto_sin_caerse(modelo_textbook):
    m = modelo_textbook.copy()
    for ex in m.exchanges:
        if ex.lower_bound < 0:
            ex.lower_bound = 0.0
    m.reactions.ATPM.lower_bound = 0.0
    res = auditoria.auditar("muerto", "EX_succ_e", ambiente="aerobio", modelo=m, **RAPIDO)
    e = _estados(res)
    assert res["veredicto"] == "FALLO" and e["2"] == "FALLO"
    assert all(e[k] == "OMITIDO" for k in ("4", "5", "6", "7", "8", "9"))      # sin resultados sobre un cadaver


def test_producto_inexistente_es_fallo_claro(modelo_textbook):
    res = auditoria.auditar("textbook", "EX_no_existe_e", ambiente="aerobio", modelo=modelo_textbook.copy(), **RAPIDO)
    e = _estados(res)
    assert e["4"] == "FALLO" and res["veredicto"] == "FALLO"
    assert e["7"] == "OMITIDO"


def test_detecta_el_falso_negativo_de_cero_esenciales(modelo_textbook, monkeypatch):
    """Reproduce el sintoma original: una herramienta que reporta 0 genes esenciales."""
    monkeypatch.setattr(me, "obtener_genes_no_esenciales", lambda m, bio: [g.id for g in m.genes])
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", modelo=modelo_textbook.copy(), escaneo=False, **RAPIDO)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("5."))
    assert chk["estado"] == "FALLO" and "discrepan" in chk["detalle"]
    assert res["veredicto"] == "FALLO"


def test_detecta_si_la_herramienta_no_protege_contra_un_modelo_muerto(modelo_textbook, monkeypatch):
    def permisiva(modelo, ambiente, medio=None, nombre_medio=None):
        return modelo.copy()                                          # nunca valida el crecimiento
    original = me.configurar_ambiente
    llamadas = {"n": 0}

    def intermedia(modelo, ambiente, medio=None, nombre_medio=None):
        llamadas["n"] += 1
        return original(modelo, ambiente, medio=medio, nombre_medio=nombre_medio) if llamadas["n"] == 1 else permisiva(modelo, ambiente)
    monkeypatch.setattr(me, "configurar_ambiente", intermedia)
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", modelo=modelo_textbook.copy(), escaneo=False, **RAPIDO)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("3."))
    assert chk["estado"] == "FALLO" and "NO lanzo error" in chk["detalle"]


def test_sin_escaneo_omite_los_chequeos_dependientes():
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", escaneo=False, **RAPIDO)
    e = _estados(res)
    assert e["6"] == "OMITIDO" and e["8"] == "OMITIDO" and e["7"] in ("OK", "AVISO")


def test_reporte_markdown_y_json(tmp_path):
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", escaneo=False, **RAPIDO)
    md, js = auditoria.escribir_reporte(res, directorio=str(tmp_path / "salida"))
    texto = Path(md).read_text(encoding="utf-8")
    assert "Veredicto" in texto and "Chequeos" in texto and "Busqueda por semilla" in texto
    datos = json.loads(Path(js).read_text(encoding="utf-8"))
    assert datos["veredicto"] == res["veredicto"] and len(datos["checks"]) == 9


def test_main_devuelve_codigo_de_salida(capsys):
    argv = ["-m", "textbook", "-q", "EX_succ_e", "--ambiente", "aerobio", "--semillas", "2", "--generaciones", "2",
            "--poblacion", "6", "--mutaciones", "2", "--sin-escaneo"]
    assert auditoria.main(argv) == 0
    assert "VEREDICTO" in capsys.readouterr().out
    assert auditoria.main(["-m", "textbook", "-q", "EX_no_existe_e", "--ambiente", "aerobio", "--semillas", "1", "--sin-escaneo"]) == 1


def _copiar_modelo():
    import shutil
    Path("modelos").mkdir(exist_ok=True)
    shutil.copy(Path(__file__).resolve().parent.parent / ICN900, "modelos/iCN900.xml")


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible (se copia al tmp)")
def test_auditoria_real_icn900_medio_legado_linea_base_cero():
    _copiar_modelo()
    res = auditoria.auditar("iCN900", "EX_ac_e", ambiente="anaerobio", nombre_medio="glucosa_definido", **RAPIDO)
    assert res["veredicto"] != "FALLO" and res["linea_base_wt"] == 0.0
    esen = next(c for c in res["checks"] if c["nombre"].startswith("5."))
    assert esen["estado"] == "OK" and esen["datos"]["esenciales"] == 106
    unicos = next(c for c in res["checks"] if c["nombre"].startswith("6."))
    assert unicos["datos"]["superan_linea_base"] == 8
    assert unicos["datos"]["top10"][0]["gen"] == "CD630_29540"
    assert unicos["datos"]["top10"][0]["fitness"] == pytest.approx(13.3209, abs=1e-3)


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible (se copia al tmp)")
def test_auditoria_real_icn900_mdm_el_wt_ya_produce_acetato():
    """En MDM el WT produce 3.83 mmol/gDW/h de acetato de forma obligada: solo los disenos que lo SUPERAN cuentan."""
    _copiar_modelo()
    res = auditoria.auditar("iCN900", "EX_ac_e", ambiente="anaerobio", **RAPIDO)          # medio por defecto = MDM
    assert res["veredicto"] != "FALLO"
    assert res["linea_base_wt"] == pytest.approx(3.8348, abs=1e-3)
    unicos = next(c for c in res["checks"] if c["nombre"].startswith("6."))
    assert unicos["datos"]["viables"] == 794 and unicos["datos"]["superan_linea_base"] == 31      # no 794: la mayoria solo iguala al WT
    assert unicos["datos"]["top10"][0]["gen"] == "CD630_29540"
    assert unicos["datos"]["top10"][0]["fitness"] == pytest.approx(16.80, abs=1e-2)


def test_la_linea_base_del_wt_se_descuenta_en_textbook_anaerobio():
    res = auditoria.auditar("textbook", "EX_ac_e", ambiente="anaerobio", **RAPIDO)
    assert res["linea_base_wt"] == pytest.approx(8.5036, abs=1e-3)               # fermentacion obligada del WT
    unicos = next(c for c in res["checks"] if c["nombre"].startswith("6."))
    assert unicos["datos"]["superan_linea_base"] < unicos["datos"]["viables"]      # la mayoria de KO solo iguala al WT
    busq = next(c for c in res["checks"] if c["nombre"].startswith("7."))
    for fila in busq["datos"]["por_semilla"]:
        assert fila["exito"] == (fila["fitness_minimo"] > res["linea_base_wt"] + 1e-6)


def test_intervalo_de_wilson():
    lo, hi = auditoria._wilson(5, 10)
    assert (lo, hi) == pytest.approx((0.2366, 0.7634), abs=1e-3)
    lo, hi = auditoria._wilson(100, 100)
    assert lo == pytest.approx(0.963, abs=1e-3) and hi == pytest.approx(1.0)
    assert auditoria._wilson(0, 0) == (0.0, 0.0)
    anchos = [auditoria._wilson(n // 2, n) for n in (10, 30, 100, 200)]
    mitades = [(h - l) / 2 for l, h in anchos]
    assert mitades == sorted(mitades, reverse=True)                              # mas semillas -> intervalo mas estrecho
