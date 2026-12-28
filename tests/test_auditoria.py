"""La auditoria debe poder FALLAR (detectar los problemas que antes pasaban en silencio) y nunca caerse."""
import json
from datetime import datetime
from pathlib import Path

import pytest

import auditoria
import metabo_engineer as me

ICN900 = Path("modelos") / "iCN900.xml"
RAPIDO = dict(semillas=2, generaciones=2, poblacion=6, mutaciones=2)


@pytest.fixture(autouse=True)
def _en_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)          # cache de esencialidad y reportes se escriben en el cwd
    # Determinista y rapido: sin consultar eQuilibrator (haya o no haya instalado). Las pruebas que necesitan otro
    # veredicto lo vuelven a parchear.
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (None, "sin_dato"))


def _estados(res):
    return {c["nombre"].split(".")[0]: c["estado"] for c in res["checks"]}


def test_auditoria_completa_sobre_textbook():
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", **RAPIDO)
    e = _estados(res)
    assert len(res["checks"]) == 12   # chequeos 0. a 11.
    assert res["veredicto"] in ("OK", "CON AVISOS")
    assert e["1"] == e["2"] == e["3"] == e["4"] == e["5"] == "OK"
    assert e["9"] == "OK"                                           # reproducibilidad
    c11 = next(c for c in res["checks"] if c["nombre"].startswith("11."))
    assert c11["estado"] in ("OK", "AVISO") and "tasa_exito_aleatorio" in c11["datos"]
    assert "proveniencia" in res and res["proveniencia"]["modelo"]["id"] == "textbook"
    assert isinstance(res["proveniencia"]["termodinamica_disponible"], bool)
    c10 = next(c for c in res["checks"] if c["nombre"].startswith("10."))
    if c10["datos"]:
        assert isinstance(c10["datos"]["termodinamica_disponible"], bool)


def test_modelo_muerto_falla_y_omite_el_resto_sin_caerse(modelo_textbook):
    m = modelo_textbook.copy()
    for ex in m.exchanges:
        if ex.lower_bound < 0:
            ex.lower_bound = 0.0
    m.reactions.ATPM.lower_bound = 0.0
    res = auditoria.auditar("muerto", "EX_succ_e", ambiente="aerobio", modelo=m, **RAPIDO)
    e = _estados(res)
    assert res["veredicto"] == "FALLO" and e["2"] == "FALLO"
    assert all(e[k] == "OMITIDO" for k in ("4", "5", "6", "7", "8", "9", "10"))      # sin resultados sobre un cadaver


def test_producto_inexistente_es_fallo_claro(modelo_textbook):
    res = auditoria.auditar("textbook", "EX_no_existe_e", ambiente="aerobio", modelo=modelo_textbook.copy(), **RAPIDO)
    e = _estados(res)
    assert e["4"] == "FALLO" and res["veredicto"] == "FALLO"
    assert e["7"] == "OMITIDO"


def test_detecta_el_falso_negativo_de_cero_esenciales(modelo_textbook, monkeypatch):
    """Reproduce el sintoma original: una herramienta que reporta 0 genes esenciales."""
    monkeypatch.setattr(me, "genes_esenciales_keio", lambda m, bio: [])
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", modelo=modelo_textbook.copy(), escaneo=False, **RAPIDO)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("5."))
    assert chk["estado"] == "FALLO" and "discrepan" in chk["detalle"]
    assert res["veredicto"] == "FALLO"


def test_detecta_si_la_herramienta_no_protege_contra_un_modelo_muerto(modelo_textbook, monkeypatch):
    def permisiva(modelo, ambiente, **kw):
        return modelo.copy()                                          # nunca valida el crecimiento
    original = me.configurar_ambiente
    llamadas = {"n": 0}

    def intermedia(modelo, ambiente, **kw):
        llamadas["n"] += 1
        return original(modelo, ambiente, **kw) if llamadas["n"] == 1 else permisiva(modelo, ambiente)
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
    assert datos["veredicto"] == res["veredicto"] and len(datos["checks"]) == 12


def test_escribir_reporte_no_sobrescribe_medios_distintos(tmp_path):
    """4 llamadas con medios distintos generan 4 .md distintos; repetir la misma configuracion añade sufijo numerico."""

    def _res(medio, curacion=None):
        return {"fecha": datetime.now().isoformat(timespec="seconds"), "modelo": "textbook", "quimico": "EX_succ_e",
                "ambiente": "aerobio", "veredicto": "OK", "parametros": {}, "linea_base_wt": None,
                "medio": medio, "curacion": curacion,
                "checks": [{"nombre": "1. Carga del modelo", "estado": "OK", "detalle": "ok", "segundos": 0.0,
                            "datos": {}}]}

    directorio = str(tmp_path / "reportes")
    rutas = [auditoria.escribir_reporte(_res(m), directorio=directorio)[0]
             for m in ("glucosa", "glicerol", "acetato", "succinato")]
    nombres = [Path(r).name for r in rutas]
    assert len(set(nombres)) == 4
    assert all(Path(r).exists() for r in rutas)

    # misma configuracion repetida: nunca sobreescribe, añade _1, _2, _3
    rep = [auditoria.escribir_reporte(_res("glucosa"), directorio=directorio)[0] for _ in range(3)]
    nomes_rep = [Path(r).name for r in rep]
    assert len(set(nomes_rep)) == 3
    assert all(Path(r).exists() for r in rep)
    assert "_1.md" in nomes_rep[0] and "_2.md" in nomes_rep[1] and "_3.md" in nomes_rep[2]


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
    assert unicos["datos"]["viables"] == 794 and unicos["datos"]["superan_linea_base"] == 30      # no 794: la mayoria solo iguala al WT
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


# ---------------- comparacion entre medios ----------------
def _res_falso(medio, superan, base=0.0, escaneo=True):
    c6 = {"nombre": "6. Escaneo", "estado": "OK", "detalle": "", "segundos": 0,
          "datos": ({"superan": superan, "superan_linea_base": len(superan), "linea_base_wt": base,
                     "top10": [{"gen": g, "fitness": f} for g, f in sorted(superan.items(), key=lambda kv: -kv[1])[:3]]}
                    if escaneo else {})}
    return {"medio": medio, "veredicto": "OK", "ambiente": "anaerobio", "linea_base_wt": base,
            "parametros": {"semillas": 2, "generaciones": 2, "poblacion": 6}, "checks": [c6]}


def test_genes_robustos_es_la_interseccion_entre_medios():
    r = auditoria.genes_robustos([_res_falso("a", {"g1": 5.0, "g2": 3.0, "g3": 9.0}),
                                  _res_falso("b", {"g2": 4.0, "g3": 8.0}),
                                  _res_falso("c", {"g3": 7.0, "g9": 1.0})])
    assert r == {"g3": {"a": 9.0, "b": 8.0, "c": 7.0}}


def test_genes_robustos_vacio_si_no_hay_interseccion_o_falta_el_escaneo():
    assert auditoria.genes_robustos([_res_falso("a", {"g1": 1.0}), _res_falso("b", {"g2": 1.0})]) == {}
    assert auditoria.genes_robustos([_res_falso("a", {"g1": 1.0}), _res_falso("b", {}, escaneo=False)]) == {}


@pytest.fixture
def medios_de_prueba(monkeypatch):
    import medios
    nuevos = dict(medios.MEDIOS)
    nuevos["textbook"] = {"defecto": "a", "medios": {"a": {"limites": {"EX_glc__D_e": -10.0}},
                                                     "b": {"limites": {"EX_glc__D_e": -5.0}}}}
    monkeypatch.setattr(medios, "MEDIOS", nuevos)


def test_comparar_medios_genera_tabla(medios_de_prueba, tmp_path):
    res = auditoria.comparar_medios("textbook", "EX_succ_e", "aerobio", ["a", "b"], **RAPIDO)
    assert [r["medio"] for r in res] == ["a", "b"] and all(r["veredicto"] != "FALLO" for r in res)
    md, js = auditoria.escribir_comparacion(res, "textbook", "EX_succ_e", directorio=str(tmp_path / "c"))
    texto = Path(md).read_text(encoding="utf-8")
    assert "Resumen por medio" in texto and "| a |" in texto and "| b |" in texto and "TODOS los medios" in texto
    datos = json.loads(Path(js).read_text(encoding="utf-8"))
    assert [f["medio"] for f in datos["resumen"]] == ["a", "b"]
    mu = {f["medio"]: f["mu_wt"] for f in datos["resumen"]}
    assert mu["a"] > mu["b"]                                    # menos glucosa -> crece menos


def test_main_compara_varios_medios(medios_de_prueba, capsys):
    argv = ["-m", "textbook", "-q", "EX_succ_e", "--ambiente", "aerobio", "--medios", "todos", "--semillas", "2",
            "--generaciones", "2", "--poblacion", "6", "--mutaciones", "2", "--sin-escaneo"]
    assert auditoria.main(argv) == 0
    salida = capsys.readouterr().out
    assert "COMPARACION DE MEDIOS" in salida and "Medio 'a'" in salida and "Medio 'b'" in salida and "VEREDICTOS" in salida
    assert next(Path("reportes").glob("comparacion_medios_textbook_EX_succ_e_*.md")).exists()


def test_main_rechaza_medios_inexistentes(medios_de_prueba, capsys):
    assert auditoria.main(["-m", "textbook", "-q", "EX_succ_e", "--medios", "a,no_existe"]) == 2
    assert auditoria.main(["-m", "modelo_sin_medios", "-q", "EX_x", "--medios", "todos"]) == 2
    assert "Definidos en medios.py" in capsys.readouterr().err
