"""Oportunidad #11 (medios y curaciones en YAML editable) y Oportunidad #9 (comparacion con metodo exacto).

Pruebas sobre el modelo textbook (bundle de COBRApy: sin internet ni archivos externos).
"""
import json
import random
from pathlib import Path

import pytest

import auditoria
import metabo_engineer as me
import medios

RAPIDO = dict(semillas=2, generaciones=2, poblacion=6, mutaciones=2)

YAML_VALIDO = """\
version: 1
medios:
  - nombre: medio_test
    descripcion: "Glucosa limitada para pruebas unitarias."
    referencia: "Prueba unitaria (tests/test_yaml_y_exacto.py)"
    limites:
      EX_glc__D_e: -5.0
curaciones:
  - nombre: curacion_test
    descripcion: "Succion solo en sentido de exportacion."
    referencia: "Prueba unitaria (tests/test_yaml_y_exacto.py)"
    reacciones:
      EX_succ_e: [0.0, 1000.0]
"""

YAML_COTA_POSITIVA = """\
version: 1
medios:
  - nombre: medio_malo
    descripcion: "d"
    referencia: "r"
    limites:
      EX_glc__D_e: 5.0
"""

YAML_REACCION_INEXISTENTE = """\
version: 1
curaciones:
  - nombre: cur_mala
    descripcion: "d"
    referencia: "r"
    reacciones:
      RXN_NO_EXISTE: [0.0, 1000.0]
"""

YAML_SIN_REFERENCIA = """\
version: 1
medios:
  - nombre: medio_malo2
    descripcion: "d"
    limites:
      EX_glc__D_e: -5.0
"""


def _escribir(tmp_path, nombre, texto):
    p = tmp_path / nombre
    p.write_text(texto, encoding="utf-8")
    return str(p)


# ---------------- Oportunidad #11: YAML ----------------

def test_cargar_configuracion_yaml_medio_y_curacion_validos(tmp_path, modelo_textbook):
    ruta = _escribir(tmp_path, "medios_validos.yaml", YAML_VALIDO)
    cfg = medios.cargar_configuracion_yaml(ruta, modelo_textbook)
    assert cfg["archivo"] == ruta
    assert set(cfg["medios"]) == {"medio_test"}
    assert set(cfg["curaciones"]) == {"curacion_test"}
    medio = cfg["medios"]["medio_test"]
    assert medio["limites"] == {"EX_glc__D_e": -5.0}
    assert medio["descripcion"] and medio["referencia"]
    curacion = cfg["curaciones"]["curacion_test"]
    assert curacion["reacciones"] == {"EX_succ_e": (0.0, 1000.0)}
    assert curacion["descripcion"] and curacion["referencia"]


def test_cargar_configuracion_yaml_sin_modelo_valida_sin_existencias(tmp_path):
    """Sin modelo se valida el esquema; la existencia de IDs se comprueba al aplicarlos."""
    ruta = _escribir(tmp_path, "medios_sin_modelo.yaml", YAML_VALIDO)
    cfg = medios.cargar_configuracion_yaml(ruta)
    assert cfg["medios"]["medio_test"]["limites"] == {"EX_glc__D_e": -5.0}


def test_cargar_configuracion_yaml_rechaza_cota_positiva(tmp_path):
    ruta = _escribir(tmp_path, "cota_positiva.yaml", YAML_COTA_POSITIVA)
    with pytest.raises(ValueError, match="invalida"):
        medios.cargar_configuracion_yaml(ruta)


def test_cargar_configuracion_yaml_rechaza_reaccion_inexistente(tmp_path, modelo_textbook):
    ruta = _escribir(tmp_path, "reaccion_inexistente.yaml", YAML_REACCION_INEXISTENTE)
    with pytest.raises(ValueError, match="RXN_NO_EXISTE"):
        medios.cargar_configuracion_yaml(ruta, modelo_textbook)


def test_cargar_configuracion_yaml_rechaza_sin_referencia_bibliografica(tmp_path):
    ruta = _escribir(tmp_path, "sin_referencia.yaml", YAML_SIN_REFERENCIA)
    with pytest.raises(ValueError, match="referencia"):
        medios.cargar_configuracion_yaml(ruta)


def test_config_medios_se_aplica_en_configurar_ambiente(tmp_path, monkeypatch, modelo_textbook):
    ruta = _escribir(tmp_path, "medios_cli.yaml", YAML_VALIDO)
    cfg = medios.cargar_configuracion_yaml(ruta, modelo_textbook)
    medio = cfg["medios"]["medio_test"]["limites"]
    curacion = cfg["curaciones"]["curacion_test"]["reacciones"]
    m = me.configurar_ambiente(modelo_textbook, "aerobio", medio=medio, nombre_medio="medio_test (yaml)",
                               curacion=curacion, nombre_curacion="curacion_test (yaml)")
    assert m.reactions.EX_glc__D_e.lower_bound == -5.0
    assert m.reactions.get_by_id("EX_succ_e").bounds == (0.0, 1000.0)


# ---------------- Oportunidad #9: comparacion con metodo exacto ----------------

def test_comparar_con_metodo_exacto_textbook_k2(modelo_textbook):
    """En textbook, k=2: el metodo exacto encuentra el optimo y la brecha vs el GA es >= 0."""
    m = me.configurar_ambiente(modelo_textbook, "aerobio")
    gen_biomasa = me._detectar_gen_biomasa(m)
    mu_min = me.crecimiento_minimo(m, gen_biomasa)

    rng = random.Random(7)
    res_ga = me.buscar_diseno(m, "EX_succ_e", k=2, generaciones=6, poblacion=12, rng=rng)
    genes_ga = res_ga["genes_minimos"]
    fitness_ga = me.evaluar_bacteria(m, genes_ga, "EX_succ_e", gen_biomasa, mu_min=mu_min)

    cmp_res = me.comparar_con_metodo_exacto(m, "EX_succ_e", genes_ga, k=2,
                                            mu_min=mu_min, gen_biomasa=gen_biomasa)
    assert set(cmp_res) == {"metodo_exacto", "genes_exactos", "fitness_exacto", "fitness_ga",
                            "brecha_optimalidad", "motivo_fallback"}
    assert cmp_res["metodo_exacto"] == "optknock_exacto"   # straindesign no instalado en este entorno
    assert cmp_res["motivo_fallback"] is not None          # motivo del fallback, no solo un log
    assert len(cmp_res["genes_exactos"]) == 2
    assert cmp_res["fitness_ga"] == pytest.approx(fitness_ga, abs=1e-6)
    assert cmp_res["fitness_exacto"] >= cmp_res["fitness_ga"] - 1e-6
    assert cmp_res["brecha_optimalidad"] >= -1e-6


def test_leer_helper_lectura_segura_en_dict_y_objeto_no_dict():
    """_leer lee claves de dicts y de objetos sin evaluar d.get sobre no-dicts.

    Antes de la correccion, `getattr(d, "genes", d.get("genes", []))` evaluaba
    `d.get` siempre y lanzaba AttributeError con objetos que no son dict.
    """

    class Diseno:
        """Doble de diseno de straindesign (no es dict)."""

        def __init__(self):
            self.genes = ["g_a", "g_b"]
            self.fitness = 7.5

    assert me._leer({"genes": ["g1"], "fitness": 1.0}, "genes", []) == ["g1"]
    assert me._leer({"genes": ["g1"]}, "fitness", -1e6) == -1e6
    diseno = Diseno()
    assert me._leer(diseno, "genes", []) == ["g_a", "g_b"]
    assert me._leer(diseno, "fitness", -1e6) == 7.5
    assert me._leer(diseno, "no_existe", ["por_defecto"]) == ["por_defecto"]
    assert me._leer(42, "genes", []) == []
    assert me._leer(None, "genes", []) == []


def test_auditaria_incluye_comparacion_exacto(modelo_textbook):
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio",
                            comparar_exacto=True, **RAPIDO)
    nombres = [c["nombre"] for c in res["checks"]]
    assert any(n.startswith("14.") for n in nombres), nombres
    chk14 = next(c for c in res["checks"] if c["nombre"].startswith("14."))
    assert chk14["estado"] in ("OK", "AVISO")
    datos = chk14["datos"]
    assert datos["fitness_exacto"] >= datos["fitness_ga"] - 1e-6
    assert datos["brecha_optimalidad"] >= -1e-6
    assert len(datos["genes_exactos"]) == 2
    assert "comparacion_exacto" in res
    assert res["comparacion_exacto"]["metodo_exacto"] == "optknock_exacto"


def test_reporte_auditoria_con_comparacion_exacto(tmp_path, modelo_textbook):
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio",
                            comparar_exacto=True, escaneo=False, **RAPIDO)
    md, js = auditoria.escribir_reporte(res, directorio=str(tmp_path / "salida"))
    texto = Path(md).read_text(encoding="utf-8")
    assert "Comparacion con metodo exacto" in texto
    assert "Brecha de optimalidad" in texto
    datos = json.loads(Path(js).read_text(encoding="utf-8"))
    assert datos["comparacion_exacto"]["brecha_optimalidad"] >= -1e-6
