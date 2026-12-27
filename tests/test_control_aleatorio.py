"""Control de busqueda aleatoria (Oportunidad #1): determinismo, presupuesto y auditoria."""
import json
import math
import random
from pathlib import Path

import pytest

import auditoria
import metabo_engineer as me

QUIMICO = "EX_succ_e"
K = 2
PRESUPUESTO = 40


def _preparar(modelo_textbook):
    m = modelo_textbook.copy()
    bio = me._detectar_gen_biomasa(m)
    m.reactions.get_by_id(QUIMICO).bounds = (0, 1000.0)
    return m, bio


def test_es_determinista_con_la_misma_semilla_rng(modelo_textbook):
    m, _bio = _preparar(modelo_textbook)
    r1 = me.busqueda_aleatoria(m, QUIMICO, K, PRESUPUESTO, random.Random(123))
    r2 = me.busqueda_aleatoria(m, QUIMICO, K, PRESUPUESTO, random.Random(123))
    assert r1 == r2
    assert r1["evaluaciones_unicas"] == PRESUPUESTO


def test_respeta_exactamente_el_presupuesto_sin_repetir_disenos(modelo_textbook, monkeypatch):
    m, _bio = _preparar(modelo_textbook)
    llamadas = {"orden": []}
    original = me.evaluar_bacteria

    def espia(modelo_base, genes_apagados, gen_objetivo, gen_biomasa, _cache=None, mu_min=None):
        clave = tuple(sorted(genes_apagados))
        llamadas["orden"].append(clave)
        return original(modelo_base, genes_apagados, gen_objetivo, gen_biomasa, _cache=_cache, mu_min=mu_min)

    monkeypatch.setattr(me, "evaluar_bacteria", espia)
    r = me.busqueda_aleatoria(m, QUIMICO, K, PRESUPUESTO, random.Random(5))
    busqueda = llamadas["orden"][: r["evaluaciones_unicas"]]
    assert len(busqueda) == r["evaluaciones_unicas"] == PRESUPUESTO
    assert len(set(busqueda)) == len(busqueda)          # sin repetir disenos
    assert all(len(clave) == K for clave in busqueda)   # combinaciones de k genes


def test_agota_el_espacio_combinatorio_si_el_presupuesto_lo_excede(modelo_textbook, monkeypatch):
    tres = [g.id for g in modelo_textbook.genes[:3]]
    monkeypatch.setattr(me, "obtener_genes_no_esenciales", lambda modelo, bio: list(tres))
    m, _bio = _preparar(modelo_textbook)
    r = me.busqueda_aleatoria(m, QUIMICO, 2, 100, random.Random(1))
    assert r["evaluaciones_unicas"] == math.comb(3, 2)    # C(3,2) = 3: se agoto el espacio
    assert set(r["genes_busqueda"]) <= set(tres)


def test_devuelve_el_mismo_formato_que_buscar_diseno(modelo_textbook):
    m, bio = _preparar(modelo_textbook)
    r = me.busqueda_aleatoria(m, QUIMICO, K, PRESUPUESTO, random.Random(0))
    esperado = {"genes_busqueda", "genes_minimos", "fitness", "fitness_busqueda",
                "linea_base", "mu_min", "evaluaciones_unicas", "fallos_solver"}
    assert set(r) == esperado
    assert r["evaluaciones_unicas"] == PRESUPUESTO
    assert r["mu_min"] == pytest.approx(me.crecimiento_minimo(modelo_textbook, bio))
    assert r["linea_base"] == me.linea_base_wt(m, QUIMICO, bio)
    assert me.evaluar_bacteria(m, r["genes_minimos"], QUIMICO, bio, _cache={}, mu_min=r["mu_min"]) == r["fitness"]
    assert set(r["genes_minimos"]) <= set(r["genes_busqueda"])


def test_k_cero_o_mayor_que_el_pool_no_crashpea(modelo_textbook, monkeypatch):
    monkeypatch.setattr(me, "obtener_genes_no_esenciales", lambda modelo, bio: ["g_a", "g_b"])
    m, _bio = _preparar(modelo_textbook)
    for k, presupuesto in ((0, 10), (5, 10)):
        r = me.busqueda_aleatoria(m, QUIMICO, k, presupuesto, random.Random(7))
        assert r["evaluaciones_unicas"] == 0
        assert r["genes_busqueda"] == [] and r["genes_minimos"] == []


def test_auditoria_ejecuta_el_control_aleatorio_y_lo_guarda(modelo_textbook, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (None, "sin_dato"))
    res = auditoria.auditar("textbook", QUIMICO, ambiente="aerobio", semillas=2, generaciones=2,
                            poblacion=6, mutaciones=2)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("11."))
    assert chk["estado"] == "OK"
    d = chk["datos"]
    assert d["k"] == 2 and d["presupuesto_evaluaciones"] > 0
    assert 0.0 <= d["tasa_exito_aleatorio"] <= 1.0
    assert "mejor_fitness_aleatorio" in d and "mejor_fitness_ga" in d
    assert len(d["ejecuciones"]) == d["repeticiones"] == 5

    md, js = auditoria.escribir_reporte(res, directorio=str(tmp_path / "salida"))
    texto = Path(md).read_text(encoding="utf-8")
    assert "Control de busqueda aleatoria" in texto
    datos = json.loads(Path(js).read_text(encoding="utf-8"))
    c11 = next(c for c in datos["checks"] if c["nombre"].startswith("11."))
    assert c11["datos"]["tasa_exito_aleatorio"] == d["tasa_exito_aleatorio"]
    assert c11["datos"]["presupuesto_evaluaciones"] == d["presupuesto_evaluaciones"]
