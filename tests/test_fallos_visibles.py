"""Pruebas de fallos visibles del detector de artefactos de reversibilidad.

Verifica que una excepcion en la verificacion termodinamica no se silencie como
artefacto_probable=False: en modo estricto se relanza, y sin estricto se devuelve
None con verificacion "error" y la lista de fallos registrada.
"""
import inspect
import sys
import types
from pathlib import Path

import pytest
from cobra import Metabolite, Model, Reaction

import metabo_engineer as me
import verificacion_termodinamica as vt


def _toy():
    """A -> B (biomasa) + P (coproducto). P se drena via LEACK reversible (Z <=> P) del gen g_leak.

    Apagar g_leak quita el sumidero reversible y la mejora desaparece si se prohíbe el
    sentido inverso: es el escenario de artefacto de reversibilidad.
    """
    m = Model("toy")
    A, B = Metabolite("A_e", compartment="e"), Metabolite("B_c", compartment="c")
    P, Z = Metabolite("P_c", compartment="c"), Metabolite("Z_c", compartment="c")

    def rxn(rid, mets, lb, ub, gpr=""):
        r = Reaction(rid)
        r.add_metabolites(mets)
        r.bounds = (lb, ub)
        if gpr:
            r.gene_reaction_rule = gpr
        return r

    reacciones = [
        rxn("EX_A", {A: -1}, -10, 0),
        rxn("R1", {A: -1, B: 1, P: 1}, 0, 1000, "g1"),
        rxn("BIOMASS_toy", {B: -1}, 0, 1000),
        rxn("EX_P", {P: -1}, 0, 1000),
        rxn("DM_Z", {Z: -1}, 0, 1000),
        rxn("LEAK", {Z: -1, P: 1}, -1000, 1000, "g_leak"),
    ]
    m.add_reactions(reacciones)
    m.objective = "BIOMASS_toy"
    return m


def test_estricto_true_lanza_excepcion_si_el_calculo_falla(monkeypatch):
    """(a) Con un monkeypatch que haga fallar el calculo, estricto=True lanza la excepcion."""
    m = _toy()
    bio = "BIOMASS_toy"

    def boom(cfg, reaccion_id, flujo, cache):
        raise RuntimeError("fallo forzado de verificacion termodinamica")

    monkeypatch.setattr(vt, "_verificar_direccion", boom)
    with pytest.raises(RuntimeError, match="fallo forzado de verificacion termodinamica"):
        me.analisis_reversibilidad(m, "EX_P", bio, ["g_leak"], estricto=True)


def test_estricto_false_devuelve_none_error_y_fallos(monkeypatch):
    """(b) estricto=False devuelve None, verificacion "error" y fallos no vacio."""
    m = _toy()
    bio = "BIOMASS_toy"

    def boom(cfg, reaccion_id, flujo, cache):
        raise RuntimeError("fallo forzado de verificacion termodinamica")

    monkeypatch.setattr(vt, "_verificar_direccion", boom)
    res = me.analisis_reversibilidad(m, "EX_P", bio, ["g_leak"], estricto=False)
    assert res["artefacto_probable"] is None
    assert res["verificacion"] == "error"
    assert res["motivo"] == "fallo forzado de verificacion termodinamica"
    assert res["fallos"]  # no vacio
    assert res["fallos"][0]["lugar"].startswith("_verificar_direccion(")
    assert res["fallos"][0]["mensaje"] == "fallo forzado de verificacion termodinamica"


def test_caso_normal_devuelve_booleano_con_verificacion_ok(monkeypatch):
    """(c) Con DG' disponible devuelve True o False con verificacion "ok" (DG' simulado: el toy no existe en eQuilibrator)."""
    monkeypatch.setitem(sys.modules, "modulo_termodinamica_v2", _fake_termo(dg=+50.0))
    m = _toy()
    bio = "BIOMASS_toy"
    res = me.analisis_reversibilidad(m, "EX_P", bio, ["g_leak"])
    assert res["artefacto_probable"] in (True, False)
    assert res["verificacion"] == "ok"
    assert res["fallos"] == []
    assert res["motivo"] is None


def test_metabo_engineer_no_importa_auditoria():
    """(d) metabo_engineer no importa auditoria."""
    src = Path(me.__file__).read_text(encoding="utf-8")
    assert "import auditoria" not in src
    assert "from auditoria" not in src
    assert inspect.getmodule(me.analisis_reversibilidad).__name__ == "verificacion_termodinamica"


# --- Camino REAL del fallo: sin monkeypatch de _verificar_direccion --------------------------------------------------


def _fake_termo(dg=None, motivo="compuesto no encontrado", crear_cc_falla=False):
    def crear_cc():
        if crear_cc_falla:
            raise RuntimeError("no se pudo crear el calculador")
        return object()

    def dg_prima_reaccion(cfg, rid, cc):
        return dg, (None if dg is not None else motivo)

    def clasificar(dg_, flujo, multi):
        if dg_ is None:
            return "sin_dato"
        return "favorable" if (dg_ if flujo >= 0 else -dg_) < 0 else "desfavorable"

    return types.SimpleNamespace(crear_cc=crear_cc, dg_prima_reaccion=dg_prima_reaccion,
                                 es_multicompartimento=lambda r: False, clasificar_direccion=clasificar)


def _analizar(estricto):
    return me.analisis_reversibilidad(_toy(), "EX_P", "BIOMASS_toy", ["g_leak"], estricto=estricto)


def test_sin_modulo_termodinamico_no_se_lee_como_artefacto_ni_como_limpio(monkeypatch):
    """Sin eQuilibrator (import real falla): None / no_calculada / fallos registrados. Nunca True ni False."""
    monkeypatch.setitem(sys.modules, "modulo_termodinamica_v2", None)   # el import lanza ImportError
    res = _analizar(estricto=False)
    assert res["dependiente"] is True
    assert res["artefacto_probable"] is None
    assert res["verificacion"] == "no_calculada"
    assert res["fallos"] and res["fallos"][0]["tipo"] == "no_disponible"
    assert "no disponible" in res["motivo"]


def test_sin_modulo_termodinamico_en_modo_estricto_lanza(monkeypatch):
    monkeypatch.setitem(sys.modules, "modulo_termodinamica_v2", None)
    with pytest.raises(vt.TermodinamicaNoDisponible):
        _analizar(estricto=True)


def test_estricto_por_variable_de_entorno(monkeypatch):
    monkeypatch.setitem(sys.modules, "modulo_termodinamica_v2", None)
    monkeypatch.setenv("METABO_ESTRICTO", "1")
    with pytest.raises(vt.TermodinamicaNoDisponible):
        me.analisis_reversibilidad(_toy(), "EX_P", "BIOMASS_toy", ["g_leak"])


def test_error_inesperado_del_calculador_se_registra_y_en_estricto_lanza(monkeypatch):
    monkeypatch.setitem(sys.modules, "modulo_termodinamica_v2", _fake_termo(crear_cc_falla=True))
    res = _analizar(estricto=False)
    assert res["artefacto_probable"] is None and res["fallos"][0]["tipo"] == "error"
    with pytest.raises(RuntimeError, match="calculador"):
        _analizar(estricto=True)


def test_dato_faltante_de_una_reaccion_es_no_verificado_y_no_lanza_ni_en_estricto(monkeypatch):
    monkeypatch.setitem(sys.modules, "modulo_termodinamica_v2", _fake_termo(dg=None))
    for estricto in (False, True):
        res = _analizar(estricto=estricto)
        assert res["artefacto_probable"] is None
        assert res["verificacion"] == "no_calculada"
        assert res["fallos"][0]["tipo"] == "dato_faltante"


def test_con_dg_desfavorable_es_artefacto_y_con_dg_favorable_no(monkeypatch):
    resultados = []
    for dg in (+50.0, -50.0):   # el signo del flujo del toy decide cual es desfavorable; los dos deben diferir
        monkeypatch.setitem(sys.modules, "modulo_termodinamica_v2", _fake_termo(dg=dg))
        res = _analizar(estricto=True)
        assert res["verificacion"] == "ok" and res["fallos"] == []
        resultados.append(res["artefacto_probable"])
    assert sorted(resultados) == [False, True]


@pytest.mark.parametrize("veredictos,esperado", [
    ([], (False, "ok")),
    (["favorable"], (False, "ok")),
    (["no_interpretable"], (False, "ok")),
    (["desfavorable"], (True, "ok")),
    (["marginal"], (True, "ok")),
    (["sin_dato"], (None, "no_calculada")),
    (["favorable", "sin_dato"], (None, "no_calculada")),
    (["desfavorable", "sin_dato"], (True, "parcial")),
])
def test_clasificar_artefacto(veredictos, esperado):
    assert vt.clasificar_artefacto(veredictos) == esperado
