"""Pruebas de fallos visibles del detector de artefactos de reversibilidad.

Verifica que una excepcion en la verificacion termodinamica no se silencie como
artefacto_probable=False: en modo estricto se relanza, y sin estricto se devuelve
None con verificacion "error" y la lista de fallos registrada.
"""
import inspect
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


def test_caso_normal_devuelve_booleano_con_verificacion_ok():
    """(c) El caso normal devuelve True o False con verificacion "ok"."""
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
