"""Curacion de reacciones y deteccion de mejoras que son artefactos de reversibilidad."""
import shutil
from pathlib import Path

import pytest
from cobra import Metabolite, Model, Reaction

import auditoria
import medios
import metabo_engineer as me

ICN900 = Path("modelos") / "iCN900.xml"


def _toy(fuga_reversible=True):
    """A -> B (biomasa) + P (coproducto obligado). P se exporta (producto) o se drena.

    Con fuga_reversible=True el drenaje es una reaccion REVERSIBLE (Z <=> P) que en el WT corre al reves (P -> Z):
    quitar su gen 'mejora' la produccion solo por eliminar ese sumidero (artefacto). Con False el drenaje es una
    reaccion irreversible normal (P -> Z): quitarlo es un diseno legitimo.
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
    reacciones = [rxn("EX_A", {A: -1}, -10, 0), rxn("R1", {A: -1, B: 1, P: 1}, 0, 1000, "g1"),
                  rxn("BIOMASS_toy", {B: -1}, 0, 1000), rxn("EX_P", {P: -1}, 0, 1000), rxn("DM_Z", {Z: -1}, 0, 1000)]
    if fuga_reversible:
        reacciones.append(rxn("LEAK", {Z: -1, P: 1}, -1000, 1000, "g_leak"))       # Z <=> P ; el WT la corre P -> Z
    else:
        reacciones.append(rxn("COMP", {P: -1, Z: 1}, 0, 1000, "g_comp"))           # P -> Z irreversible
    m.add_reactions(reacciones)
    m.objective = "BIOMASS_toy"
    return m


# ---------------- aplicar_curacion ----------------
def test_curacion_fija_las_cotas(modelo_textbook):
    m = modelo_textbook.copy()
    me.aplicar_curacion(m, {"PGI": (0.0, 1000.0)})
    assert m.reactions.PGI.bounds == (0.0, 1000.0)


def test_curacion_con_reaccion_inexistente_sugiere(modelo_textbook):
    with pytest.raises(ValueError, match="quisiste decir PGK"):
        me.aplicar_curacion(modelo_textbook.copy(), {"PGKK": (0.0, 1000.0)})


def test_curacion_con_cotas_invertidas_es_error(modelo_textbook):
    with pytest.raises(ValueError, match="invalidas"):
        me.aplicar_curacion(modelo_textbook.copy(), {"PGI": (10.0, 0.0)})


def test_configurar_ambiente_aplica_la_curacion_y_no_toca_el_original(modelo_textbook):
    m = me.configurar_ambiente(modelo_textbook, "aerobio", curacion={"PGI": (0.0, 1000.0)}, nombre_curacion="t")
    assert m.reactions.PGI.bounds == (0.0, 1000.0)
    assert modelo_textbook.reactions.PGI.bounds == (-1000.0, 1000.0)


def test_la_proveniencia_registra_la_curacion(modelo_textbook):
    m = me.configurar_ambiente(modelo_textbook, "aerobio", curacion={"PGI": (0.0, 1000.0)}, nombre_curacion="t")
    bio = me._detectar_gen_biomasa(m)
    p = me.construir_proveniencia("textbook", m, "aerobio", None, bio, 1, nombre_curacion="t", curacion={"PGI": (0.0, 1000.0)})
    assert p["curacion"] == {"nombre": "t", "reacciones": {"PGI": [0.0, 1000.0]}}
    assert me.construir_proveniencia("textbook", m, "aerobio", None, bio, 1)["curacion"] is None


def test_obtener_curacion():
    assert medios.obtener_curacion("iCN900", None) == (None, None)               # nunca se aplica sola
    assert medios.obtener_curacion("iCN900", "amid_irreversible") == ("amid_irreversible", {"AMID_1": (0.0, 1000.0)})
    assert medios.listar_curaciones("iCN900") == ["amid_irreversible"]
    with pytest.raises(ValueError):
        medios.obtener_curacion("iCN900", "no_existe")
    with pytest.raises(ValueError):
        medios.obtener_curacion("textbook", "algo")


# ---------------- analisis_reversibilidad ----------------
def test_detecta_el_artefacto_de_un_sumidero_reversible():
    m = _toy(fuga_reversible=True)
    bio = "BIOMASS_toy"
    assert me.linea_base_wt(m, "EX_P", bio) == 0.0                              # el WT drena todo el coproducto
    r = me.analisis_reversibilidad(m, "EX_P", bio, ["g_leak"])
    assert r["fitness"] == pytest.approx(10.0) and r["mejora"] == pytest.approx(10.0)
    assert r["dependiente"] is True
    rx = r["reacciones"][0]
    assert rx["reaccion"] == "LEAK" and rx["flujo_wt"] < 0                      # corre al reves en el WT
    assert rx["linea_base_si_irreversible"] == pytest.approx(10.0) and rx["persistencia"] == pytest.approx(0.0)


def test_un_diseno_legitimo_no_se_marca():
    m = _toy(fuga_reversible=False)
    r = me.analisis_reversibilidad(m, "EX_P", "BIOMASS_toy", ["g_comp"])
    assert r["mejora"] == pytest.approx(10.0)
    assert r["reacciones"] == [] and r["dependiente"] is False                  # la reaccion eliminada no es reversible


def test_analisis_no_modifica_el_modelo():
    m = _toy()
    antes = ({r.id: r.bounds for r in m.reactions}, m.objective_direction)
    me.analisis_reversibilidad(m, "EX_P", "BIOMASS_toy", ["g_leak"])
    assert ({r.id: r.bounds for r in m.reactions}, m.objective_direction) == antes


def test_diseno_sin_mejora_no_se_analiza():
    m = _toy()
    r = me.analisis_reversibilidad(m, "EX_P", "BIOMASS_toy", ["g1"])             # g1 es esencial: no es un diseno viable
    assert r["dependiente"] is False and r["reacciones"] == []


def test_la_curacion_cambia_la_linea_base_y_elimina_el_falso_exito():
    m = _toy()
    cur = me.configurar_ambiente(m, "anaerobio", curacion={"LEAK": (0.0, 1000.0)}, nombre_curacion="irrev")
    assert me.linea_base_wt(cur, "EX_P", "BIOMASS_toy") == pytest.approx(10.0)  # el WT ya no puede drenar
    fit = me.evaluar_bacteria(cur, ["g_leak"], "EX_P", "BIOMASS_toy", mu_min=0.1)
    assert fit == pytest.approx(10.0)                                           # = linea base: ya no cuenta como mejora


# ---------------- veredictos del chequeo 10 ----------------
def _auditar_toy(monkeypatch, veredicto, dg):
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (dg, veredicto))
    res = auditoria.auditar("toy", "EX_P", ambiente="anaerobio", modelo=_toy(), semillas=2, generaciones=2, poblacion=4,
                            mutaciones=1)
    return next(c for c in res["checks"] if c["nombre"].startswith("10."))


def test_no_interpretable_es_revision_manual_y_no_artefacto(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    chk = _auditar_toy(monkeypatch, "no_interpretable", 44.3)
    assert chk["estado"] == "AVISO"
    assert chk["datos"]["disenos_marcados"] == 0 and chk["datos"]["disenos_revision_manual"] == 1
    assert "REVISION MANUAL" in chk["detalle"] and "posible artefacto" not in chk["detalle"]
    assert "no se confirma ni se descarta" in chk["detalle"]


def test_sin_dato_es_no_verificado_y_no_artefacto(monkeypatch, tmp_path):
    """Sin DG' no se afirma ni se descarta un artefacto: AVISO con 'no verificado' (nunca marcado ni limpio)."""
    monkeypatch.chdir(tmp_path)
    chk = _auditar_toy(monkeypatch, "sin_dato", None)
    assert chk["estado"] == "AVISO"
    assert chk["datos"]["disenos_marcados"] == 0 and chk["datos"]["disenos_revision_manual"] == 0
    assert chk["datos"]["disenos_no_verificados"] == 1
    assert "NO SE PUDO VERIFICAR" in chk["detalle"]


def test_desfavorable_y_marginal_son_artefacto_probable(monkeypatch, tmp_path):
    for veredicto in ("desfavorable", "marginal"):
        monkeypatch.chdir(tmp_path)
        chk = _auditar_toy(monkeypatch, veredicto, -35.2)
        assert chk["datos"]["disenos_marcados"] == 1 and "posible artefacto" in chk["detalle"], veredicto


def test_favorable_es_legitimo(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    chk = _auditar_toy(monkeypatch, "favorable", -20.0)
    assert chk["estado"] == "OK" and "legitimo" in chk["detalle"] and chk["datos"]["disenos_revision_manual"] == 0


def test_la_curacion_de_amid_1_cita_el_dg_verificado():
    texto = Path(medios.__file__).read_text(encoding="utf-8")
    assert "-35.2 kJ/mol" in texto and "PENDIENTE: verificar" not in texto


# ---------------- iCN900 real ----------------
def _copiar_modelo():
    Path("modelos").mkdir(exist_ok=True)
    shutil.copy(Path(__file__).resolve().parent.parent / ICN900, "modelos/iCN900.xml")


@pytest.fixture
def _en_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_icn900_la_auditoria_marca_la_acetamidasa_y_no_la_atp_sintasa(_en_tmp, monkeypatch):
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (None, "desfavorable"))   # determinista (sin eQuilibrator)
    _copiar_modelo()
    res = auditoria.auditar("iCN900", "EX_ac_e", ambiente="anaerobio", semillas=2, generaciones=2, poblacion=6, mutaciones=2)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("10."))
    assert chk["estado"] == "AVISO"
    marcados = {tuple(a["genes"]) for a in chk["datos"]["analisis"] if a["artefacto_probable"]}
    assert ("CD630_27370",) in marcados and ("CD630_11750",) in marcados
    assert ("CD630_29540",) not in marcados                                     # la ATP sintasa no depende de la reversibilidad
    amid = next(a for a in chk["datos"]["analisis"] if a["genes"] == ["CD630_27370"])
    assert amid["reacciones"][0]["reaccion"] == "AMID_1" and amid["reacciones"][0]["linea_base_si_irreversible"] == pytest.approx(7.0136, abs=1e-3)


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_icn900_con_curacion_27370_deja_de_ser_una_mejora(_en_tmp, monkeypatch):
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (None, "sin_dato"))
    _copiar_modelo()
    res = auditoria.auditar("iCN900", "EX_ac_e", ambiente="anaerobio", nombre_curacion="amid_irreversible",
                            semillas=2, generaciones=2, poblacion=6, mutaciones=2)
    assert res["linea_base_wt"] == pytest.approx(7.0136, abs=1e-3)
    unicos = next(c for c in res["checks"] if c["nombre"].startswith("6."))
    assert "CD630_27370" not in unicos["datos"]["superan"]
    assert unicos["datos"]["top10"][0]["gen"] == "CD630_29540" and unicos["datos"]["top10"][0]["fitness"] == pytest.approx(24.7, abs=0.1)
    assert res["proveniencia"]["curacion"]["nombre"] == "amid_irreversible"


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_icn900_un_sentido_termodinamicamente_favorable_no_es_artefacto(_en_tmp, monkeypatch):
    """Si el DG' dice que el sentido en que corre el WT es favorable (p. ej. acetato quinasa produciendo acetato), no se avisa."""
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (-20.0, "favorable"))
    _copiar_modelo()
    res = auditoria.auditar("iCN900", "EX_ac_e", ambiente="anaerobio", semillas=2, generaciones=2, poblacion=6, mutaciones=2)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("10."))
    assert chk["estado"] == "OK" and "legitimo" in chk["detalle"]
    assert chk["datos"]["disenos_marcados"] == 0 and chk["datos"]["disenos_dependientes"] >= 2


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_icn900_un_sentido_desfavorable_si_avisa(_en_tmp, monkeypatch):
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (-80.0, "desfavorable"))
    _copiar_modelo()
    res = auditoria.auditar("iCN900", "EX_ac_e", ambiente="anaerobio", semillas=2, generaciones=2, poblacion=6, mutaciones=2)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("10."))
    assert chk["estado"] == "AVISO" and "posible artefacto" in chk["detalle"] and "desfavorable" in chk["detalle"]
