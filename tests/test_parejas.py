"""Escaneo exhaustivo de parejas (chequeo 11): verdad de referencia para validar la busqueda estocastica."""
import json
import shutil
from pathlib import Path

import pytest
from cobra import Metabolite, Model, Reaction

import auditoria

ICN900 = Path("modelos") / "iCN900.xml"


def _toy_sinergia():
    """A -> B (biomasa) + P. P se exporta (producto) o se drena por DOS vias independientes con capacidad limitada:
    DRAIN1 (hasta 6) y DRAIN2 (hasta 4). Linea base 0. Quitar DRAIN1 -> 6; quitar DRAIN2 -> 4; quitar AMBAS -> 10."""
    m = Model("toy2")
    A, B, P = Metabolite("A_e", compartment="e"), Metabolite("B_c", compartment="c"), Metabolite("P_c", compartment="c")
    Z1, Z2 = Metabolite("Z1_c", compartment="c"), Metabolite("Z2_c", compartment="c")

    def rxn(rid, mets, lb, ub, gpr=""):
        r = Reaction(rid)
        r.add_metabolites(mets)
        r.bounds = (lb, ub)
        if gpr:
            r.gene_reaction_rule = gpr
        return r
    m.add_reactions([rxn("EX_A", {A: -1}, -10, 0), rxn("R1", {A: -1, B: 1, P: 1}, 0, 1000, "g1"),
                     rxn("BIOMASS_toy", {B: -1}, 0, 1000), rxn("EX_P", {P: -1}, 0, 1000),
                     rxn("DRAIN1", {P: -1, Z1: 1}, 0, 6, "gD1"), rxn("DRAIN2", {P: -1, Z2: 1}, 0, 4, "gD2"),
                     rxn("DM_Z1", {Z1: -1}, 0, 1000), rxn("DM_Z2", {Z2: -1}, 0, 1000)])
    m.objective = "BIOMASS_toy"
    return m


@pytest.fixture(autouse=True)
def _aislado(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (None, "sin_dato"))


def _auditar(**kw):
    base = dict(ambiente="anaerobio", modelo=_toy_sinergia(), semillas=2, generaciones=3, poblacion=6, mutaciones=2)
    base.update(kw)
    return auditoria.auditar("toy2", "EX_P", **base)


def _chk(res, prefijo):
    return next((c for c in res["checks"] if c["nombre"].startswith(prefijo)), None)


def test_los_valores_de_referencia_del_modelo_de_juguete():
    res = _auditar(parejas=True)
    assert res["linea_base_wt"] == 0.0
    unicos = _chk(res, "6.")["datos"]["superan"]
    assert unicos == {"gD1": pytest.approx(6.0), "gD2": pytest.approx(4.0)}


def test_la_pareja_exhaustiva_encuentra_el_optimo():
    c = _chk(_auditar(parejas=True), "11.")
    d = c["datos"]
    assert d["gen_base"] == "gD1" and d["fitness_base"] == pytest.approx(6.0)
    assert d["mejor_pareja"]["genes"] == ["gD1", "gD2"] and d["mejor_pareja"]["fitness"] == pytest.approx(10.0)
    assert d["evaluadas"] == 1 and d["mejoran"] == 1
    assert d["top10"][0]["gen"] == "gD2" and "optimo entre las parejas que incluyen gD1" in c["detalle"]


def test_avisa_si_la_busqueda_no_alcanza_la_mejor_pareja():
    res = _auditar(parejas=True, mutaciones=1)                    # k = 1: la busqueda no puede formar la pareja
    c = _chk(res, "11.")
    assert c["estado"] == "AVISO" and "NO alcanzo esa pareja" in c["detalle"]
    assert c["datos"]["mejor_busqueda"] == pytest.approx(6.0)


def test_ok_si_la_busqueda_si_alcanza_la_pareja():
    c = _chk(_auditar(parejas=True, mutaciones=2, semillas=3, generaciones=4, poblacion=8), "11.")
    assert c["estado"] == "OK" and c["datos"]["mejor_busqueda"] == pytest.approx(10.0)


def test_no_se_ejecuta_si_no_se_pide():
    res = _auditar()
    assert _chk(res, "11.") is None and res["parametros"]["parejas"] is False


def test_se_omite_sin_escaneo():
    c = _chk(_auditar(parejas=True, escaneo=False), "11.")
    assert c["estado"] == "OMITIDO" and "chequeo 6" in c["detalle"]


def test_el_reporte_incluye_la_tabla_de_parejas(tmp_path):
    res = _auditar(parejas=True)
    md, js = auditoria.escribir_reporte(res, directorio=str(tmp_path / "r"))
    texto = Path(md).read_text(encoding="utf-8")
    assert "Parejas exhaustivas con gD1" in texto and "| gD2 | 10.0000 |" in texto
    assert json.loads(Path(js).read_text(encoding="utf-8"))["parametros"]["parejas"] is True


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_icn900_la_mejor_pareja_con_la_atpasa_supera_al_mejor_ko_unico():
    Path("modelos").mkdir(exist_ok=True)
    shutil.copy(Path(__file__).resolve().parent.parent / ICN900, "modelos/iCN900.xml")
    res = auditoria.auditar("iCN900", "EX_ac_e", ambiente="anaerobio", nombre_medio="glucosa_definido", semillas=2,
                            generaciones=2, poblacion=6, mutaciones=2, parejas=True)
    d = _chk(res, "11.")["datos"]
    assert d["gen_base"].startswith("CD630_295") or d["gen_base"] == "CD630_34670"          # una subunidad de la ATP sintasa
    assert d["fitness_base"] == pytest.approx(13.3209, abs=1e-3)
    assert d["mejor_pareja"]["fitness"] == pytest.approx(29.9761, abs=1e-3)
    assert d["top10"][0]["gen"] == "CD630_27370"
