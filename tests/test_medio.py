"""Medio explicito, validacion del WT y deteccion de biomasa.

Cubren el fallo que motivo esta revision: un modelo anaerobio estricto (sin EX_o2_e) y sin
fuentes de nutrientes quedaba con mu = 0 y la herramienta seguia sin avisar.
"""
from pathlib import Path

import cobra
import pytest
from cobra import Metabolite, Model, Reaction

import metabo_engineer as me
import medios

ICN900 = Path("modelos") / "iCN900.xml"


@pytest.fixture
def textbook(modelo_textbook):
    return modelo_textbook.copy()


def _modelo_muerto(textbook):
    """Anaerobio estricto, sin fuentes y sin ATPM forzado: factible pero mu = 0."""
    m = textbook
    m.remove_reactions([m.reactions.EX_o2_e])
    for ex in m.exchanges:
        if ex.lower_bound < 0:
            ex.lower_bound = 0.0
    m.reactions.ATPM.lower_bound = 0.0
    return m


# ---------------- biomasa ----------------
def _mini_modelo(ids_biomasa, objetivo):
    m = Model("mini")
    b = Metabolite("biomass_c", compartment="c")
    a = Metabolite("a_c", compartment="c")
    ex = Reaction("EX_a_e"); ex.add_metabolites({a: -1}); ex.bounds = (-10, 0)
    reacciones = [ex]
    for rid in ids_biomasa:
        r = Reaction(rid)
        if rid.startswith("DM_"):
            r.add_metabolites({b: -1})
        else:
            r.add_metabolites({a: -1, b: 1})
        r.bounds = (0, 1000)
        reacciones.append(r)
    m.add_reactions(reacciones)
    m.objective = objetivo
    return m


def test_biomasa_ignora_reaccion_de_demanda_aunque_vaya_primero():
    m = _mini_modelo(["DM_biomass_c", "BIOMASS__5"], "BIOMASS__5")
    assert me._detectar_gen_biomasa(m) == "BIOMASS__5"


def test_biomasa_prefiere_la_del_objetivo_si_hay_varias():
    m = _mini_modelo(["BIOMASS_a", "BIOMASS_b"], "BIOMASS_b")
    assert me._detectar_gen_biomasa(m) == "BIOMASS_b"


def test_biomasa_solo_demanda_es_error():
    m = _mini_modelo(["DM_biomass_c"], "DM_biomass_c")
    with pytest.raises(ValueError, match="biomasa"):
        me._detectar_gen_biomasa(m)


def test_biomasa_textbook(textbook):
    assert me._detectar_gen_biomasa(textbook) == "Biomass_Ecoli_core"


# ---------------- aplicar_medio ----------------
def test_medio_con_id_inexistente_sugiere_el_correcto(textbook):
    with pytest.raises(ValueError, match="EX_glc__D_e"):
        me.aplicar_medio(textbook, {"EX_glc_D_e": -5.0})


def test_medio_con_cota_positiva_es_error(textbook):
    with pytest.raises(ValueError, match="invalida"):
        me.aplicar_medio(textbook, {"EX_glc__D_e": 5.0})


def test_medio_valido_cambia_la_cota_y_el_crecimiento(textbook):
    base = textbook.slim_optimize()
    m = me.configurar_ambiente(textbook, "aerobio", medio={"EX_glc__D_e": -5.0}, nombre_medio="t")
    assert m.reactions.EX_glc__D_e.lower_bound == -5.0
    assert 0 < m.slim_optimize() < base
    assert textbook.reactions.EX_glc__D_e.lower_bound == -10.0   # el original no se toca


# ---------------- WT no viable: falla fuerte ----------------
def test_modelo_muerto_lanza_error_claro_y_no_abre_nutrientes(textbook):
    m = _modelo_muerto(textbook)
    with pytest.raises(me.ModeloNoViableError, match="medios.py"):
        me.configurar_ambiente(m, "anaerobio")
    assert me.medio_efectivo(m) == {}          # nada se abrio a escondidas


def test_modelo_infactible_menciona_infactibilidad(textbook):
    m = textbook
    m.remove_reactions([m.reactions.EX_o2_e])
    for ex in m.exchanges:
        if ex.lower_bound < 0:
            ex.lower_bound = 0.0               # ATPM sigue forzado -> infactible
    with pytest.raises(RuntimeError, match="INFACTIBLE"):
        me.configurar_ambiente(m, "anaerobio")


def test_modelo_muerto_se_recupera_solo_con_medio_explicito(textbook):
    m = _modelo_muerto(textbook)
    ok = me.configurar_ambiente(m, "anaerobio", medio={"EX_glc__D_e": -10.0, "EX_nh4_e": -10.0, "EX_pi_e": -10.0})
    assert ok.slim_optimize() > 0


# ---------------- oxigeno ----------------
def test_aerobio_sin_ex_o2_falla_en_vez_de_simular_otra_cosa(textbook):
    textbook.remove_reactions([textbook.reactions.EX_o2_e])
    with pytest.raises(ValueError, match="EX_o2_e"):
        me.configurar_ambiente(textbook, "aerobio")


def test_anaerobio_sin_ex_o2_funciona_si_hay_medio(textbook):
    textbook.remove_reactions([textbook.reactions.EX_o2_e])
    assert me.configurar_ambiente(textbook, "anaerobio").slim_optimize() > 0


def test_aerobio_sigue_cerrando_fermentacion(textbook):
    m = me.configurar_ambiente(textbook, "aerobio")
    for rid in ("EX_etoh_e", "EX_lac__D_e", "EX_for_e"):
        assert m.reactions.get_by_id(rid).bounds == (0.0, 0.0)


# ---------------- cargador ----------------
def test_cargador_dice_donde_busco(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(me, "load_model", lambda *_a, **_k: (_ for _ in ()).throw(OSError("sin red")))
    with pytest.raises(ValueError, match=r"modelos/modelo_inexistente\.xml"):
        me.cargar_modelo_universal("modelo_inexistente")


# ---------------- medios.py ----------------
def test_obtener_medio_normaliza_nombre_y_ruta():
    for entrada in ("iCN900", "iCN900.xml", "modelos/iCN900.xml", "lib\\modelos locales\\iCN900.xml"):
        nombre, limites = medios.obtener_medio(entrada)
        assert nombre == "mdm" and limites == {"EX_glc__D_e": -10.0, "EX_nh4_e": -10.0}


def test_obtener_medio_modelo_sin_definicion_usa_el_del_archivo():
    assert medios.obtener_medio("textbook") == (None, None)


def test_obtener_medio_nombre_inexistente_es_error():
    with pytest.raises(ValueError):
        medios.obtener_medio("iCN900", "no_existe")
    with pytest.raises(ValueError):
        medios.obtener_medio("textbook", "algo")


def test_todos_los_medios_definidos_tienen_cotas_validas():
    for mid, entrada in medios.MEDIOS.items():
        assert entrada["defecto"] in entrada["medios"], mid
        for nombre, med in entrada["medios"].items():
            assert med["limites"] and all(lb <= 0 for lb in med["limites"].values()), (mid, nombre)


# ---------------- iCN900 real (se omite si el archivo no esta en modelos/) ----------------
@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
class TestICN900:
    @pytest.fixture(scope="class")
    def icn(self):
        return cobra.io.read_sbml_model(str(ICN900))

    def test_los_ids_de_los_medios_definidos_existen(self, icn):
        ids = {r.id for r in icn.exchanges}
        for nombre in medios.listar_medios("iCN900"):
            _, lim = medios.obtener_medio("iCN900", nombre)
            assert set(lim) <= ids

    def test_biomasa_es_la_reaccion_real(self, icn):
        assert me._detectar_gen_biomasa(icn) == "BIOMASS__5"

    def test_sin_medio_definido_falla_con_mensaje_claro(self, icn):
        with pytest.raises(me.ModeloNoViableError, match="medios.py"):
            me.configurar_ambiente(icn, "anaerobio")

    def test_mdm_crece_y_el_medio_legado_reproduce_la_auditoria_original(self, icn):
        for nombre, esperado in (("mdm", 0.0621), ("glucosa_definido", 0.0812)):
            _, med = medios.obtener_medio("iCN900", nombre)
            m = me.configurar_ambiente(icn, "anaerobio", medio=med, nombre_medio=nombre)
            assert m.slim_optimize() == pytest.approx(esperado, abs=5e-4), nombre

    def test_mdm_los_7_aminoacidos_esenciales_ya_vienen_abiertos_en_el_sbml(self, icn):
        """MDM (Neumann-Schaal 2015) = glucosa + Cys, Met, Pro, Leu, Ile, Val, Trp. El SBML ya los trae; solo faltan glucosa y NH4."""
        for aa in ("cys__L", "met__L", "pro__L", "leu__L", "ile__L", "val__L", "trp__L"):
            assert icn.reactions.get_by_id(f"EX_{aa}_e").lower_bound < 0, aa
        _, mdm = medios.obtener_medio("iCN900", "mdm")
        assert set(mdm) == {"EX_glc__D_e", "EX_nh4_e"}
        assert icn.reactions.EX_glc__D_e.lower_bound == 0.0 and icn.reactions.EX_nh4_e.lower_bound == 0.0

    def test_hay_genes_esenciales_con_el_metodo_correcto(self, icn):
        nombre, med = medios.obtener_medio("iCN900")
        m = me.configurar_ambiente(icn, "anaerobio", medio=med, nombre_medio=nombre)
        esenciales = me.obtener_genes_no_esenciales(m, me._detectar_gen_biomasa(m))
        assert len(m.genes) - len(esenciales) > 50      # decenas de genes esenciales, no 0
