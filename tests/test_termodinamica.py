"""Tests de construir_reaccion: sin sustratos inventados y con IDs BiGG sin compartimento."""

import pytest
from cobra import Metabolite, Model, Reaction

pytest.importorskip("equilibrator_api")  # modulo_termodinamica_v2 la importa al cargarse

from modulo_termodinamica_v2 import _id_bigg_sin_compartimento, construir_reaccion


@pytest.mark.parametrize("met_id, esperado", [
    ("atp_c", "atp"), ("h2o_e", "h2o"), ("pe160_p", "pe160"), ("4fe4s_c", "4fe4s"),
    ("glc__D_e", "glc__D"), ("nadhx__R_c", "nadhx__R"), ("cur", "cur"),
])
def test_id_bigg_sin_compartimento(met_id, esperado):
    assert _id_bigg_sin_compartimento(met_id) == esperado


def _modelo_con_metabolitos_sin_kegg():
    m = Model("mini")
    a = Metabolite("foo_c", compartment="c")
    b = Metabolite("bar_c", compartment="c")
    r = Reaction("R1")
    m.add_reactions([r])
    r.add_metabolites({a: -1, b: 1})
    return m, r


def test_metabolito_sin_kegg_usa_namespace_bigg_metabolite_sin_sufijo():
    m, r = _modelo_con_metabolitos_sin_kegg()
    formula = construir_reaccion(m, r)
    assert formula == "bigg.metabolite:foo = bigg.metabolite:bar"
    assert "bigg:" not in formula and "h2o" not in formula


def test_reaccion_de_intercambio_no_se_completa_con_agua(modelo_textbook):
    ex = modelo_textbook.reactions.get_by_id("EX_succ_e")
    with pytest.raises(ValueError, match="frontera"):
        construir_reaccion(modelo_textbook, ex)


def test_reaccion_de_un_solo_lado_lanza_error():
    m = Model("mini")
    a = Metabolite("foo_c", compartment="c")
    r = Reaction("SOLO_SUSTRATO")
    m.add_reactions([r])
    r.add_metabolites({a: -1})
    with pytest.raises(ValueError):
        construir_reaccion(m, r)


def test_reaccion_normal_de_textbook_usa_kegg(modelo_textbook):
    formula = construir_reaccion(modelo_textbook, modelo_textbook.reactions.get_by_id("PGI"))
    assert formula.count("kegg:") == 2 and "=" in formula


class _EquilibratorFalso:
    """Sustituto sin red: cualquier calculo de DG' falla, como con un compuesto no resuelto."""
    p_h = p_mg = ionic_strength = None

    def parse_reaction_formula(self, formula):
        raise RuntimeError("compuesto no resuelto")


def test_reporte_marca_intercambio_y_no_inventa_dg(modelo_textbook, monkeypatch, tmp_path):
    import reporte_investigador as rep
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(rep, "ComponentContribution", _EquilibratorFalso)
    monkeypatch.setattr(rep, "buscar_info_uniprot_rhea", lambda g, o="83333": (g, "n/d", "N/A"))
    rep.generar_documento_markdown(modelo_textbook, "textbook", "EX_succ_e", ["b1818"], 1.0)
    texto = next((tmp_path / "reportes").glob("REPORTE_*.md")).read_text(encoding="utf-8")
    fila = next(l for l in texto.splitlines() if l.startswith("| `EX_succ_e`"))
    assert "Intercambio" in fila
    # Las reacciones internas que no se pueden calcular aparecen como N/D, no se omiten
    assert "N/D" in texto


# ---------------- clasificacion de viabilidad (sin eQuilibrator real) ----------------
import io
from types import SimpleNamespace

from rich.console import Console

import modulo_termodinamica_v2 as termo
from modulo_termodinamica_v2 import clasificar_viabilidad, es_multicompartimento


@pytest.mark.parametrize("dg, flujo, multi, esperado", [
    (-5.0, None, False, "SI"), (5.0, None, False, "NO"),
    (-5.0, 2.0, False, "SI"), (5.0, 2.0, False, "NO"),
    (5.0, -2.0, False, "SI"), (-5.0, -2.0, False, "NO"),
    (-5.0, 0.0, False, "N/A (Flujo 0)"),
    (0.0, 3.0, True, "N/A (multicompartimento)"),      # transporte con DG' = 0.0: antes salia "NO"
    (44.3, 3.0, True, "N/A (multicompartimento)"),     # ATP sintasa: sin potencial de membrana
])
def test_clasificar_viabilidad(dg, flujo, multi, esperado):
    assert clasificar_viabilidad(dg, flujo, multi)[0] == esperado


def _modelo_con_transporte():
    m = Model("mini")
    a_c, b_c = Metabolite("a_c", compartment="c"), Metabolite("b_c", compartment="c")
    a_e = Metabolite("a_e", compartment="e")
    transporte = Reaction("TRANSP"); transporte.add_metabolites({a_c: -1, a_e: 1}); transporte.gene_reaction_rule = "g1"
    interna = Reaction("INTERNA"); interna.add_metabolites({a_c: -1, b_c: 1}); interna.gene_reaction_rule = "g1"
    m.add_reactions([transporte, interna])
    return m


def test_es_multicompartimento():
    m = _modelo_con_transporte()
    assert es_multicompartimento(m.reactions.TRANSP) and not es_multicompartimento(m.reactions.INTERNA)


class _CCFijo:
    """eQuilibrator falso con DG' fijos por formula."""
    DG = {"bigg.metabolite:a = bigg.metabolite:b": -10.0, "bigg.metabolite:a = bigg.metabolite:a": 0.0}

    def parse_reaction_formula(self, formula):
        return formula

    def physiological_dg_prime(self, eq):
        return SimpleNamespace(value=SimpleNamespace(magnitude=self.DG[eq]))


def test_tabla_no_marca_NO_a_los_transportes(monkeypatch):
    buf = io.StringIO()
    monkeypatch.setattr(termo, "ComponentContribution", _CCFijo)
    monkeypatch.setattr(termo, "console", Console(file=buf, width=250))
    termo.analizar_termodinamica_universal(_modelo_con_transporte(), ["TRANSP", "INTERNA"],
                                           fluxes={"TRANSP": 5.0, "INTERNA": 5.0})
    texto = buf.getvalue()
    fila_t = next(l for l in texto.splitlines() if "TRANSP" in l)
    fila_i = next(l for l in texto.splitlines() if "INTERNA" in l)
    assert "N/A (multicompartimento)" in fila_t and " NO " not in fila_t
    assert " SI " in fila_i
    assert "alerta de cribado" in texto                      # la nota sobre el alcance del DG'


def test_reporte_aplica_la_misma_clasificacion(monkeypatch, tmp_path):
    import reporte_investigador as rep
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(rep, "ComponentContribution", _CCFijo)
    monkeypatch.setattr(rep, "buscar_info_uniprot_rhea", lambda g, o="83333": (g, "n/d", "N/A"))
    rep.generar_documento_markdown(_modelo_con_transporte(), "mini", "EX_inexistente", ["g1"], 1.0)
    texto = next((tmp_path / "reportes").glob("REPORTE_*.md")).read_text(encoding="utf-8")
    fila_t = next(l for l in texto.splitlines() if l.startswith("| `TRANSP`"))
    fila_i = next(l for l in texto.splitlines() if l.startswith("| `INTERNA`"))
    assert "N/A (multicompartimento)" in fila_t
    assert fila_i.rstrip().endswith("| SI |")
    assert "genes eliminados" in texto and "alerta de cribado" in texto


# ---------------- DG' y sentido de flujo (verificacion de artefactos de reversibilidad) ----------------
@pytest.mark.parametrize("dg, flujo, multi, esperado", [
    (-5.0, 2.0, False, "favorable"), (5.0, 2.0, False, "marginal"), (45.0, 2.0, False, "desfavorable"),
    (17.88, -3.0, False, "favorable"),             # acetato quinasa escrita +17.9: corriendo al reves es favorable
    (-60.0, -3.0, False, "desfavorable"),          # hidrolisis muy favorable corriendo al reves: sintesis implausible
    (-5.0, -3.0, False, "marginal"),
    (0.0, 3.0, True, "no_interpretable"), (None, 3.0, False, "sin_dato"),
])
def test_clasificar_direccion(dg, flujo, multi, esperado):
    assert termo.clasificar_direccion(dg, flujo, multi) == esperado


def test_dg_prima_reaccion_usa_eQuilibrator_y_captura_errores():
    m = _modelo_con_transporte()
    dg, nota = termo.dg_prima_reaccion(m, "INTERNA", _CCFijo())
    assert dg == -10.0 and nota is None
    dg, nota = termo.dg_prima_reaccion(m, "NO_EXISTE", _CCFijo())
    assert dg is None and "KeyError" in nota
