"""evaluar_bacteria usa un contexto reversible (rapido) en vez de copiar el modelo: debe dar lo mismo y no dejar rastro."""
import random
from pathlib import Path

import cobra
import pytest

import metabo_engineer as me

ICN900 = Path("modelos") / "iCN900.xml"


def _referencia_con_copia(modelo_base, genes, q, bio, mu_min):
    """Implementacion ANTERIOR (copiaba el modelo en cada evaluacion), sin redondeo."""
    m = modelo_base.copy()
    for g in genes:
        m.genes.get_by_id(g).knock_out()
    r = -1e6
    m.objective = bio
    sb = m.optimize()
    if sb.status == "optimal" and sb.objective_value is not None and sb.objective_value >= mu_min:
        m.reactions.get_by_id(bio).lower_bound = sb.objective_value * 1.0
        m.objective = q
        m.objective.direction = "min"
        sp = m.optimize()
        if sp.status == "optimal" and sp.objective_value is not None:
            r = max(0.0, sp.objective_value)
    return r


def _estado(m):
    return ({r.id: r.bounds for r in m.reactions}, str(m.objective.expression), m.objective_direction)


def test_equivale_a_la_implementacion_con_copia_en_textbook(modelo_textbook):
    m = modelo_textbook.copy()
    q = "EX_succ_e"
    m.reactions.get_by_id(q).bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    mu_min = me.crecimiento_minimo(m, bio)
    ids, rng = [g.id for g in m.genes], random.Random(0)
    for _ in range(40):
        genes = rng.sample(ids, rng.randint(1, 3))
        assert me.evaluar_bacteria(m, genes, q, bio, mu_min=mu_min) == pytest.approx(
            _referencia_con_copia(m, genes, q, bio, mu_min), abs=1e-6)


def test_no_deja_rastro_en_el_modelo_base(modelo_textbook):
    m = modelo_textbook.copy()
    m.reactions.EX_succ_e.bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    antes = _estado(m)
    for genes in (["b0008"], ["b0008", "b0114"], [m.genes[3].id, m.genes[9].id]):
        me.evaluar_bacteria(m, genes, "EX_succ_e", bio)
    assert _estado(m) == antes
    assert m.slim_optimize() == pytest.approx(me.crecimiento_wt(m, bio))


def test_el_modelo_se_restaura_aunque_falle_a_mitad(modelo_textbook, monkeypatch):
    m = modelo_textbook.copy()
    m.reactions.EX_succ_e.bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    antes = _estado(m)

    def roto(self, *a, **k):
        raise RuntimeError("solver roto")
    monkeypatch.setattr(type(m), "optimize", roto)
    assert me.evaluar_bacteria(m, [m.genes[0].id], "EX_succ_e", bio, mu_min=0.01) == -1e6    # se captura y se penaliza
    monkeypatch.undo()
    assert _estado(m) == antes


def test_el_fitness_se_redondea_a_1e6_para_que_los_empates_sean_exactos(modelo_textbook):
    m = modelo_textbook.copy()
    m.reactions.EX_ac_e.bounds = (0, 1000.0)
    m.reactions.EX_glc__D_e.lower_bound = -10.0
    bio = me._detectar_gen_biomasa(m)
    for g in m.genes[:30]:
        v = me.evaluar_bacteria(m, [g.id], "EX_ac_e", bio, mu_min=0.0)
        assert v == round(v, 6)


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
def test_equivale_a_la_implementacion_con_copia_en_icn900():
    from medios import obtener_medio
    nombre, med = obtener_medio("iCN900")
    m = me.configurar_ambiente(cobra.io.read_sbml_model(str(ICN900)), "anaerobio", medio=med, nombre_medio=nombre)
    q = "EX_ac_e"
    m.reactions.get_by_id(q).bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    mu_min = me.crecimiento_minimo(m, bio)
    rng, ids = random.Random(0), [g.id for g in m.genes]
    conjuntos = [rng.sample(ids, rng.randint(1, 4)) for _ in range(30)]
    conjuntos += [["CD630_29540"], ["CD630_27370"], ["CD630_27370", "CD630_29561"]]     # con produccion > 0
    positivos = 0
    for c in conjuntos:
        a, b = me.evaluar_bacteria(m, c, q, bio, mu_min=mu_min), _referencia_con_copia(m, c, q, bio, mu_min)
        assert a == pytest.approx(b, abs=1e-6)
        positivos += a > 0
    assert positivos >= 3


def test_fallo_solver_esperado_devuelve_menos_1e6_y_sin_contar(modelo_textbook, monkeypatch):
    m = modelo_textbook.copy()
    m.reactions.EX_succ_e.bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    mu_min = me.crecimiento_minimo(m, bio)
    gen = m.genes[0].id

    def siempre_falla(self, *a, **k):
        raise RuntimeError("infactibilidad numerica del solver")

    monkeypatch.setattr(type(m), "optimize", siempre_falla)
    cache = {}
    assert me.evaluar_bacteria(m, [gen], "EX_succ_e", bio, mu_min=mu_min, _cache=cache) == -1e6
    assert cache["fallos_solver"] == 1


def test_excepcion_solver_inesperada_se_propaga_en_vez_de_menos_1e6(modelo_textbook, monkeypatch):
    m = modelo_textbook.copy()
    m.reactions.EX_succ_e.bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    mu_min = me.crecimiento_minimo(m, bio)
    gen = m.genes[0].id

    def fallo_inesperado(self, *a, **k):
        raise TypeError("el solver lanzo una excepcion inesperada")

    monkeypatch.setattr(type(m), "optimize", fallo_inesperado)
    with pytest.raises(TypeError, match="inesperada"):
        me.evaluar_bacteria(m, [gen], "EX_succ_e", bio, mu_min=mu_min)


def test_buscar_diseno_devuelve_contador_de_fallos_solver(modelo_textbook):
    m = modelo_textbook.copy()
    m.reactions.EX_succ_e.bounds = (0, 1000.0)
    rng = random.Random(1)
    res = me.buscar_diseno(m, "EX_succ_e", 2, 2, 6, rng)
    assert "fallos_solver" in res
    assert isinstance(res["fallos_solver"], int)
    assert res["fallos_solver"] >= 0
    assert res["evaluaciones_unicas"] >= 1
