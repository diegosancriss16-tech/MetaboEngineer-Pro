"""Fallos en cascada: un modelo muerto o lento no debe producir resultados que parezcan validos.

Antes de esta revision: un WT sin crecimiento daba fitness -1e6 / [] / 0.0 en silencio, y un organismo
lento (mu < 0.05 h-1) rechazaba incluso knockouts neutros por un umbral absoluto.
"""
import pytest
from cobra.flux_analysis import single_gene_deletion

import metabo_engineer as me
import organismos

PROD = "EX_succ_e"


@pytest.fixture
def lento(modelo_textbook):
    """E. coli core con muy poca glucosa: mu(WT) ~ 0.002, muy por debajo del viejo umbral absoluto 0.05."""
    m = modelo_textbook.copy()
    m.reactions.EX_glc__D_e.lower_bound = -0.5
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    return m


@pytest.fixture
def muerto(modelo_textbook):
    m = modelo_textbook.copy()
    for ex in m.exchanges:
        if ex.lower_bound < 0:
            ex.lower_bound = 0.0
    m.reactions.ATPM.lower_bound = 0.0        # factible, pero mu = 0
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    return m


def _gen_neutro(m):
    mu = m.slim_optimize()
    r = single_gene_deletion(m)
    ok = r[r.growth > 0.95 * mu]
    return list(ok.iloc[0].ids)[0]


# ---------- umbral relativo ----------
def test_el_umbral_es_relativo_al_wt(modelo_textbook):
    bio = me._detectar_gen_biomasa(modelo_textbook)
    mu = modelo_textbook.slim_optimize()
    assert me.crecimiento_minimo(modelo_textbook, bio) == pytest.approx(me.FRACCION_CRECIMIENTO_MIN * mu)
    assert me.crecimiento_minimo(modelo_textbook, bio, fraccion=0.5) == pytest.approx(0.5 * mu)


def test_organismo_lento_acepta_un_knockout_neutro(lento):
    bio = me._detectar_gen_biomasa(lento)
    assert lento.slim_optimize() < 0.01                       # mucho menor que el viejo umbral absoluto
    f = me.evaluar_bacteria(lento, [_gen_neutro(lento)], PROD, bio)
    assert f > -1e5                                            # diseno viable: no se penaliza con -1e6


def test_knockout_letal_sigue_penalizado(modelo_textbook):
    m = modelo_textbook.copy()
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    r = single_gene_deletion(m)
    letal = list(r[r.growth < 1e-6].iloc[0].ids)[0]
    assert me.evaluar_bacteria(m, [letal], PROD, bio) == -1e6


def test_umbral_explicito_se_respeta(modelo_textbook):
    m = modelo_textbook.copy()
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    g = _gen_neutro(m)
    assert me.evaluar_bacteria(m, [g], PROD, bio, mu_min=1e9) == -1e6    # exigir mas que el WT: nada es viable


def test_fva_organismo_lento_no_descarta_disenos(lento):
    bio = me._detectar_gen_biomasa(lento)
    g = _gen_neutro(lento)
    me.evaluar_acoplamiento_fva(lento, [g], PROD, bio)          # no debe lanzar; usa umbral relativo
    assert me.crecimiento_minimo(lento, bio) < me.crecimiento_wt(lento, bio)


# ---------- modelo muerto: todo falla fuerte ----------
def test_evaluar_bacteria_en_modelo_muerto_lanza(muerto):
    bio = me._detectar_gen_biomasa(muerto)
    with pytest.raises(me.ModeloNoViableError):
        me.evaluar_bacteria(muerto, [muerto.genes[0].id], PROD, bio)


def test_evaluar_fva_en_modelo_muerto_lanza(muerto):
    bio = me._detectar_gen_biomasa(muerto)
    with pytest.raises(me.ModeloNoViableError):
        me.evaluar_acoplamiento_fva(muerto, [muerto.genes[0].id], PROD, bio)


def test_candidatos_en_modelo_muerto_lanza(muerto):
    with pytest.raises(me.ModeloNoViableError):
        me.genes_candidatos_activos(muerto)


def test_esenciales_en_modelo_muerto_lanza(muerto, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(me.ModeloNoViableError):
        me.obtener_genes_no_esenciales(muerto, me._detectar_gen_biomasa(muerto))


def test_esenciales_funciona_con_organismo_lento(lento, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                                 # el cache se escribe en ./benchmark/results
    no_esenciales = me.obtener_genes_no_esenciales(lento, me._detectar_gen_biomasa(lento))
    assert 0 < len(no_esenciales) < len(lento.genes)            # antes: rechazado por el umbral absoluto 0.01


def test_umbral_relativo_exige_wt_viable(muerto):
    with pytest.raises(me.ModeloNoViableError):
        me.crecimiento_minimo(muerto, me._detectar_gen_biomasa(muerto))


# ---------- analisis profundo: sin supuestos inventados ----------
def test_rendimiento_no_se_inventa_sin_glucosa(modelo_textbook, monkeypatch, capsys):
    m = modelo_textbook.copy()
    m.reactions.EX_glc__D_e.lower_bound = 0.0
    m.reactions.EX_fru_e.lower_bound = -10.0                    # otra fuente de carbono
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    monkeypatch.setattr(me, "analizar_termodinamica_cepa", lambda *a, **k: None)
    me.analisis_profundo(m, me._detectar_gen_biomasa(m), [], PROD)
    salida = capsys.readouterr().out
    assert "mol/mol" not in salida and "Rendimiento sobre glucosa" not in salida   # no hay glucosa: no se inventa
    assert "C-mmol" in salida                                                      # el balance de carbono si se informa


def test_analisis_de_diseno_inviable_avisa(modelo_textbook, monkeypatch, capsys):
    m = modelo_textbook.copy()
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    r = single_gene_deletion(m)
    letal = list(r[r.growth < 1e-6].iloc[0].ids)[0]
    monkeypatch.setattr(me, "analizar_termodinamica_cepa", lambda *a, **k: None)
    me.analisis_profundo(m, bio, [letal], PROD)
    assert "no es viable" in capsys.readouterr().out


# ---------- taxon ----------
def test_taxon_de_icn900():
    assert organismos.get_organism_id("iCN900") == "272563"
    assert organismos.get_organism_id("lib/modelos locales/iCN900.xml") == "272563"


def test_taxon_conocido():
    assert organismos.taxon_conocido("iCN900") and organismos.taxon_conocido("iYO844")
    assert not organismos.taxon_conocido("desconocido")
    assert not organismos.taxon_conocido("") and not organismos.taxon_conocido(None)


def test_taxon_por_defecto_avisa(capsys):
    assert me._taxon_uniprot("modelo_raro") == "83333"
    assert "WARN" in capsys.readouterr().out
    assert me._taxon_uniprot("iCN900") == "272563"
    assert "WARN" not in capsys.readouterr().out


# ---------- Paso 3.1 (A2): pool de candidatos del GA ----------
def test_pool_genes_conservan_minimo_10pct_wt(modelo_textbook):
    """Todo gen del pool de candidatos conserva >= 10% de mu(WT) al apagarse solo."""
    m = modelo_textbook.copy()
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    mu_wt = me.crecimiento_wt(m, bio)
    mu_min = me.FRACCION_CRECIMIENTO_MIN * mu_wt
    pool = me.obtener_genes_no_esenciales(m, bio)
    assert len(pool) > 0, "El pool de candidatos esta vacio"
    for g in pool:
        with m:
            m.genes.get_by_id(g).knock_out()
            m.objective = bio
            growth = m.slim_optimize(error_value=0.0)
        assert growth is not None and growth >= mu_min, (
            f"Gen {g} cae por debajo del 10% de mu(WT): {growth:.4f} < {mu_min:.4f}"
        )


def test_genes_esenciales_keio_umbral_5pct(modelo_textbook):
    """genes_esenciales_keio usa el umbral del 5% (FRACCION_LETAL_KEIO), independiente del pool del GA."""
    m = modelo_textbook.copy()
    m.reactions.get_by_id(PROD).bounds = (0, 1000.0)
    bio = me._detectar_gen_biomasa(m)
    mu_wt = me.crecimiento_wt(m, bio)
    umbral_keio = me.FRACCION_LETAL_KEIO * mu_wt
    umbral_pool = me.FRACCION_CRECIMIENTO_MIN * mu_wt
    assert umbral_keio < umbral_pool, "El umbral Keio (5%) debe ser menor que el del pool (10%)"
    esenciales_keio = set(me.genes_esenciales_keio(m, bio))
    pool = set(me.obtener_genes_no_esenciales(m, bio))
    todos = {g.id for g in m.genes}
    # Los genes esenciales al 5% no deben estar en el pool (que usa el 10%)
    assert esenciales_keio.isdisjoint(pool), "Un gen esencial al 5% esta en el pool del GA"
    # Los no esenciales al 5% = todos - esenciales_keio
    no_esenciales_keio = todos - esenciales_keio
    assert pool <= no_esenciales_keio, "El pool contiene genes esenciales al 5%"
