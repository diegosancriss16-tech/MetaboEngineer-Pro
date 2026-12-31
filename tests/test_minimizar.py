"""Minimizacion de disenos (genes pasajeros) y registro reproducible de resultados."""
import json
import shutil
import sys
from pathlib import Path

import pytest

import cli_experto
import metabo_engineer as me

ICN900 = Path("modelos") / "iCN900.xml"


def _fit(necesarios, daninos=()):
    """Fitness sintetico: 5.0 si estan TODOS los necesarios y ningun danino; 0 si no."""
    necesarios, daninos = set(necesarios), set(daninos)
    return lambda genes: 5.0 if necesarios <= set(genes) and not (daninos & set(genes)) else 0.0


# ---------------- logica pura ----------------
def test_un_solo_gen_necesario():
    assert me.minimizar_diseno(["x", "y", "a", "z"], _fit({"a"})) == ["a"]


def test_dos_genes_necesarios_conservan_el_orden_original():
    assert me.minimizar_diseno(["b", "x", "a", "y"], _fit({"a", "b"})) == ["b", "a"]


def test_si_todos_son_necesarios_no_quita_nada():
    assert me.minimizar_diseno(["a", "b", "c"], _fit({"a", "b", "c"})) == ["a", "b", "c"]


def test_sin_acoplamiento_se_devuelve_igual():
    assert me.minimizar_diseno(["a", "b"], lambda g: 0.0) == ["a", "b"]


def test_un_pasajero_daninino_se_elimina_aunque_mejore_el_fitness():
    fit = lambda g: (4.0 if "h" in g else 5.0) if "a" in g else 0.0     # h resta; con h = 4.0 < sin h = 5.0
    assert me.minimizar_diseno(["a", "h"], fit) == ["a"]


def test_desempate_determinista_por_orden_alfabetico():
    fit = lambda g: 5.0 if ("a" in g or "b" in g) else 0.0              # dos minimos validos: {a} y {b}
    assert me.minimizar_diseno(["b", "a"], fit) == ["a"]


def test_tolerancia_numerica():
    fit = lambda g: 5.0 if len(g) == 2 else 5.0 - 1e-9                  # diferencia de ruido numerico
    assert me.minimizar_diseno(["a", "b"], fit) == ["a"]


def test_muchos_genes_usa_eliminacion_voraz():
    genes = [f"g{i}" for i in range(12)]
    assert sorted(me.minimizar_diseno(genes, _fit({"g3", "g7"}))) == ["g3", "g7"]


def test_duplicados_se_ignoran():
    assert me.minimizar_diseno(["a", "a", "b"], _fit({"a"})) == ["a"]


# ---------------- proveniencia ----------------
def test_proveniencia_completa_y_serializable(modelo_textbook):
    m = modelo_textbook.copy()
    bio = me._detectar_gen_biomasa(m)
    p = me.construir_proveniencia("textbook", m, "aerobio", None, bio, 7, {"generaciones": 3})
    assert p["version_herramienta"] == me.__version__ and p["semilla"] == 7
    assert p["modelo"]["archivo"] is None and p["modelo"]["sha256"] is None          # modelo del bundle
    assert p["modelo"]["genes"] == len(m.genes) and p["biomasa"] == bio
    assert p["medio"]["nombre"] == "del_archivo_SBML" and "EX_glc__D_e" in p["medio"]["efectivo"]
    assert p["crecimiento"]["mu_minimo_exigido"] == pytest.approx(0.1 * p["crecimiento"]["mu_wt"])
    assert {"python", "cobra", "optlang"} <= set(p["entorno"])
    json.dumps(p)                                                                      # no debe lanzar


def test_proveniencia_incluye_hash_del_archivo(modelo_textbook, tmp_path, monkeypatch):
    import cobra
    monkeypatch.chdir(tmp_path)
    (tmp_path / "modelos").mkdir()
    cobra.io.write_sbml_model(modelo_textbook, "modelos/mini.xml")
    p = me.construir_proveniencia("mini", modelo_textbook.copy(), "aerobio", None, me._detectar_gen_biomasa(modelo_textbook), 1)
    assert p["modelo"]["archivo"] == "modelos/mini.xml"
    assert p["modelo"]["sha256"] == me._sha256_archivo("modelos/mini.xml") and len(p["modelo"]["sha256"]) == 64


def test_exportar_json_incluye_metricas_proveniencia_y_pasajeros(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    ruta = me._exportar_resultado_json("m", "EX_x", "ia", ["a"], 5.0, 3, {"k": 1},
                                       metricas={"mu_diseno": 0.04}, proveniencia={"semilla": 3},
                                       genes_busqueda=["a", "b", "c"])
    datos = json.loads(Path(ruta).read_text(encoding="utf-8"))
    assert datos["genes_knockout"] == ["a"] and datos["genes_busqueda"] == ["a", "b", "c"]
    assert datos["genes_pasajeros"] == ["b", "c"]
    assert datos["metricas"]["mu_diseno"] == 0.04 and datos["proveniencia"]["semilla"] == 3


def test_exportar_json_sin_extras_mantiene_el_formato_anterior(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    datos = json.loads(Path(me._exportar_resultado_json("m", "EX_x", "ia", ["a"], 5.0, 3)).read_text(encoding="utf-8"))
    assert set(datos) == {"fecha", "modelo", "quimico", "metodo", "fitness", "genes_knockout", "seed", "parametros"}


def test_analisis_profundo_devuelve_metricas(modelo_textbook, monkeypatch):
    m = modelo_textbook.copy()
    m.reactions.EX_succ_e.bounds = (0, 1000.0)
    monkeypatch.setattr(me, "analizar_termodinamica_cepa", lambda *a, **k: None)
    met = me.analisis_profundo(m, me._detectar_gen_biomasa(m), [], "EX_succ_e")
    assert met["fraccion_mu_wt"] == pytest.approx(1.0) and met["mu_diseno"] == pytest.approx(met["mu_wt"])
    assert met["balance_carbono"]["suministro_c_mmol"] == 60.0
    json.dumps(met, default=float)


def test_analisis_profundo_de_diseno_inviable_devuelve_none(modelo_textbook, monkeypatch):
    from cobra.flux_analysis import single_gene_deletion
    m = modelo_textbook.copy()
    m.reactions.EX_succ_e.bounds = (0, 1000.0)
    r = single_gene_deletion(m)
    letal = list(r[r.growth < 1e-6].iloc[0].ids)[0]
    monkeypatch.setattr(me, "analizar_termodinamica_cepa", lambda *a, **k: None)
    assert me.analisis_profundo(m, me._detectar_gen_biomasa(m), [letal], "EX_succ_e") is None


# ---------------- iCN900 real (se omite si el archivo no esta en modelos/) ----------------
@pytest.fixture
def entorno_icn(tmp_path, monkeypatch):
    (tmp_path / "modelos").mkdir()
    shutil.copy(ICN900, tmp_path / "modelos" / "iCN900.xml")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(me, "DIRECTORIO_DATOS", tmp_path)
    return tmp_path


@pytest.mark.skipif(not ICN900.exists(), reason="modelos/iCN900.xml no esta disponible")
class TestICN900:
    def _evaluador(self):
        import cobra
        from medios import obtener_medio
        nombre, med = obtener_medio("iCN900", "glucosa_definido")      # ancla de regresion (valores conocidos)
        m = me.configurar_ambiente(cobra.io.read_sbml_model(str(ICN900)), "anaerobio", medio=med, nombre_medio=nombre)
        m.reactions.EX_ac_e.bounds = (0, 1000.0)
        bio = me._detectar_gen_biomasa(m)
        return cli_experto.evaluador_de("ia", m, "EX_ac_e", bio, me.crecimiento_minimo(m, bio))

    def test_el_diseno_de_la_semilla_1_es_en_realidad_un_solo_gen(self):
        ev = self._evaluador()
        genes = ["CD630_36260", "CD630_22690", "CD630_29540", "CD630_03000"]
        assert ev(genes) == pytest.approx(13.3209, abs=1e-3)
        assert me.minimizar_diseno(genes, ev) == ["CD630_29540"]                     # atpD

    def test_el_diseno_de_la_semilla_3_son_dos_genes(self):
        ev = self._evaluador()
        genes = ["CD630_27370", "CD630_21680", "CD630_35350", "CD630_29561"]
        minimo = me.minimizar_diseno(genes, ev)
        assert minimo == ["CD630_27370", "CD630_29561"]                              # + atpF
        assert ev(minimo) == pytest.approx(29.9761, abs=1e-3)

    def test_cli_de_punta_a_punta_guarda_resultado_reproducible(self, entorno_icn, monkeypatch, capsys):
        monkeypatch.setattr(sys, "argv", ["cli_experto.py", "-m", "iCN900", "-q", "EX_ac_e", "--metodo", "ia",
                                          "--ambiente", "anaerobio", "--medio", "glucosa_definido", "--seed", "3"])
        monkeypatch.setattr(cli_experto, "traducir_gen_uniprot", lambda g, t: (g, "n/d"))
        monkeypatch.setattr(me, "analizar_termodinamica_cepa", lambda *a, **k: None)
        assert cli_experto.main() == 0
        salida = capsys.readouterr().out
        assert "Diseno minimizado: bastan 2 de 4 genes" in salida
        datos = json.loads(next((entorno_icn / "reportes").glob("ia_iCN900_EX_ac_e_*.json")).read_text(encoding="utf-8"))
        assert datos["genes_knockout"] == ["CD630_27370", "CD630_29561"] and datos["fitness"] == pytest.approx(29.9761, abs=1e-3)
        assert len(datos["genes_pasajeros"]) == 2 and datos["seed"] == 3
        assert datos["proveniencia"]["medio"]["nombre"] == "glucosa_definido"
        assert len(datos["proveniencia"]["modelo"]["sha256"]) == 64
        assert datos["metricas"]["fraccion_mu_wt"] == pytest.approx(0.46, abs=0.01)
