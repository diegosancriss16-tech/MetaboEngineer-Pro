import sys
import types
import json
from pathlib import Path

import pytest

import benchmark.comparar_cameo_straindesign as mod

ROOT = Path(__file__).resolve().parents[1]


def test_fila_runs_vacio():
    fila = mod._fila("X", "icn900", "cdmm_like", None, [], 0.0, None, None, None, 0.1, 0.0)
    assert fila["disenos_evaluados"] == 0
    # Sin disenos evaluados no hay metricas numericas honestas: "—" (None) en lugar de ceros.
    assert fila["tasa_mayor_base"] is None
    assert fila["dep_reversibilidad"] is None
    assert fila["artefacto_probable"] is None
    assert fila["mejor_produccion"] is None
    assert fila["reproducibilidad"] is None


def test_juez_y_reporte_textbook(modelo_textbook, gen_biomasa_textbook, tmp_path):
    sys.modules["cameo"] = types.ModuleType("cameo")
    sys.modules["straindesign"] = types.ModuleType("straindesign")

    import metabo_engineer as me
    m = me.configurar_ambiente(modelo_textbook, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo_textbook
    lb = me.linea_base_wt(m, "EX_ac_e", gen_biomasa_textbook)
    mu_wt = me.crecimiento_wt(m, gen_biomasa_textbook)
    mu_min = 0.1 * mu_wt if mu_wt > 0 else 0.0

    # Un diseno real de textbook con produccion positiva sobre la linea base
    diseno_real = None
    for gen in me.obtener_genes_no_esenciales(m, gen_biomasa_textbook)[:80]:
        try:
            if me.evaluar_bacteria(m, [gen], "EX_ac_e", gen_biomasa_textbook, mu_min=mu_min) > 0:
                diseno_real = [gen]
                break
        except Exception:
            continue
    assert diseno_real is not None, "No se encontro un diseno de una eliminacion con produccion > 0 en textbook"

    res = mod.juez_unico([diseno_real], m, "EX_ac_e", gen_biomasa_textbook, lb, mu_min)
    assert isinstance(res, list) and len(res) == 1
    assert res[0]["produccion"] > 0, (
        f"El juez unico debe devolver Mejor produccion > 0, obtuvo {res[0]['produccion']}"
    )
    assert "rev_artefacto" in res[0] and "rev_dependiente" in res[0]

    out = mod.generar_reporte([{"herramienta": "X", "tasa_mayor_base": 100.0, "dep_reversibilidad": 0.0,
                                "artefacto_probable": 0.0, "mejor_produccion": res[0]["produccion"],
                                "reproducibilidad": 1.0, "tiempo_s": 0.1, "estado_notas": "sin novedad"}], str(tmp_path))
    assert out[0].endswith(".json")
    # Ninguna celda de la tabla Markdown debe ser "None" y la columna Estado / Notas debe existir
    md_path = out[1]
    texto = Path(md_path).read_text(encoding="utf-8")
    assert "Estado / Notas" in texto, "Falta la columna Estado / Notas en el reporte Markdown"
    assert "Dep. reversibilidad (%)" in texto, "Falta la columna Dep. reversibilidad (%) en el reporte Markdown"
    assert "Artefacto probable (%)" in texto, "Falta la columna Artefacto probable (%) en el reporte Markdown"
    for linea in texto.splitlines():
        if linea.strip().startswith("|") and not set(linea) <= set("|:- "):
            for celda in linea.split("|")[1:-1]:
                assert celda.strip() != "None", f"Celda 'None' en: {linea}"


def test_cd630_27370_sin_curacion_marca_dependencia_de_reversibilidad():
    """CD630_27370 sin curar debe depender del sentido reverso de AMID_1 (Dep. reversibilidad > 0).

    Usa modelos/iCN900.xml si existe; de lo contrario se salta (construir un modelo sintetico
    con AMID_1 reversible y el gen CD630_27370 es tarea de integracion).
    """
    import medios as med
    import metabo_engineer as me

    modelo_path = ROOT / "modelos" / "iCN900.xml"
    if not modelo_path.exists():
        pytest.skip("modelos/iCN900.xml no disponible")

    modelo, _origen = me.cargar_modelo_universal(str(modelo_path))
    _nombre_medio, medio = med.obtener_medio("iCN900", "cdmm_like")
    m = me.configurar_ambiente(modelo, "anaerobio", medio=medio)  # sin curacion: AMID_1 reversible
    biomasa = "BIOMASS__5"
    lb = me.linea_base_wt(m, "EX_ac_e", biomasa)
    mu_wt = me.crecimiento_wt(m, biomasa)
    mu_min = 0.1 * mu_wt if mu_wt > 0 else 0.0

    filas = mod.juez_unico([["CD630_27370"]], m, "EX_ac_e", biomasa, lb, mu_min)
    assert len(filas) == 1
    assert filas[0]["rev_dependiente"] is True, (
        f"CD630_27370 sin curacion debe depender del sentido reverso; obtuvo {filas[0]}"
    )

    # Esa dependencia se refleja en la fraccion de columna del reporte
    fila = mod._fila("StrainDesign", "icn900", "cdmm_like", None, [[["CD630_27370"]]], 0.0,
                     m, "EX_ac_e", biomasa, mu_min, lb)
    assert fila["disenos_evaluados"] == 1
    assert fila["dep_reversibilidad"] > 0


def test_evaluar_criterio_optimista_textbook(modelo_textbook, gen_biomasa_textbook):
    """Criterio B (optimista) sobre textbook: maximiza produccion con crecimiento >= mu_min."""
    import metabo_engineer as me

    m = me.configurar_ambiente(modelo_textbook, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo_textbook
    producto = "EX_ac_e"
    lb = me.linea_base_wt(m, producto, gen_biomasa_textbook)
    mu_wt = me.crecimiento_wt(m, gen_biomasa_textbook)
    mu_min = 0.1 * mu_wt if mu_wt > 0 else 0.0

    # Diseno real con produccion garantizada positiva (criterio A)
    diseno_real = None
    for gen in me.obtener_genes_no_esenciales(m, gen_biomasa_textbook)[:80]:
        try:
            if me.evaluar_bacteria(m, [gen], producto, gen_biomasa_textbook, mu_min=mu_min) > 0:
                diseno_real = [gen]
                break
        except Exception:
            continue
    assert diseno_real is not None, "No se encontro diseno de una eliminacion con produccion > 0 en textbook"

    garantizado = float(mod.evaluar_diseno(m, producto, gen_biomasa_textbook, diseno_real, mu_min, lb)["produccion"])
    optimista = mod.evaluar_criterio_optimista(m, producto, gen_biomasa_textbook, diseno_real, mu_min)
    # El maximo (criterio B) no puede estar por debajo del minimo garantizado (criterio A).
    assert optimista >= garantizado - 1e-6, (
        f"criterio B ({optimista}) < criterio A ({garantizado}) para {diseno_real}"
    )
    assert optimista > 0, f"El diseno viable {diseno_real} debe tener maximo de produccion > 0"

    # Genes vacios => 0.0
    assert mod.evaluar_criterio_optimista(m, producto, gen_biomasa_textbook, [], mu_min) == 0.0

    # Gen esencial (knockout no conserva mu_min) => no viable => 0.0
    gen_esencial = None
    for gen in m.genes:
        try:
            with m as mm:
                gen.knock_out()
                mm.objective = gen_biomasa_textbook
                sol = mm.optimize()
                viable = sol.status == "optimal" and sol.objective_value is not None \
                    and sol.objective_value >= mu_min - 1e-9
        except Exception:
            continue
        if not viable:
            gen_esencial = gen.id
            break
    assert gen_esencial is not None, "No se encontro un gen esencial en textbook"
    assert mod.evaluar_criterio_optimista(m, producto, gen_biomasa_textbook, [gen_esencial], mu_min) == 0.0


def test_calcular_techo_modelo_toy():
    """El techo del criterio B en un modelo toy con produccion maxima conocida."""
    from cobra import Model, Reaction, Metabolite

    m = Model("techo_toy")
    glc = Metabolite("glc__D_e", compartment="e")
    bio = Metabolite("biomass_e", compartment="e")
    prod = Metabolite("prod_e", compartment="e")
    m.add_metabolites([glc, bio, prod])
    m.add_boundary(glc, type="exchange")
    m.add_boundary(bio, type="exchange")
    m.add_boundary(prod, type="exchange")
    m.reactions.get_by_id("EX_glc__D_e").bounds = (-10, 1000)
    biomass = Reaction("BIOMASS")
    biomass.add_metabolites({glc: -1, bio: 1})
    biomass.bounds = (0, 1000)
    m.add_reactions([biomass])
    production = Reaction("PROD")
    production.add_metabolites({glc: -1, prod: 1})
    production.bounds = (0, 1000)
    m.add_reactions([production])

    # 10 glucosa uptake; cada unidad de biomasa o producto consume 1 glucosa.
    assert mod.calcular_techo(m, "EX_prod_e", 0.0) == pytest.approx(10.0)
    assert mod.calcular_techo(m, "EX_prod_e", 1.0) == pytest.approx(9.0)
    assert mod.calcular_techo(m, "EX_prod_e", 2.0) == pytest.approx(8.0)
    # calcular_techo no debe modificar el modelo de entrada.
    assert m.reactions.get_by_id("BIOMASS").lower_bound == 0.0


def test_reporte_incluye_techo_y_porcentaje(tmp_path):
    fila = {"herramienta": "X", "tasa_mayor_base": 60.0, "tasa_mayor_base_b": 100.0,
            "dep_reversibilidad": 0.0, "artefacto_probable": 0.0,
            "mejor_produccion": 1.0, "mejor_produccion_b": 7.2,
            "techo": 9.0, "porcentaje_techo": 80.0, "linea_base_b": 9.0,
            "reproducibilidad": 0.5, "tiempo_s": 1.5, "estado_notas": "sin novedad"}
    json_path, md_path = mod.generar_reporte([fila], str(tmp_path))
    texto = Path(md_path).read_text(encoding="utf-8")
    assert "| Techo |" in texto
    assert "% del techo" in texto
    datos = json.loads(Path(json_path).read_text(encoding="utf-8"))
    assert datos[0]["techo"] == 9.0
    assert datos[0]["porcentaje_techo"] == 80.0
    assert datos[0]["linea_base_b"] == 9.0


def test_reporte_muestra_dos_criterios(tmp_path):
    """El reporte Markdown/JSON expose ambas columnas de produccion y sus tasas > base."""
    fila = {"herramienta": "X", "tasa_mayor_base": 60.0, "tasa_mayor_base_b": 100.0,
            "dep_reversibilidad": 0.0, "artefacto_probable": 0.0,
            "mejor_produccion": None, "mejor_produccion_b": 2.5,
            "reproducibilidad": 0.5, "tiempo_s": 1.5, "estado_notas": "sin novedad"}
    json_path, md_path = mod.generar_reporte([fila], str(tmp_path))
    texto = Path(md_path).read_text(encoding="utf-8")
    assert "Produccion garantizada (criterio A)" in texto
    assert "Produccion maxima (criterio B)" in texto
    assert "Tasa > base (criterio A)" in texto
    assert "Tasa > base (criterio B)" in texto
    # Valor centinela mostrado como "-" en la tabla (nunca "-1000000.0")
    assert "-1000000.0" not in texto
    fila_linea = [linea for linea in texto.splitlines() if "| X |" in linea][0]
    celdas = [c.strip() for c in fila_linea.split("|")[1:-1]]
    assert "-" in celdas, f"No se renderio el centinela como '-': {celdas}"
    # JSON conserva los numeros reales y las claves de ambos criterios
    datos = json.loads(Path(json_path).read_text(encoding="utf-8"))
    assert datos[0]["mejor_produccion"] is None
    assert datos[0]["mejor_produccion_b"] == 2.5
    assert datos[0]["tasa_mayor_base"] == 60.0
    assert datos[0]["tasa_mayor_base_b"] == 100.0


def test_linea_base_b_no_es_el_techo_y_se_calcula_igual_que_el_diseno(modelo_textbook, gen_biomasa_textbook):
    """La linea base B debe ser la produccion del silvestre a SU crecimiento optimo (no el techo a mu_min),
    de modo que el silvestre no alcance trivialmente el 100 % del techo ni todo diseno 'mejore' la base."""
    import metabo_engineer as me

    m = me.configurar_ambiente(modelo_textbook, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo_textbook
    producto = "EX_ac_e"
    mu_wt = me.crecimiento_wt(m, gen_biomasa_textbook)
    mu_min = 0.1 * mu_wt
    techo = mod.calcular_techo(m, producto, mu_min)
    base_b = mod.linea_base_b(m, producto, gen_biomasa_textbook, mu_min)
    assert 0.0 <= base_b <= techo + 1e-6
    # Un "diseno" sin knockouts efectivos (gen inexistente) vale 0; con la misma funcion sin knockouts da la base.
    with m as mm:
        assert mod._max_produccion_con_crecimiento(mm, producto, gen_biomasa_textbook, mu_min, 1.0) == pytest.approx(base_b)
    # Con fraccion_optimo menor, la base solo puede subir (menos exigencia de crecimiento).
    assert mod.linea_base_b(m, producto, gen_biomasa_textbook, mu_min, fraccion_optimo=0.5) >= base_b - 1e-6


def test_criterio_b_usa_su_propia_linea_base_en_evaluar_diseno(modelo_textbook, gen_biomasa_textbook):
    import metabo_engineer as me

    m = me.configurar_ambiente(modelo_textbook, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo_textbook
    producto = "EX_ac_e"
    mu_min = 0.1 * me.crecimiento_wt(m, gen_biomasa_textbook)
    gen = me.obtener_genes_no_esenciales(m, gen_biomasa_textbook)[0]
    r0 = mod.evaluar_diseno(m, producto, gen_biomasa_textbook, [gen], mu_min, 0.0, lb_b=0.0)
    r1 = mod.evaluar_diseno(m, producto, gen_biomasa_textbook, [gen], mu_min, 0.0, lb_b=r0["produccion_max"] + 1.0)
    assert r1["mejora_max"] == pytest.approx(-1.0) and r1["valido_max"] is False
    assert r0["mejora_max"] == pytest.approx(r0["produccion_max"])


@pytest.mark.parametrize("celda,esperado", [
    ("('s0001', 'b3736')", ["s0001", "b3736"]),
    ('["b0001", "b0002"]', ["b0001", "b0002"]),
    ("b0001, b0002", ["b0001", "b0002"]),
    ("frozenset({'b1'})", ["b1"]),
    (("b1", "b2"), ["b1", "b2"]),
    ({"b9"}, ["b9"]),
    (None, []),
    ("nan", []),
    ((("CD630_31700",),), ["CD630_31700"]),
    ((("a", "b"), ("c",)), ["a", "b", "c"]),
    ([frozenset({"x"}), ["y"]], ["x", "y"]),
])
def test_parsear_genes_cameo(celda, esperado):
    assert sorted(mod._parsear_genes_cameo(celda)) == sorted(esperado)


def test_disenos_que_el_juez_no_puede_evaluar_no_se_reportan_como_cero(modelo_textbook, gen_biomasa_textbook):
    import metabo_engineer as me
    m = me.configurar_ambiente(modelo_textbook, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo_textbook
    fila = mod._fila("cameo", "textbook", "anaerobio", None, [[["gen_que_no_existe"]]], 0.0,
                     m, "EX_ac_e", gen_biomasa_textbook, 0.02, 0.0)
    assert fila["estado_notas"].startswith("no se pudo comparar")
    assert fila["mejor_produccion"] is None


def test_fila_no_parte_un_diseno_multigen_en_genes_sueltos(modelo_textbook, gen_biomasa_textbook):
    """Una corrida es una lista de DISENOS; cada diseno de 2 genes se evalua como diseno de 2 genes."""
    import metabo_engineer as me
    m = me.configurar_ambiente(modelo_textbook, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo_textbook
    fila = mod._fila("MetaboEngineer-Pro", "textbook", "anaerobio", None, [[["b0351", "b1241"]]], 0.0,
                     m, "EX_lac__D_e", gen_biomasa_textbook, 0.02, 0.0)
    assert fila["disenos_evaluados"] == 1
    assert sorted(fila["disenos"][0]["genes"]) == ["b0351", "b1241"]
    assert fila["mejor_produccion"] == pytest.approx(17.758, abs=1e-2)
