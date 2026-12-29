import sys
import types
from pathlib import Path

import pytest

import benchmark.comparar_cameo_straindesign as mod


def test_fila_runs_vacio():
    fila = mod._fila("X", "icn900", "cdmm_like", None, [], 0.0, None, None, None, 0.1, 0.0)
    assert fila["disenos_evaluados"] == 0
    assert fila["tasa_mayor_base"] == 0.0
    assert fila["frac_rev_artefacto"] == 0.0
    assert fila["mejor_produccion"] == 0.0
    assert fila["reproducibilidad"] == 0.0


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

    out = mod.generar_reporte([{"herramienta": "X", "tasa_mayor_base": 100.0, "frac_rev_artefacto": 0.0,
                                "mejor_produccion": res[0]["produccion"], "reproducibilidad": 1.0,
                                "tiempo_s": 0.1, "estado_notas": "sin novedad"}], str(tmp_path))
    assert out[0].endswith(".json")
    # Ninguna celda de la tabla Markdown debe ser "None" y la columna Estado / Notas debe existir
    md_path = out[1]
    texto = Path(md_path).read_text(encoding="utf-8")
    assert "Estado / Notas" in texto, "Falta la columna Estado / Notas en el reporte Markdown"
    for linea in texto.splitlines():
        if linea.strip().startswith("|") and not set(linea) <= set("|:- "):
            for celda in linea.split("|")[1:-1]:
                assert celda.strip() != "None", f"Celda 'None' en: {linea}"