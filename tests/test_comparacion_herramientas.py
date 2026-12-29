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

    me = __import__("metabo_engineer")
    m = me.configurar_ambiente(modelo_textbook, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo_textbook
    lb = me.linea_base_wt(m, "EX_ac_e", gen_biomasa_textbook)
    mu_wt = lb["mu_wt"] if isinstance(lb, dict) else lb
    mu_min = 0.1 * mu_wt
    disenos = [[]]
    res = mod.juez_unico(disenos, m, "EX_ac_e", gen_biomasa_textbook, lb, mu_min)
    assert isinstance(res, list)
    out = mod.generar_reporte([{"herramienta": "X", "tasa_mayor_base": 0.0, "frac_rev_artefacto": 0.0, "mejor_produccion": 0.0, "reproducibilidad": 1.0, "tiempo_s": 0.1}], str(tmp_path))
    assert out[0].endswith(".json")
    # Ninguna celda de la tabla Markdown debe ser "None"
    md_path = out[1]
    texto = Path(md_path).read_text(encoding="utf-8")
    for linea in texto.splitlines():
        if linea.strip().startswith("|") and not set(linea) <= set("|:- "):
            for celda in linea.split("|")[1:-1]:
                assert celda.strip() != "None", f"Celda 'None' en: {linea}"