"""Escaneo exhaustivo de parejas completas (k=2) sobre el pool de genes no esenciales."""
import inspect
import json
import math
from pathlib import Path

import pytest

import auditoria
import metabo_engineer as me


def test_rich_progreso_usa_time_remaining_column_sin_eta_column():
    """rich.progress no expone ETAColumn; el escaneo importa TimeRemainingColumn.

    La prueba falla si escanear_parejas_completas sigue importando ETAColumn
    (inexistente en rich) o si el import real de TimeRemainingColumn falla.
    """
    fuente = inspect.getsource(me.escanear_parejas_completas)
    assert "ETAColumn" not in fuente
    assert "TimeRemainingColumn" in fuente

    import rich.progress as rich_progreso

    assert not hasattr(rich_progreso, "ETAColumn")
    from rich.progress import TimeRemainingColumn  # este import debe funcionar
    assert TimeRemainingColumn is not None


@pytest.fixture
def textbook_cfg(modelo_textbook):
    m = modelo_textbook.copy()
    bio = [r.id for r in m.reactions if "biomass" in r.id.lower()][0]
    m.reactions.get_by_id("EX_succ_e").bounds = (0, 1000)
    return m, bio


def test_evalua_exactamente_math_comb_combs(textbook_cfg, monkeypatch):
    m, bio = textbook_cfg
    pool = sorted(me.obtener_genes_no_esenciales(m, bio))
    esperado = math.comb(len(pool), 2)

    orig = me.evaluar_bacteria
    contador = {"n": 0}

    def contar(modelo_base, genes_apagados, gen_objetivo, gen_biomasa, _cache=None, mu_min=None):
        contador["n"] += 1
        return orig(modelo_base, genes_apagados, gen_objetivo, gen_biomasa, _cache=_cache, mu_min=mu_min)

    monkeypatch.setattr(me, "evaluar_bacteria", contar)
    res = me.escanear_parejas_completas(
        m, "EX_succ_e", gen_biomasa=bio, poda="ninguna", max_combinaciones=10**6,
        colapsar_equivalentes=False,
    )
    assert contador["n"] == esperado
    assert res["evaluadas"] == esperado
    assert res["pool"] == len(pool)
    assert res["pool_tamano"] == len(pool)
    assert res["criterio_poda"] == "ninguna"
    assert res["genes_descartados"] == 0


def test_lanza_valueerror_si_supera_max_combinaciones(textbook_cfg):
    m, bio = textbook_cfg
    pool = sorted(me.obtener_genes_no_esenciales(m, bio))
    max_comb = math.comb(len(pool), 2) - 1
    with pytest.raises(ValueError):
        me.escanear_parejas_completas(
            m, "EX_succ_e", gen_biomasa=bio, poda="ninguna",
            max_combinaciones=max_comb, colapsar_equivalentes=False,
        )


def test_flag_parejas_completas_genera_seccion_y_guarda_json(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (None, "sin_dato"))
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", semillas=2, generaciones=2,
                            poblacion=6, mutaciones=2, escaneo=True, parejas_completas=True)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("13."))
    assert chk is not None
    assert "evaluadas" in chk["datos"]
    assert "top10" in chk["datos"]
    md, js = auditoria.escribir_reporte(res, directorio=str(tmp_path / "r"))
    texto = Path(md).read_text(encoding="utf-8")
    assert "Parejas exhaustivas completas (k=2)" in texto
    datos = json.loads(Path(js).read_text(encoding="utf-8"))
    c13 = next(c for c in datos["checks"] if c["nombre"].startswith("13."))
    assert "evaluadas" in c13["datos"] and "parejas" in c13["datos"]
    assert datos["parametros"]["parejas_completas"] is True