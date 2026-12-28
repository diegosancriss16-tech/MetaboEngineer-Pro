import json
from pathlib import Path

import pytest

import auditoria
import metabo_engineer as me


def test_preflight_detecta_desbalanceada(modelo_textbook):
    m = modelo_textbook.copy()
    r = me.preflight_modelo(m)
    assert "reacciones_desbalanceadas" in r
    assert r["resumen_estado"] in ("OK", "WARN")
    # inject synthetic unbalanced reaction
    from cobra import Reaction, Metabolite
    rxn = Reaction("SYNTH_UNBAL")
    mets = list(modelo_textbook.metabolites)[:2]
    rxn.add_metabolites({mets[0]: -1.0, mets[1]: 1.0})
    m.add_reactions([rxn])
    r2 = me.preflight_modelo(m)
    assert "SYNTH_UNBAL" in r2["reacciones_desbalanceadas"]
    assert r2["resumen_estado"] == "WARN"


def test_preflight_bloqueadas_y_ciclos(modelo_textbook):
    m = modelo_textbook.copy()
    r = me.preflight_modelo(m, verificar_bloqueadas=False)
    assert r["reacciones_bloqueadas"]["cantidad"] == 0
    assert r["reacciones_bloqueadas"]["ids"] == []


def test_auditoria_incluye_chequeo_0(modelo_textbook, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(auditoria, "_verificar_direccion", lambda cfg, rid, flujo, cache: (None, "sin_dato"))
    res = auditoria.auditar("textbook", "EX_succ_e", ambiente="aerobio", semillas=2, generaciones=2, poblacion=6, mutaciones=2)
    chk = next(c for c in res["checks"] if c["nombre"].startswith("0."))
    assert "preflight" in chk["nombre"].lower() or "Preflight" in chk["nombre"]
    md, js = auditoria.escribir_reporte(res, directorio=str(tmp_path / "salida"))
    datos = json.loads(Path(js).read_text(encoding="utf-8"))
    c0 = next(c for c in datos["checks"] if c["nombre"].startswith("0."))
    assert "reacciones_desbalanceadas" in c0["datos"]
