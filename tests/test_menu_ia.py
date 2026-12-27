"""El menu interactivo no anuncia como exito un diseno que no supera la linea base del WT.

La regla es estricta: `fitness > linea_base + 1e-6`. Estas prueban el gate en
`disenar_cepa_ia` y `analisis_integral` con `Prompt` parcheado y el GA sustituido por un
resultado fijo (así la prueba es rapida y determinista).
Tambien comprueban que `main` pide medio/curacion y los pasa a `configurar_ambiente`.
"""
import pytest

import metabo_engineer as me


class _FakePrompt:
    responses = []

    @classmethod
    def ask(cls, *args, **kwargs):
        if not cls.responses:
            raise AssertionError("Prompt inesperado: la secuencia de la CLI cambio")
        return cls.responses.pop(0)


class _FakeIntPrompt(_FakePrompt):
    @classmethod
    def ask(cls, *args, **kwargs):
        return int(super().ask(*args, **kwargs))


def _resultado(fitness, linea_base, genes=("g1",)):
    return {"genes_busqueda": list(genes), "genes_minimos": list(genes),
            "fitness": fitness, "fitness_busqueda": fitness,
            "linea_base": linea_base, "mu_min": 0.0, "evaluaciones_unicas": 1}


def _preparar(monkeypatch, res):
    _FakePrompt.responses = ["EX_succ_e", 5, 12, 4]
    monkeypatch.setattr(me, "Prompt", _FakePrompt)
    monkeypatch.setattr(me, "IntPrompt", _FakeIntPrompt)
    monkeypatch.setattr(me, "buscar_diseno", lambda *args, **kwargs: res)
    monkeypatch.setattr(me, "analisis_profundo", lambda *args, **kwargs: None)
    monkeypatch.setattr(me, "_exportar_resultado_json", lambda *args, **kwargs: None)
    monkeypatch.setattr(me, "REPORTE_DISPONIBLE", False)
    monkeypatch.setattr(me, "MAPA_DISPONIBLE", False)
    monkeypatch.setattr(me, "_taxon_uniprot", lambda modelo_id: "83333")
    monkeypatch.setattr(me, "traducir_gen_uniprot", lambda gen, org: (gen, "mock"))


@pytest.mark.parametrize("funcion", [me.disenar_cepa_ia, me.analisis_integral])
@pytest.mark.parametrize("fitness,linea_base", [
    (5.0, 5.0),                 # igual a la linea base
    (5.0 - 1e-3, 5.0),           # por debajo
    (5.0 + 1e-6, 5.0),           # exactamente en el limite: la desigualdad es estricta
])
def test_no_anuncia_exito_si_no_supera_linea_base(funcion, fitness, linea_base, monkeypatch, modelo_textbook, capsys):
    res = _resultado(fitness, linea_base)
    _preparar(monkeypatch, res)

    mejor = funcion(modelo_textbook, "E. coli", "textbook", seed=1)
    out = capsys.readouterr().out

    assert "no supera la linea base" in out
    assert "completado" not in out
    assert mejor["exito"] is False


@pytest.mark.parametrize("funcion", [me.disenar_cepa_ia, me.analisis_integral])
def test_anuncia_exito_si_supera_linea_base(funcion, monkeypatch, modelo_textbook, capsys):
    res = _resultado(5.001, 5.0)
    _preparar(monkeypatch, res)

    mejor = funcion(modelo_textbook, "E. coli", "textbook", seed=1)
    out = capsys.readouterr().out

    assert "completado" in out
    assert "no supera la linea base" not in out
    assert mejor["exito"] is True


def test_main_pasa_medio_y_curacion_a_configurar_ambiente(monkeypatch, modelo_textbook):
    visto = {}

    class _Prompt(_FakePrompt):
        responses = ["2", "anaerobio", "", "MIN", "CURA", "8"]

    monkeypatch.setattr(me, "Prompt", _Prompt)
    monkeypatch.setattr(me, "setup_logger", lambda: None)
    monkeypatch.setattr(me, "_sincronizar_indice", lambda: None)
    monkeypatch.setattr(me, "listar_modelos_cacheados", lambda: {})
    monkeypatch.setattr(me, "cargar_modelo_universal", lambda modelo_id: (modelo_textbook, "OK"))
    monkeypatch.setattr(me, "listar_medios", lambda modelo_id: ["MIN"])
    monkeypatch.setattr(me, "obtener_medio", lambda modelo_id, nombre=None: ("MIN", {"EX_o2_e": (0.0, 0.0)}))
    monkeypatch.setattr(me, "listar_curaciones", lambda modelo_id: ["CURA"])
    monkeypatch.setattr(me, "obtener_curacion", lambda modelo_id, nombre=None: ("CURA", {"EX_o2_e": (1.0, 2.0)}))

    def _config(modelo, ambiente, medio=None, nombre_medio=None, curacion=None, nombre_curacion=None):
        visto.update(ambiente=ambiente, medio=medio, nombre_medio=nombre_medio,
                     curacion=curacion, nombre_curacion=nombre_curacion)
        return modelo

    monkeypatch.setattr(me, "configurar_ambiente", _config)
    me.main()

    assert visto == {
        "ambiente": "anaerobio",
        "medio": {"EX_o2_e": (0.0, 0.0)},
        "nombre_medio": "MIN",
        "curacion": {"EX_o2_e": (1.0, 2.0)},
        "nombre_curacion": "CURA",
    }