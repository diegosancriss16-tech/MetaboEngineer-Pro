import math

import pytest
import metabo_engineer as me

class TestEvaluarBacteria:
    def test_evaluar_lista_vacia_lanza_error(self, modelo_textbook, gen_biomasa_textbook):
        """Una lista vacía debe lanzar ValueError explícito."""
        with pytest.raises(ValueError):
            me.evaluar_bacteria(modelo_textbook, [], "EX_succ_e", gen_biomasa_textbook)

    def test_evaluar_gen_inexistente_lanza_error(self, modelo_textbook, gen_biomasa_textbook):
        """Un gen que no existe en el modelo debe lanzar ValueError."""
        with pytest.raises(ValueError):
            me.evaluar_bacteria(modelo_textbook, ["gen_falso_123"], "EX_succ_e", gen_biomasa_textbook)

    def test_evaluar_knockout_extremo_no_crashea(self, modelo_textbook, gen_biomasa_textbook):
        """Bloquear 20 genes válidos no debe crashear; devuelve -1e6 (letal) o >= 0."""
        todos_los_genes = [g.id for g in modelo_textbook.genes[:20]]
        fitness = me.evaluar_bacteria(modelo_textbook, todos_los_genes, "EX_succ_e", gen_biomasa_textbook)
        assert fitness == -1e6 or fitness >= 0.0


def test_escaneo_parejas_poda_ninguna_textbook(modelo_textbook, gen_biomasa_textbook):
    """Con poda='ninguna' el escaneo usa todos los genes no esenciales (C(n,2))."""
    m = me.configurar_ambiente(modelo_textbook.copy(), "anaerobio")
    m.reactions.get_by_id("EX_lac__D_e").bounds = (0, 1000)
    n = len(me.obtener_genes_no_esenciales(m, gen_biomasa_textbook))

    res = me.escanear_parejas_completas(
        m, "EX_lac__D_e", gen_biomasa=gen_biomasa_textbook,
        poda="ninguna", max_combinaciones=10**6,
    )

    assert res["criterio_poda"] == "ninguna"
    assert res["pool_tamano"] == n
    assert res["genes_descartados"] == 0
    assert res["evaluadas"] == math.comb(n, 2)
    assert res["evaluadas"] == res["pool_tamano"] * (res["pool_tamano"] - 1) / 2

    encontrada = any(
        sorted(pareja["genes"]) == ["b0351", "b1241"]
        for clave in ("parejas", "top10")
        for pareja in res.get(clave, [])
    ) or (
        res.get("mejor_pareja") is not None
        and sorted(res["mejor_pareja"]["genes"]) == ["b0351", "b1241"]
    )
    assert encontrada, "La pareja b1241+b0351 no aparece en el ranking del escaneo completo"


def test_escaneo_parejas_poda_activos_textbook(modelo_textbook, gen_biomasa_textbook):
    """Con poda='activos' el resultado declara el pool y los genes descartados."""
    m = me.configurar_ambiente(modelo_textbook.copy(), "anaerobio")
    m.reactions.get_by_id("EX_lac__D_e").bounds = (0, 1000)
    n_no_esenciales = len(me.obtener_genes_no_esenciales(m, gen_biomasa_textbook))

    res = me.escanear_parejas_completas(
        m, "EX_lac__D_e", gen_biomasa=gen_biomasa_textbook,
        poda="activos", max_combinaciones=10**6,
    )

    assert res["criterio_poda"] == "activos"
    assert res["pool_tamano"] < n_no_esenciales
    assert res["genes_descartados"] == n_no_esenciales - res["pool_tamano"]
    assert res["evaluadas"] == math.comb(res["pool_tamano"], 2)


def test_escaneo_parejas_max_5000_lanza_error(modelo_textbook, gen_biomasa_textbook):
    """El tope por defecto es 5000 combinaciones y debe ser un ValueError claro."""
    m = me.configurar_ambiente(modelo_textbook.copy(), "anaerobio")
    m.reactions.get_by_id("EX_lac__D_e").bounds = (0, 1000)
    with pytest.raises(ValueError, match="max_combinaciones"):
        me.escanear_parejas_completas(
            m, "EX_lac__D_e", gen_biomasa=gen_biomasa_textbook,
            poda="ninguna", max_combinaciones=5000,
        )


def test_escaneo_parejas_poda_invalida_lanza_error(modelo_textbook, gen_biomasa_textbook):
    """Una poda desconocida no debe silenciosamente usar el pool completo."""
    m = me.configurar_ambiente(modelo_textbook.copy(), "anaerobio")
    m.reactions.get_by_id("EX_lac__D_e").bounds = (0, 1000)
    with pytest.raises(ValueError, match="poda"):
        me.escanear_parejas_completas(
            m, "EX_lac__D_e", gen_biomasa=gen_biomasa_textbook,
            poda="todas", max_combinaciones=10**6,
        )