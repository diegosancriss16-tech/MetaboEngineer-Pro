import pytest
from unittest.mock import MagicMock
import metabo_engineer as me

# --- FIX PARA test_core.py (Knockout extremo y ValueError) ---
def test_evaluar_knockout_extremo_no_crashea():
    # Ahora esperamos un ValueError si la lista está vacía
    with pytest.raises(ValueError):
        me.evaluar_bacteria(MagicMock(), [], "EX_succ_e", "biomass")

def test_evaluar_gen_inexistente():
    # Ahora esperamos un ValueError si el gen no existe
    m = MagicMock()
    m.genes.__contains__.return_value = False
    with pytest.raises(ValueError):
        me.evaluar_bacteria(m, ["gen_falso"], "EX_succ_e", "biomass")

# --- FIX PARA test_cache.py (Parámetro _cache) ---
def test_reproducibilidad_con_cache():
    # Aseguramos que las funciones acepten el parámetro _cache
    m = MagicMock()
    # Simulamos que la validación pasa
    m.reactions.__contains__.return_value = True
    m.genes.__contains__.return_value = True
    
    # El mock de optimize debe devolver un objeto con .status y .objective_value
    mock_sol = MagicMock()
    mock_sol.status = 'optimal'
    mock_sol.objective_value = 1.5
    m.optimize.return_value = mock_sol
    m.slim_optimize.return_value = 1.0
    
    # Pasamos _cache={} y verificamos que no lance TypeError
    resultado = me.evaluar_bacteria(m, ["gen1"], "EX_succ_e", "biomass", _cache={})
    assert isinstance(resultado, float)


# --- FIX B3 (Paso 2.7): optknock_exacto con tope k<=3 y tope de combinaciones ---
def test_optknock_exacto_k4_con_300_genes_lanza_value_error_inmediato(modelo_textbook, monkeypatch):
    import time

    monkeypatch.setattr(me.Prompt, "ask", classmethod(lambda cls, *a, **k: "EX_succ_e"))
    monkeypatch.setattr(me.IntPrompt, "ask", classmethod(lambda cls, *a, **k: 4))
    monkeypatch.setattr(me.console, "print", lambda *a, **k: None)

    t0 = time.perf_counter()
    with pytest.raises(ValueError, match="k=4"):
        me.optknock_exacto(modelo_textbook, "E. coli", "textbook", seed=1)
    assert time.perf_counter() - t0 < 1.0  # inmediato, sin evaluar combinaciones


def test_optknock_exacto_demasiadas_combinaciones_lanza_value_error(modelo_textbook, monkeypatch):
    monkeypatch.setattr(me.Prompt, "ask", classmethod(lambda cls, *a, **k: "EX_succ_e"))
    monkeypatch.setattr(me.IntPrompt, "ask", classmethod(lambda cls, *a, **k: 2))
    monkeypatch.setattr(me.console, "print", lambda *a, **k: None)
    monkeypatch.setattr(me.math, "comb", lambda n, k: 3_000_000)

    with pytest.raises(ValueError, match="2_000_000"):
        me.optknock_exacto(modelo_textbook, "E. coli", "textbook", seed=1)
