"""El GA debe ser reproducible aunque otras librerias consuman el `random` global
(optlang/uuid.uuid1 lo hace en Python <= 3.12)."""

import random
import uuid

import pytest

import metabo_engineer as me

POOL = [f"g{i}" for i in range(60)]


def _fitness_determinista(genes):
    return float(sum(int(g[1:]) for g in genes) % 17)


def _correr(semilla, contaminar):
    random.seed(semilla)

    def fitness(genes):
        if contaminar:
            random.getrandbits(14)      # lo que hace uuid.uuid1() en Python <= 3.12
            uuid.uuid1()
            random.random()
        return _fitness_determinista(genes)

    return me._evolucionar(POOL, 3, 4, 12, fitness, crossover_split=2)


def test_misma_semilla_mismo_resultado():
    assert _correr(42, False) == _correr(42, False)


def test_resultado_inmune_al_consumo_del_random_global():
    limpio, contaminado = _correr(42, False), _correr(42, True)
    assert limpio["genes"] == contaminado["genes"]
    assert limpio["fitness"] == contaminado["fitness"]


def test_semillas_distintas_dan_busquedas_distintas():
    visto = {tuple(_correr(s, False)["genes"]) for s in range(8)}
    assert len(visto) > 1


def test_rng_explicito_tiene_prioridad_sobre_el_global():
    random.seed(1)
    a = me._evolucionar(POOL, 3, 3, 10, _fitness_determinista, rng=random.Random(99))
    random.seed(2)
    b = me._evolucionar(POOL, 3, 3, 10, _fitness_determinista, rng=random.Random(99))
    assert a == b


# ---------- Paso 3.2 (B1): mejoras del cruce y evaluaciones unicas ----------
def test_evolucionar_k2_hijo_difiere_de_ambos_padres():
    """Con k=2, crossover_split por defecto es max(1, 2//2)=1, por lo que el hijo mezcla genes de ambos padres."""
    pool = ["g0", "g1", "g2", "g3"]

    def fitness(genes):
        s = frozenset(genes)
        if s == frozenset(["g0", "g3"]) or s == frozenset(["g1", "g2"]):
            return 100.0      # combinaciones mixtas: solo se logran con cruce que mezcla
        return 0.0

    rng = random.Random(12345)
    mejor = me._evolucionar(pool, 2, 20, 50, fitness, rng=rng)

    genes_mejor = frozenset(mejor["genes"])
    assert genes_mejor in (frozenset(["g0", "g3"]), frozenset(["g1", "g2"])), (
        f"El mejor no es una mezcla de padres: {mejor['genes']} (fitness={mejor['fitness']})"
    )
    assert "evaluaciones_unicas" in mejor
    assert mejor["evaluaciones_unicas"] >= 1


def test_textbook_evaluaciones_unicas_ge_100(modelo_textbook):
    """En textbook (k=3, poblacion 20, 10 generaciones) evaluaciones_unicas pasa de ~35 a >= 100."""
    m = modelo_textbook.copy()
    m.reactions.get_by_id("EX_succ_e").bounds = (0, 1000.0)
    rng = random.Random(42)
    res = me.buscar_diseno(m, "EX_succ_e", 3, 10, 20, rng)
    assert res["evaluaciones_unicas"] >= 100, (
        f"evaluaciones_unicas = {res['evaluaciones_unicas']} < 100"
    )
