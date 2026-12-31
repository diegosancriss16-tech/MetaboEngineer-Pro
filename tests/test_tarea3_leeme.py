"""LEEME.md distingue las corridas finales de las obsoletas."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEEME = (ROOT / "resultados" / "obsoletos" / "LEEME.md").read_text(encoding="utf-8")

FINALES = ("213623", "220106", "222131")
OBSOLETOS = ("162630", "165931", "172402")


def _intro():
    return LEEME.split("## Corridas obsoletas")[0]


def _seccion_obsoletas():
    return LEEME.split("## Corridas obsoletas")[1].split("## Por qué quedaron")[0]


def _linea_con(corrida, texto):
    coincidencias = [
        linea for linea in texto.splitlines()
        if f"comparacion_20261230_{corrida}" in linea
    ]
    assert coincidencias, f"Falta la corrida comparacion_20261230_{corrida}"
    return coincidencias[0]


def test_leeme_identifica_las_corridas_finales():
    intro = _intro()
    for corrida in FINALES:
        linea = _linea_con(corrida, intro)
        assert ".json" in linea and ".md" in linea
    for corrida in OBSOLETOS:
        assert f"comparacion_20261230_{corrida}" not in intro


def test_leeme_incluye_las_corridas_obsoletas_y_sus_reemplazos():
    seccion = _seccion_obsoletas()
    reemplazos = {
        "162630": "213623",
        "165931": "220106",
        "172402": "222131",
    }
    for corrida, reemplazo in reemplazos.items():
        linea = _linea_con(corrida, seccion)
        assert ".json" in linea and ".md" in linea
        assert f"comparacion_20261230_{reemplazo}" in seccion