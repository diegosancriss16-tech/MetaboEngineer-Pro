"""LEEME.md distingue las corridas finales vigentes de las obsoletas."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMPARAS = ROOT / "resultados" / "comparacion_herramientas"
OBSOLETOS_DIR = ROOT / "resultados" / "obsoletos"
LEEME = (OBSOLETOS_DIR / "LEEME.md").read_text(encoding="utf-8")

FINALES = ("205932", "212307", "214131")
FINALES_ANTERIORES = ("213623", "220106", "222131")
OBSOLETOS = ("162630", "165931", "172402")


def _intro():
    return LEEME.split("## Corridas obsoletas")[0]


def _seccion_obsoletas():
    return LEEME.split("## Corridas obsoletas")[1].split("## Por qué quedaron")[0]


def _linea_con(corrida, texto, prefijo="20261230"):
    coincidencias = [
        linea for linea in texto.splitlines()
        if f"comparacion_{prefijo}_{corrida}" in linea
    ]
    assert coincidencias, f"Falta la corrida comparacion_{prefijo}_{corrida}"
    return coincidencias[0]


def test_corridas_finales_vigentes_existen_en_comparacion():
    for corrida in FINALES:
        assert (COMPARAS / f"comparacion_20261231_{corrida}.json").is_file()
        assert not (OBSOLETOS_DIR / f"comparacion_20261231_{corrida}.json").exists()


def test_corridas_finales_anteriores_estan_en_obsoletos():
    for corrida in FINALES_ANTERIORES:
        assert (OBSOLETOS_DIR / f"comparacion_20261230_{corrida}.json").is_file()
        assert not (COMPARAS / f"comparacion_20261230_{corrida}.json").exists()


def test_leeme_documenta_las_corridas_anteriores_y_no_las_obsoletas():
    intro = _intro()
    for corrida in FINALES_ANTERIORES:
        assert f"comparacion_20261230_{corrida}" in intro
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