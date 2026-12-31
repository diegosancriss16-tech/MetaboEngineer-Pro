from pathlib import Path

import metabo_engineer as me

RAIZ = Path(__file__).resolve().parent.parent


def _fuente():
    return (RAIZ / "metabo_engineer.py").read_text(encoding="utf-8")


def test_funciones_de_sensibilidad_y_preflight_van_antes_del_guarda():
    """analizar_sensibilidad y preflight_modelo no pueden quedar tras el bloque __main__."""
    fuente = _fuente()
    linea_guarda = fuente.index('if __name__ == "__main__":')
    for nombre in ("analizar_sensibilidad", "preflight_modelo"):
        linea_funcion = fuente.index(f"def {nombre}(")
        assert linea_funcion < linea_guarda, f"{nombre} debe definirse antes del bloque __main__"
    assert "_detectar_biomasa" not in fuente


def test_module_importa_y_define_funciones():
    """El movimiento no debe romper la API publica del modulo."""
    assert callable(me.analizar_sensibilidad)
    assert callable(me.preflight_modelo)