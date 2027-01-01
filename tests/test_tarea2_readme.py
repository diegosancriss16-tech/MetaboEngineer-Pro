"""La seccion de comparacion del README debe usar solo las corridas finales.

Los JSON de 20261231_221327 (textbook), _225855 (iCN900) y _232503 (iML1515)
son la unica fuente permitida para las tablas y las lecturas. Este test falla
si el README conserva valores o corridas obsoletas.
"""
import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
COMPARAS = ROOT / "resultados" / "comparacion_herramientas"
README = (ROOT / "README.md").read_text(encoding="utf-8")

CORRAS_FINALES = {
    "textbook": COMPARAS / "comparacion_20261231_221327.json",
    "icn900": COMPARAS / "comparacion_20261231_225855.json",
    "iml1515": COMPARAS / "comparacion_20261231_232503.json",
}

ENCABEZADO_TABLA = "| Escenario / Medio | Herramienta |"


def _entradas(ruta):
    datos = json.loads(ruta.read_text(encoding="utf-8"))
    assert isinstance(datos, list), f"Esperaba una lista en {ruta.name}"
    return datos


def _seccion(titulo):
    """Extrae una seccion hasta el siguiente encabezado de nivel 2 o 3."""
    inicio = README.index(titulo)
    resto = README[inicio:]
    match = re.search(r"\n(?:##|###) ", resto[1:])
    fin = inicio + 1 + match.start() if match else len(README)
    return README[inicio:fin]


def _filas_tabla(seccion):
    lineas = seccion.splitlines()
    indice = next(
        i for i, linea in enumerate(lineas)
        if linea.strip().startswith("|") and "Herramienta" in linea and "Tiempo (s)" in linea
    )
    encabezados = [c.strip() for c in lineas[indice].strip().strip("|").split("|")]
    filas = []
    for linea in lineas[indice + 2:]:
        if not linea.strip().startswith("|"):
            break
        celdas = [c.strip() for c in linea.strip().strip("|").split("|")]
        filas.append(dict(zip(encabezados, celdas)))
    return filas


def _numero(celda):
    celda = celda.strip()
    if celda in {"-", "", "None"}:
        return None
    return float(celda)


def _texto(valor):
    """Formatea un numero del JSON para buscarlo en la lectura textual."""
    if valor is None:
        return "-"
    return str(float(valor))


def _columna_escenario(fila):
    return fila.get("Escenario / Medio") or fila.get("Medio / Curación")


def _validar_fila(fila, entrada, escenario):
    etiqueta = f"{escenario} / {entrada['herramienta']}"
    assert _columna_escenario(fila) == entrada["escenario_medio"], (
        f"{etiqueta}: escenario de tabla {_columna_escenario(fila)!r} != "
        f"{entrada['escenario_medio']!r}"
    )
    assert fila["Herramienta"] == entrada["herramienta"], etiqueta

    assert int(_numero(fila["Diseños evaluados"])) == entrada["disenos_evaluados"], etiqueta
    assert _numero(fila["Tasa > base (criterio A)"]) == entrada["tasa_mayor_base"], etiqueta
    assert _numero(fila["Tasa > base (criterio B)"]) == entrada["tasa_mayor_base_b"], etiqueta
    assert _numero(fila["Dep. reversibilidad (%)"]) == entrada["dep_reversibilidad"], etiqueta
    assert _numero(fila["Artefacto probable (%)"]) == entrada["artefacto_probable"], etiqueta

    # -1000000.0 es el centinela de "no evaluable" del JSON; la tabla lo muestra como "-".
    esperado_a = None if entrada["mejor_produccion"] == -1000000.0 else entrada["mejor_produccion"]
    assert _numero(fila["Producción garantizada (criterio A)"]) == esperado_a, etiqueta
    assert _numero(fila["Producción máxima (criterio B)"]) == entrada["mejor_produccion_b"], etiqueta
    assert _numero(fila["Techo"]) == entrada["techo"], etiqueta
    assert _numero(fila["% del techo"]) == entrada["porcentaje_techo"], etiqueta
    assert _numero(fila["Reproducibilidad"]) == entrada["reproducibilidad"], etiqueta
    assert _numero(fila["Tiempo (s)"]) == entrada["tiempo_s"], etiqueta
    assert fila["Estado / Notas"] == entrada["estado_notas"], etiqueta


@pytest.mark.parametrize("clave", list(CORRAS_FINALES))
def test_tablas_lecturas_usan_solo_la_corrida_final(clave):
    entrada_json = _entradas(CORRAS_FINALES[clave])
    titulos = {
        "textbook": "### textbook / anaerobio",
        "icn900": "### iCN900 (cdmm_like y mdm, acetato)",
        "iml1515": "### iML1515 / anaerobio (succinato)",
    }
    seccion = _seccion(titulos[clave])
    filas = _filas_tabla(seccion)
    assert len(filas) == len(entrada_json), (
        f"{clave}: la tabla tiene {len(filas)} filas y el JSON {len(entrada_json)} entradas"
    )

    por_clave = {(_columna_escenario(f), f["Herramienta"]): f for f in filas}
    assert len(por_clave) == len(filas), f"{clave}: filas duplicadas en la tabla"

    for entrada in entrada_json:
        clave_fila = (entrada["escenario_medio"], entrada["herramienta"])
        assert clave_fila in por_clave, f"{clave}: falta la fila {clave_fila}"
        _validar_fila(por_clave[clave_fila], entrada, clave)

    # La lectura textual debe estar presente y no citar corridas obsoletas.
    lectura = next(
        (linea for linea in seccion.splitlines()
         if linea.startswith("**Lectura") or linea.startswith("**Diagnóstico")),
        None,
    )
    assert lectura is not None, f"{clave}: falta el parrafo de lectura"
    for obsoleto in ("162630", "165931", "172402", "151833", "153607", "160619", "205932", "212307", "214131"):
        assert obsoleto not in lectura, f"{clave}: la lectura cita la corrida obsoleta {obsoleto}"

    # Tiempos y porcentajes del techo de MetaboEngineer-Pro deben coincidir con la tabla/JSON.
    for entrada in entrada_json:
        if entrada["herramienta"] != "MetaboEngineer-Pro":
            continue
        assert _texto(entrada["tiempo_s"]) in lectura, (
            f"{clave}: el texto no incluye el tiempo {entrada['tiempo_s']} de MetaboEngineer-Pro"
        )
        assert _texto(entrada["porcentaje_techo"]) in lectura, (
            f"{clave}: el texto no incluye el porcentaje del techo "
            f"{entrada['porcentaje_techo']} de MetaboEngineer-Pro"
        )