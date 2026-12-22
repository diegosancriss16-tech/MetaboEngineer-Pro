# -*- coding: utf-8 -*-
"""Definiciones EXPLICITAS de medio de cultivo, por modelo.

Principio: la herramienta nunca decide el medio por su cuenta. Si un modelo necesita
un medio distinto al que trae su archivo SBML, se declara aqui, queda versionado en git
y se imprime en cada ejecucion (para poder reportarlo en un articulo).

Semantica: un medio es un diccionario {id_intercambio: cota_inferior}. Solo se
sobrescriben los intercambios listados; el resto conserva las cotas del archivo SBML.
Los IDs se validan contra el modelo: un ID inexistente es un error, no se ignora.
"""

MEDIOS = {
    "iCN900": {
        "defecto": "glucosa_definido",
        "medios": {
            "glucosa_definido": {
                # PROVISIONAL: reproduce mu = 0.0812 h-1 (el valor de la auditoria previa).
                # El autor debe confirmar que sea el medio biologicamente adecuado para C. difficile.
                # El modelo BiGG trae aminoacidos a -1 y sales a -1000, pero sin fuente de
                # carbono (glucosa) ni nitrogeno (NH4): por eso crece 0.0 "tal cual".
                "descripcion": "Glucosa + amonio + glicina (10 mmol/gDW/h); resto segun el SBML.",
                "limites": {
                    "EX_glc__D_e": -10.0,
                    "EX_nh4_e": -10.0,
                    "EX_gly_e": -10.0,
                },
            },
        },
    },
}


def _normalizar_id(modelo_id):
    base = str(modelo_id or "").strip().replace("\\", "/").split("/")[-1]
    return base[:-4] if base.lower().endswith(".xml") else base


def listar_medios(modelo_id):
    """Nombres de los medios definidos para el modelo (lista vacia si no hay)."""
    entrada = MEDIOS.get(_normalizar_id(modelo_id))
    return sorted(entrada["medios"]) if entrada else []


def obtener_medio(modelo_id, nombre=None):
    """Devuelve (nombre_medio, limites). (None, None) = usar el medio del archivo SBML."""
    base = _normalizar_id(modelo_id)
    entrada = MEDIOS.get(base)
    if entrada is None:
        if nombre:
            raise ValueError(f"No hay medios definidos para '{base}' en medios.py (se pidio '{nombre}').")
        return None, None
    nombre = nombre or entrada["defecto"]
    if nombre not in entrada["medios"]:
        raise ValueError(f"Medio '{nombre}' no definido para '{base}'. Disponibles: {', '.join(sorted(entrada['medios']))}.")
    return nombre, dict(entrada["medios"][nombre]["limites"])
