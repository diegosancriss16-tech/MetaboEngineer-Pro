# -*- coding: utf-8 -*-
"""Definiciones EXPLICITAS de medio de cultivo, por modelo.

Principio: la herramienta nunca decide el medio por su cuenta. Si un modelo necesita
un medio distinto al que trae su archivo SBML, se declara aqui, queda versionado en git
y se imprime en cada ejecucion (para poder reportarlo en un articulo).

Semantica: un medio es un diccionario {id_intercambio: cota_inferior}. Solo se
sobrescriben los intercambios listados; el resto conserva las cotas del archivo SBML.
Los IDs se validan contra el modelo: un ID inexistente es un error, no se ignora.
"""

from pathlib import Path

import difflib

_AA_ABUNDANTES = {f"EX_{a}_e": -10.0 for a in
                  ("pro__L", "leu__L", "val__L", "ile__L", "ala__L", "ser__L", "thr__L", "gly", "cys__L", "met__L", "trp__L", "lys__L")}

MEDIOS = {
    "iCN900": {
        "defecto": "mdm",
        "medios": {
            "mdm": {
                # Minimal Defined Medium (MDM) de C. difficile 630: glucosa + 7 aminoacidos esenciales (Cys, Met, Pro, Leu, Ile,
                # Val, Trp) + vitaminas y sales (Neumann-Schaal et al. 2015, BMC Microbiol., doi:10.1186/s12866-015-0614-2).
                # El SBML de BiGG ya trae esos 7 aminoacidos y las sales abiertos; solo faltan glucosa y amonio.
                # ASUNCION: las tasas de captacion (10 mmol/gDW/h) no estan medidas, son un parametro de modelado.
                "descripcion": "MDM: glucosa + amonio (10 mmol/gDW/h) + los 7 aminoacidos esenciales que ya trae el SBML.",
                "limites": {"EX_glc__D_e": -10.0, "EX_nh4_e": -10.0},
            },
            "cdmm_like": {
                # Aproximacion a CDMM (medio con casaminoacidos, mas rico). Sensibilidad, no es la composicion exacta.
                "descripcion": "MDM + 12 aminoacidos abundantes a 10 mmol/gDW/h (aproxima un medio con casaminoacidos).",
                "limites": {"EX_glc__D_e": -10.0, "EX_nh4_e": -10.0, **_AA_ABUNDANTES},
            },
            "aminoacidos": {
                # Sin glucosa: escenario tipo Stickland. Sensibilidad.
                "descripcion": "Solo aminoacidos (12 a 10 mmol/gDW/h) y amonio, sin glucosa.",
                "limites": {"EX_glc__D_e": 0.0, "EX_nh4_e": -10.0, **_AA_ABUNDANTES},
            },
            "glucosa_definido": {
                # LEGADO: NO es un medio de la literatura (anade glicina a 10 mmol/gDW/h). Se conserva como ancla de
                # regresion: reproduce mu = 0.0812 h-1 y los resultados publicados en esta conversacion/rama.
                "descripcion": "Legado: glucosa + amonio + glicina (10 mmol/gDW/h). No es un medio de la literatura.",
                "limites": {"EX_glc__D_e": -10.0, "EX_nh4_e": -10.0, "EX_gly_e": -10.0},
            },
        },
    },
}


# Curaciones: cotas de reacciones que se fijan ademas del medio (p. ej. declarar irreversible una hidrolisis). Son
# decisiones de MODELADO sobre el SBML: explicitas, opcionales (nunca se aplican solas) y registradas en cada resultado.
CURACIONES = {
    "iCN900": {
        "amid_irreversible": {
            # Motivo: en el modelo tal cual, AMID_1 (acetamidasa, EC 3.5.1.4: acetamida + H2O <=> acetato + NH4 + H) es reversible y
            # en el WT corre AL REVES consumiendo acetato; eso hace que eliminar CD630_27370 parezca "mejorar" la produccion de
            # acetato en cualquier medio. La sintesis de amidas a partir de acetato y amonio no es plausible fisiologicamente.
            # VERIFICADO con eQuilibrator (auditoria del 24-dic-2026, pH 7, I = 0.1 M, 1 mM): DG' de AMID_1 tal como esta escrita
            # (hidrolisis) = -35.2 kJ/mol, es decir +35.2 kJ/mol en el sentido en que corre el WT (veredicto 'desfavorable').
            "descripcion": "AMID_1 (acetamidasa) solo en sentido de hidrolisis.",
            "reacciones": {"AMID_1": (0.0, 1000.0)},
        },
    },
}


def listar_curaciones(modelo_id):
    entrada = CURACIONES.get(_normalizar_id(modelo_id))
    return sorted(entrada) if entrada else []


def obtener_curacion(modelo_id, nombre=None):
    """Devuelve (nombre, {reaccion: (lb, ub)}). (None, None) si no se pide ninguna curacion."""
    if not nombre:
        return None, None
    base = _normalizar_id(modelo_id)
    entrada = CURACIONES.get(base)
    if entrada is None:
        raise ValueError(f"No hay curaciones definidas para '{base}' en medios.py (se pidio '{nombre}').")
    if nombre not in entrada:
        raise ValueError(f"Curacion '{nombre}' no definida para '{base}'. Disponibles: {', '.join(sorted(entrada))}.")
    return nombre, {rid: tuple(b) for rid, b in entrada[nombre]["reacciones"].items()}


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


# ---------------- Medios y curaciones desde YAML editable ----------------

def _entrada_valida_yaml(entrada, tipo):
    if not isinstance(entrada, dict):
        raise ValueError(f"Cada {tipo} del YAML debe ser un mapeo, no {type(entrada).__name__}.")
    for clave in ("nombre", "descripcion", "referencia"):
        valor = entrada.get(clave)
        if valor is None or (isinstance(valor, str) and not valor.strip()):
            raise ValueError(f"Entrada '{tipo}' del YAML sin '{clave}' valido (requerido).")
    return str(entrada["nombre"]).strip(), str(entrada["descripcion"]).strip(), str(entrada["referencia"]).strip()


def _validar_limites_medio(limites, modelo=None):
    if not isinstance(limites, dict) or not limites:
        raise ValueError("'limites' debe ser un diccionario no vacio {id_intercambio: cota <= 0}.")
    if modelo is not None:
        ids_ex = {r.id for r in modelo.exchanges}
        faltan = [rid for rid in limites if rid not in ids_ex]
        if faltan:
            detalle = []
            for rid in faltan:
                sug = difflib.get_close_matches(rid, ids_ex, n=1, cutoff=0.8)
                detalle.append(rid + (f" (quisiste decir {sug[0]}?)" if sug else ""))
            raise ValueError("El medio usa intercambios que NO existen en el modelo: " + ", ".join(detalle))
    for rid, lb in limites.items():
        if isinstance(lb, bool) or not isinstance(lb, (int, float)):
            raise ValueError(f"Cota no numerica para {rid}: {lb!r}.")
        if lb > 0:
            raise ValueError(f"Cota inferior invalida para {rid}: {lb} (la captacion se expresa con valores <= 0).")


def _validar_reacciones_curacion(reacciones, modelo=None):
    if not isinstance(reacciones, dict) or not reacciones:
        raise ValueError("'reacciones' debe ser un diccionario no vacio {id_reaccion: [lb, ub]}.")
    if modelo is not None:
        ids = {r.id for r in modelo.reactions}
        faltan = [rid for rid in reacciones if rid not in ids]
        if faltan:
            detalle = []
            for rid in faltan:
                sug = difflib.get_close_matches(rid, ids, n=1, cutoff=0.8)
                detalle.append(rid + (f" (quisiste decir {sug[0]}?)" if sug else ""))
            raise ValueError("La curacion usa reacciones que NO existen en el modelo: " + ", ".join(detalle))
    for rid, bounds in reacciones.items():
        if not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
            raise ValueError(f"Cotas invalidas para {rid}: se espera [lb, ub], se obtuvo {bounds!r}.")
        lb, ub = bounds
        if isinstance(lb, bool) or isinstance(ub, bool) or not isinstance(lb, (int, float)) or not isinstance(ub, (int, float)):
            raise ValueError(f"Cotas no numericas para {rid}: {lb!r}, {ub!r}.")
        if lb > ub:
            raise ValueError(f"Cotas invalidas para {rid}: lb={lb} > ub={ub}.")


def _entradas_seccion(datos, clave):
    raw = datos.get(clave, [])
    if raw is None:
        return []
    if isinstance(raw, dict):
        return list(raw.values())
    if isinstance(raw, list):
        return raw
    raise ValueError(f"La seccion '{clave}' del YAML debe ser una lista o un mapeo.")


def cargar_configuracion_yaml(ruta_yaml, modelo=None):
    """Carga medios y curaciones de un archivo YAML y valida su esquema.

    Formato esperado (ver config/medios_personalizados.yaml):

        version: 1
        medios:
          - nombre: mdm_personalizado
            descripcion: "Texto libre que describe el medio."
            referencia: "Citacion bibliografica o fuente de los datos."
            limites:
              EX_glc__D_e: -10.0
              EX_nh4_e: -10.0
        curaciones:
          - nombre: amid_irreversible
            descripcion: "Texto libre que describe la curacion."
            referencia: "Citacion bibliografica o fuente de la decision de modelado."
            reacciones:
              AMID_1: [0.0, 1000.0]

    Reglas de validacion:
      - nombre, descripcion y referencia (bibliografica) son obligatorios en cada entrada.
      - los limites de medio son cotas de captacion (<= 0); una cota positiva se rechaza.
      - en las curaciones, lb <= ub; una cota invertida se rechaza.
      - si se pasa `modelo`, los IDs de intercambio (medios) y de reaccion (curaciones)
        deben existir en el modelo: un ID inexistente es un error con sugerencia.

    Devuelve {"medios": {nombre: {"descripcion", "referencia", "limites"}},
              "curaciones": {nombre: {"descripcion", "referencia", "reacciones"}},
              "archivo": ruta}.
    """
    try:
        import yaml
    except ImportError as e:
        raise RuntimeError("pyyaml no esta instalado: instale pyyaml>=6.0 (pip install pyyaml>=6.0).") from e

    ruta = Path(ruta_yaml)
    if not ruta.is_file():
        raise FileNotFoundError(f"No se encontro el archivo de configuracion YAML: {ruta}")
    with open(ruta, "r", encoding="utf-8") as f:
        datos = yaml.safe_load(f) or {}
    if not isinstance(datos, dict):
        raise ValueError(f"El YAML '{ruta}' debe contener un mapeo en el nivel raiz, no {type(datos).__name__}.")

    resultado = {"medios": {}, "curaciones": {}, "archivo": str(ruta)}

    for entrada in _entradas_seccion(datos, "medios"):
        nombre, descripcion, referencia = _entrada_valida_yaml(entrada, "medio")
        limites = entrada.get("limites")
        if limites is None:
            raise ValueError(f"Medio '{nombre}' sin 'limites' en el YAML.")
        _validar_limites_medio(limites, modelo)
        resultado["medios"][nombre] = {
            "descripcion": descripcion,
            "referencia": referencia,
            "limites": {str(k): float(v) for k, v in limites.items()},
        }

    for entrada in _entradas_seccion(datos, "curaciones"):
        nombre, descripcion, referencia = _entrada_valida_yaml(entrada, "curacion")
        reacciones = entrada.get("reacciones")
        if reacciones is None:
            raise ValueError(f"Curacion '{nombre}' sin 'reacciones' en el YAML.")
        _validar_reacciones_curacion(reacciones, modelo)
        resultado["curaciones"][nombre] = {
            "descripcion": descripcion,
            "referencia": referencia,
            "reacciones": {str(k): (float(v[0]), float(v[1])) for k, v in reacciones.items()},
        }

    return resultado
