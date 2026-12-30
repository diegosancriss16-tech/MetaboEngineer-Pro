# -*- coding: utf-8 -*-
"""
MetaboEngineer Pro v0.3.0
[FIX-1] Hash del caché ahora incluye umbral de letalidad y versión del código.
[FIX-2] RNG aislado + pool_genes ordenado (sorted). La reproducibilidad exacta
        está garantizada dentro de la misma combinación de versiones (Python,
        COBRApy, numpy, scipy, swiglpk, GLPK).
[FIX-3] Renombrado optknock_exacto (ya no dice MILP).
[FIX-4] Termodinámica evalúa el sentido del flujo (viable si dg * flujo < 0).
[FIX-5] Alias optknock_exacto_milp restaurado (compatibilidad) y textos honestos.
"""

from cobra import Reaction, Metabolite
from cobra.io import load_model, read_sbml_model, write_sbml_model
from cobra.flux_analysis import flux_variability_analysis as fva, single_gene_deletion
from cobra.flux_analysis import pfba as _pfba, moma as _moma
import random
import os
import requests
import time
import re
import json
import hashlib
import platform
import logging
import pandas as pd
import itertools
import math
import difflib
from datetime import datetime
from pathlib import Path
from rich.console import Console
from rich.table import Table
from rich.prompt import Prompt, IntPrompt
from rich.progress import track
from rich.panel import Panel

from organismos import get_organism_id, taxon_conocido
from medios import obtener_medio, obtener_curacion, listar_curaciones, listar_medios

console = Console()

__version__ = "0.3.0"

FRACCION_CRECIMIENTO_MIN = 0.10   # umbral del pool de candidatos del GA: ningun gen que reduzca el crecimiento por debajo del 10% de mu(WT) entra al pool de candidatos
FRACCION_LETAL_KEIO = 0.05        # umbral de esencialidad para comparaciones con Keio y la auditoria: un gen es letal si mu(KO) < 5% de mu(WT). Independiente del pool del GA (que usa FRACCION_CRECIMIENTO_MIN).
UMBRAL_ACTIVO = 0.01
UMBRAL_WT_VIABLE = 1e-6   # mu minimo para considerar que el organismo silvestre "crece"

# Excepciones del solver que se esperan (infactibilidad numerica, fallo de convergencia...).
# Cualquier otra excepcion no se captura: debe propagar.
EXCEPCIONES_SOLVER = (RuntimeError,)

CACHE_SCHEMA = 2


class ModeloNoViableError(RuntimeError):
    """El organismo silvestre (WT) no crece en el ambiente/medio configurado."""

MAPA_DISPONIBLE = False
try:
    from visualizador_universal import generar_mapa_universal
    MAPA_DISPONIBLE = True
except ImportError:
    console.print("[yellow]WARN: pyvis no esta disponible; el mapa metabolico quedo desactivado.[/yellow]")

TERMODINAMICA_DISPONIBLE = False
try:
    from modulo_termodinamica_v2 import analizar_termodinamica_universal
    TERMODINAMICA_DISPONIBLE = True
except ImportError:
    console.print("[yellow]WARN: equilibrator-api no esta disponible; la termodinamica quedo desactivada.[/yellow]")

REPORTE_DISPONIBLE = False
try:
    from reporte_investigador import generar_documento_markdown
    REPORTE_DISPONIBLE = True
except ImportError:
    console.print("[yellow]WARN: reporte_investigador no esta disponible; el reporte markdown quedo desactivado.[/yellow]")

ORGANISMOS = {
    "1": {"nombre": "E. coli (core)", "id": "textbook"},
    "2": {"nombre": "E. coli (completo, MG1655)", "id": "iML1515"},
    "3": {"nombre": "Saccharomyces cerevisiae (levadura)", "id": "iMM904"},
    "4": {"nombre": "Bacillus subtilis", "id": "iYO844"},
    "5": {"nombre": "Otro (ingresar ID)", "id": None}
}

DIRECTORIO_DATOS = Path(__file__).resolve().parent
_RUTA_HISTORIAL_CSV = str(DIRECTORIO_DATOS / "reportes" / "historial.csv")
_RUTA_CACHE_UNIPROT = str(DIRECTORIO_DATOS / "cache_uniprot.json")
_RUTA_INDICE = str(DIRECTORIO_DATOS / "modelos" / "_index.json")

_MODELOS_BUNDLED = {"textbook", "e_coli_core"}


def setup_logger():
    logs_dir = DIRECTORIO_DATOS / "logs"
    if not logs_dir.exists(): logs_dir.mkdir(parents=True, exist_ok=True)
    log_file = str(logs_dir / f"run_{datetime.now():%Y%m%d_%H%M%S}.log")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", handlers=[logging.FileHandler(log_file, encoding="utf-8")])
    return log_file


def preguntar_seed():
    try:
        entrada = Prompt.ask("Semilla aleatoria (Enter = aleatoria)", default="").strip()
        return int(entrada) if entrada else random.randint(0, 999999)
    except (ValueError, EOFError, KeyboardInterrupt):
        return random.randint(0, 999999)


def _asegurar_solver_funcional(modelo):
    try:
        valor = modelo.slim_optimize()
        if valor is None or pd.isna(valor):
            raise RuntimeError("La optimizacion devolvio un valor no numerico.")
        return modelo
    except Exception as e:
        console.print("[yellow]WARN[/yellow] El solver activo no puede optimizar este modelo.")
        console.print(f"       Razón: {e}")
        console.print("[yellow]WARN[/yellow] Cambiando automáticamente a GLPK...")

    try:
        modelo.solver = "glpk"
        valor = modelo.slim_optimize()
        if valor is None or pd.isna(valor):
            raise RuntimeError("GLPK devolvio un valor no numerico.")
    except Exception as e_glpk:
        raise RuntimeError(
            f"Ningun solver pudo optimizar el modelo (ultimo error: {e_glpk}). "
            "Si ambos solvers fallan, lo mas probable es que el modelo sea INFACTIBLE "
            "(p. ej. mantenimiento de ATP sin ninguna fuente de energia). "
            "Revisa el medio de cultivo y las cotas de las reacciones."
        ) from e_glpk
    return modelo


def medio_efectivo(modelo):
    """Intercambios con captacion permitida: {id: cota_inferior}. Util para reportar el medio real."""
    return {r.id: r.lower_bound for r in modelo.exchanges if r.lower_bound < 0}


def aplicar_medio(modelo, medio):
    """Fija las cotas inferiores de captacion indicadas en `medio` ({id: cota <= 0}).

    Estricto: un ID que no existe en el modelo es un error (con sugerencia), no se ignora.
    """
    ids_ex = {r.id for r in modelo.exchanges}
    faltan = [rid for rid in medio if rid not in ids_ex]
    if faltan:
        detalle = []
        for rid in faltan:
            sug = difflib.get_close_matches(rid, ids_ex, n=1, cutoff=0.8)
            detalle.append(rid + (f" (quisiste decir {sug[0]}?)" if sug else ""))
        raise ValueError("El medio usa intercambios que NO existen en el modelo: " + ", ".join(detalle))
    for rid, lb in medio.items():
        if lb > 0:
            raise ValueError(f"Cota inferior invalida para {rid}: {lb} (la captacion se expresa con valores <= 0).")
    for rid, lb in medio.items():
        modelo.reactions.get_by_id(rid).lower_bound = lb


def aplicar_curacion(modelo, curacion):
    """Fija (lb, ub) de reacciones concretas. Estricto: una reaccion inexistente o una cota invertida es un error."""
    ids = {r.id for r in modelo.reactions}
    faltan = [rid for rid in curacion if rid not in ids]
    if faltan:
        detalle = []
        for rid in faltan:
            sug = difflib.get_close_matches(rid, ids, n=1, cutoff=0.8)
            detalle.append(rid + (f" (quisiste decir {sug[0]}?)" if sug else ""))
        raise ValueError("La curacion usa reacciones que NO existen en el modelo: " + ", ".join(detalle))
    for rid, (lb, ub) in curacion.items():
        if lb > ub:
            raise ValueError(f"Cotas invalidas para {rid}: lb={lb} > ub={ub}.")
    for rid, (lb, ub) in curacion.items():
        modelo.reactions.get_by_id(rid).bounds = (lb, ub)


def configurar_ambiente(modelo, ambiente, medio=None, nombre_medio=None, curacion=None, nombre_curacion=None):
    """Devuelve una copia del modelo con oxigeno y medio configurados.

    La herramienta NO abre nutrientes por su cuenta: si el WT no crece, lanza
    ModeloNoViableError explicando como definir el medio (ver medios.py).
    """
    ambiente_limpio = str(ambiente).lower().strip()
    if ambiente_limpio not in ['aerobio', 'anaerobio']:
        raise ValueError(f"Ambiente '{ambiente}' no válido.")
    modelo_amb = modelo.copy()
    if 'EX_o2_e' in modelo_amb.reactions:
        if ambiente_limpio == 'anaerobio':
            modelo_amb.reactions.get_by_id('EX_o2_e').bounds = (0.0, 0.0)
        else:
            modelo_amb.reactions.get_by_id('EX_o2_e').bounds = (-1000.0, 1000.0)
    elif ambiente_limpio == 'anaerobio':
        console.print("[dim]INFO[/dim] El modelo no tiene EX_o2_e: es anaerobio por construccion.")
    else:
        raise ValueError("Se pidio ambiente 'aerobio', pero el modelo no tiene EX_o2_e: no se puede simular oxigeno.")
    if ambiente_limpio == 'aerobio':
        for rxn in ["EX_etoh_e", "EX_lac__D_e", "EX_for_e"]:
            if rxn in modelo_amb.reactions:
                modelo_amb.reactions.get_by_id(rxn).bounds = (0.0, 0.0)

    if medio:
        aplicar_medio(modelo_amb, medio)
        console.print(f"[cyan]INFO[/cyan] Medio '{nombre_medio or 'personalizado'}' aplicado ({len(medio)} intercambios).")

    if curacion:
        aplicar_curacion(modelo_amb, curacion)
        console.print(f"[cyan]INFO[/cyan] Curacion '{nombre_curacion or 'personalizada'}' aplicada ({len(curacion)} reacciones).")

    modelo_amb = _asegurar_solver_funcional(modelo_amb)

    mu_wt = modelo_amb.slim_optimize(error_value=0.0)
    n_fuentes = len(medio_efectivo(modelo_amb))
    if mu_wt < UMBRAL_WT_VIABLE:
        origen = f"medio '{nombre_medio}'" if nombre_medio else "medio por defecto del archivo del modelo"
        raise ModeloNoViableError(
            f"El organismo silvestre NO crece (mu = {mu_wt:.2e}) en ambiente '{ambiente_limpio}' con {origen} "
            f"({n_fuentes} intercambios con captacion). Ningun resultado posterior seria interpretable. "
            "La herramienta no abre nutrientes por su cuenta: define el medio en medios.py "
            "usando IDs de intercambio que existan en este modelo."
        )
    console.print(f"[dim]INFO[/dim] mu(WT) = {mu_wt:.4f} h-1 | intercambios con captacion: {n_fuentes}")
    return modelo_amb


_PREFIJOS_NO_BIOMASA = ("EX_", "DM_", "SK_", "sink_")


def _detectar_gen_biomasa(modelo):
    """ID de la reaccion de biomasa. Ignora demandas/sumideros (p. ej. DM_biomass_c)."""
    candidatas = [r for r in modelo.reactions
                  if "biomass" in r.id.lower() and not r.id.startswith(_PREFIJOS_NO_BIOMASA)]
    if not candidatas:
        raise ValueError("El modelo no tiene una reaccion de biomasa identificable.")
    if len(candidatas) > 1:
        objetivo = [r for r in candidatas if r.objective_coefficient != 0]
        if objetivo:
            return objetivo[0].id
    return candidatas[0].id


def crecimiento_wt(modelo, gen_biomasa):
    """mu del organismo silvestre sobre la biomasa. Lanza ModeloNoViableError si no crece."""
    with modelo:
        modelo.objective = gen_biomasa
        mu = modelo.slim_optimize(error_value=0.0)
    if mu is None or mu < UMBRAL_WT_VIABLE:
        raise ModeloNoViableError(
            f"El organismo salvaje no crece en este ambiente (biomasa = {mu}). "
            "Ningun diseno es interpretable: revisa el medio (medios.py)."
        )
    return mu


def crecimiento_minimo(modelo, gen_biomasa, fraccion=FRACCION_CRECIMIENTO_MIN):
    """Crecimiento minimo exigido a un diseno: fraccion * mu(WT). Relativo, no absoluto."""
    return fraccion * crecimiento_wt(modelo, gen_biomasa)


def linea_base_wt(modelo, gen_objetivo, gen_biomasa):
    """Produccion minima garantizada del organismo SILVESTRE (sin knockouts) a su crecimiento maximo, redondeada a 1e-6.

    Si es > 0 el WT ya produce el compuesto (p. ej. fermentacion obligada): un diseno solo cuenta como mejora si
    SUPERA esta linea base. Mismo procedimiento y redondeo que evaluar_bacteria.
    """
    with modelo:
        modelo.objective = gen_biomasa
        sol = modelo.optimize()
        if sol.status != 'optimal' or sol.objective_value is None:
            raise ModeloNoViableError(
                f"El organismo salvaje no alcanza un estado optimo de crecimiento "
                f"(estado del LP: {sol.status}): no hay linea base que medir."
            )
        mu = sol.objective_value
        if mu < UMBRAL_WT_VIABLE:
            raise ModeloNoViableError(f"El organismo salvaje no crece (biomasa = {mu}): no hay linea base que medir.")
        modelo.reactions.get_by_id(gen_biomasa).lower_bound = mu * (1 - 1e-9)
        modelo.objective = gen_objetivo
        modelo.objective_direction = 'min'
        sol_prod = modelo.optimize()
        if sol_prod.status != 'optimal' or sol_prod.objective_value is None:
            raise ModeloNoViableError(
                f"El LP de produccion minima no alcanza estado optimo (estado: {sol_prod.status}): "
                "no hay linea base que medir."
            )
        v = sol_prod.objective_value
    return round(max(0.0, v), 6)


def analisis_reversibilidad(modelo, gen_objetivo, gen_biomasa, genes, mu_min=None, umbral_persistencia=0.5, tol=1e-6):
    """Detecta disenos cuya 'mejora' se explica por quitar el flujo INVERSO de una reaccion reversible del WT.

    Para cada reaccion reversible (lb < 0 < ub) que el diseno elimina, se recalcula la linea base del WT prohibiendole el
    sentido inverso (lb = 0). Si con eso la mejora del diseno desaparece (persistencia < umbral), el efecto es un artefacto de
    reversibilidad (p. ej. un sumidero del producto que corre al reves), no un acoplamiento real. Solo se prueba prohibir el
    sentido inverso. Devuelve un dict serializable; `dependiente` es True si alguna reaccion explica la mejora.
    """
    genes = list(genes)
    if mu_min is None:
        mu_min = crecimiento_minimo(modelo, gen_biomasa)
    base = linea_base_wt(modelo, gen_objetivo, gen_biomasa)
    fit = evaluar_bacteria(modelo, genes, gen_objetivo, gen_biomasa, mu_min=mu_min)
    mejora = fit - base
    res = {"genes": genes, "fitness": fit, "linea_base_wt": base, "mejora": mejora, "reacciones": [], "dependiente": False, "artefacto_probable": False}
    if mejora <= tol:
        return res
    originales = {r.id: r.bounds for r in modelo.reactions}
    with modelo:
        for g in genes:
            modelo.genes.get_by_id(g).knock_out()
        desactivadas = [r.id for r in modelo.reactions if r.bounds == (0.0, 0.0) and originales[r.id] != (0.0, 0.0)]
    with modelo:
        modelo.objective = gen_biomasa
        mu = modelo.slim_optimize(error_value=0.0)
        modelo.reactions.get_by_id(gen_biomasa).lower_bound = mu * 1.0
        modelo.objective = gen_objetivo
        modelo.objective_direction = 'min'
        sol = modelo.optimize()
        flujos = sol.fluxes if sol.status == 'optimal' else {}
    for rid in desactivadas:
        lb, ub = originales[rid]
        if not (lb < 0 < ub):
            continue
        with modelo:
            modelo.reactions.get_by_id(rid).lower_bound = 0.0
            try:
                base2 = linea_base_wt(modelo, gen_objetivo, gen_biomasa)
            except ModeloNoViableError:
                continue
        mejora2 = fit - base2
        persistencia = mejora2 / mejora
        res["reacciones"].append({"reaccion": rid, "flujo_wt": float(flujos.get(rid, 0.0)),
                                  "linea_base_si_irreversible": base2, "mejora_si_irreversible": mejora2,
                                  "persistencia": persistencia})
        if persistencia < umbral_persistencia:
            res["dependiente"] = True
    try:
        import auditoria as _aud
        cache = {}
        artefacto = False
        for x in res["reacciones"]:
            if x["persistencia"] < umbral_persistencia:
                _, veredicto = _aud._verificar_direccion(modelo, x["reaccion"], x["flujo_wt"], cache)
                x["veredicto"] = veredicto
                if veredicto is not None and veredicto not in ("favorable", "no_interpretable"):
                    artefacto = True
            else:
                x["veredicto"] = None
        res["artefacto_probable"] = artefacto
    except Exception:
        res["artefacto_probable"] = False
    return res


def _anunciar_umbral(modelo, gen_biomasa):
    mu_wt = crecimiento_wt(modelo, gen_biomasa)
    mu_min = FRACCION_CRECIMIENTO_MIN * mu_wt
    console.print(f"[cyan]INFO[/cyan] Crecimiento minimo exigido a los disenos: {mu_min:.4f} h-1 "
                  f"({FRACCION_CRECIMIENTO_MIN:.0%} de mu(WT) = {mu_wt:.4f})")
    return mu_min


def _taxon_uniprot(modelo_id):
    """Taxon de UniProt del modelo; avisa si se usa el valor por defecto (E. coli)."""
    if not taxon_conocido(modelo_id):
        console.print(f"[yellow]WARN[/yellow] Taxon UniProt no definido para '{modelo_id}': se usa E. coli (83333). "
                      "Los nombres de genes pueden ser incorrectos; agrega el modelo en organismos.py.")
    return get_organism_id(modelo_id)


def _detectar_ambiente_modelo(modelo):
    if 'EX_o2_e' in modelo.reactions:
        lb, ub = modelo.reactions.get_by_id('EX_o2_e').bounds
        if lb == 0.0 and ub == 0.0:
            return "anaerobio"
        return "aerobio"
    return "sin_ex_o2"


def _cargar_cache_uniprot():
    if not os.path.exists(_RUTA_CACHE_UNIPROT): return {}
    try:
        with open(_RUTA_CACHE_UNIPROT, "r", encoding="utf-8") as f: return json.load(f)
    except Exception as e:
        logging.warning(f"No se pudo leer el cache de UniProt: {e}")
        return {}


def _guardar_cache_uniprot(cache):
    with open(_RUTA_CACHE_UNIPROT + ".tmp", "w", encoding="utf-8") as f: json.dump(cache, f, indent=2)
    os.replace(_RUTA_CACHE_UNIPROT + ".tmp", _RUTA_CACHE_UNIPROT)


def limpiar_cache_uniprot():
    if os.path.exists(_RUTA_CACHE_UNIPROT):
        os.remove(_RUTA_CACHE_UNIPROT)
        console.print("[green]OK[/green] Cache eliminado.")


def traducir_gen_uniprot(gen_id, organismo_id_uniprot):
    if not re.search(r'\d', gen_id): return gen_id, "Nombre comun"
    cache = _cargar_cache_uniprot()
    clave = f"{organismo_id_uniprot}:{gen_id}"
    if clave in cache: return tuple(cache[clave])

    url = f'https://rest.uniprot.org/uniprotkb/search?query=organism_id:{organismo_id_uniprot}+AND+"{gen_id}"&fields=gene_names,protein_name&format=json'
    try:
        time.sleep(0.3)
        response = requests.get(url, timeout=5)
        if response.status_code == 200:
            data = response.json()
            if data.get('results'):
                result = data['results'][0]
                nombre_gen = result.get('genes', [{}])[0].get('geneName', {}).get('value', 'Desconocido')
                nombre_proteina = result.get('proteinDescription', {}).get('recommendedName', {}).get('fullName', {}).get('value', 'Funcion desconocida')
                if nombre_gen != 'Desconocido':
                    cache[clave] = [nombre_gen, nombre_proteina]
                    _guardar_cache_uniprot(cache)
                return nombre_gen, nombre_proteina
    except Exception as e:
        logging.warning(f"Consulta a UniProt fallo: {e}")
    return gen_id, "No encontrado en UniProt"


def _sha256_archivo(ruta):
    h = hashlib.sha256()
    with open(ruta, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""): h.update(chunk)
    return h.hexdigest()


def _cargar_indice():
    if not os.path.exists(_RUTA_INDICE): return {"version": 1, "modelos": {}}
    try:
        with open(_RUTA_INDICE, "r", encoding="utf-8") as f: return json.load(f)
    except Exception as e:
        logging.warning(f"No se pudo leer el indice de modelos: {e}")
        return {"version": 1, "modelos": {}}


def _guardar_indice(indice):
    with open(_RUTA_INDICE + ".tmp", "w", encoding="utf-8") as f: json.dump(indice, f, indent=2)
    os.replace(_RUTA_INDICE + ".tmp", _RUTA_INDICE)


def _registrar_modelo(modelo, modelo_id, ruta, fuente):
    indice = _cargar_indice()
    indice["modelos"][modelo_id] = {"archivo": os.path.basename(ruta), "sha256": _sha256_archivo(ruta), "fecha": datetime.now().strftime("%Y-%m-%dT%H:%M:%S"), "reacciones": len(modelo.reactions), "genes": len(modelo.genes)}
    _guardar_indice(indice)


def listar_modelos_cacheados():
    return _cargar_indice().get("modelos", {})


def _sincronizar_indice():
    if not os.path.exists("modelos"): return
    indice = _cargar_indice()
    for archivo in os.listdir("modelos"):
        if archivo.endswith(".xml") and archivo[:-4] not in indice["modelos"]:
            try:
                _registrar_modelo(read_sbml_model(os.path.join("modelos", archivo)), archivo[:-4], os.path.join("modelos", archivo), "manual")
            except Exception as e:
                logging.warning(f"No se pudo registrar el modelo en el indice: {e}")


def cargar_modelo_universal(modelo_id):
    if not modelo_id or not str(modelo_id).strip(): raise Exception("ID de modelo vacio.")
    modelo_id = str(modelo_id).strip()

    if modelo_id in _MODELOS_BUNDLED:
        try:
            modelo = load_model(modelo_id)
            return modelo, f"Modelo '{modelo_id}' cargado desde bundle COBRApy."
        except Exception as e:
            raise ValueError(f"No se pudo cargar '{modelo_id}' desde bundle COBRApy: {e}")

    nombre_base = modelo_id[:-4] if modelo_id.endswith(".xml") else modelo_id

    for nombre_archivo in [modelo_id, f"{nombre_base}.xml"]:
        if os.path.exists(nombre_archivo):
            modelo = read_sbml_model(nombre_archivo)
            return modelo, f"Modelo '{nombre_base}' cargado desde {nombre_archivo} (CI)."

    if not os.path.exists("modelos"): os.makedirs("modelos")
    for nombre_archivo in [modelo_id, f"{nombre_base}.xml"]:
        ruta_local = f"modelos/{nombre_archivo}"
        if os.path.exists(ruta_local):
            modelo = read_sbml_model(ruta_local)
            _registrar_modelo(modelo, nombre_base, ruta_local, "local")
            return modelo, f"Modelo '{nombre_base}' cargado desde disco local."

    try:
        modelo = load_model(nombre_base)
        try:
            ruta_local = f"modelos/{nombre_base}.xml"
            write_sbml_model(modelo, ruta_local)
            _registrar_modelo(modelo, nombre_base, ruta_local, "cobrapy")
        except Exception as e:
            logging.warning(f"No se pudo guardar el modelo descargado en disco: {e}")
        return modelo, f"Modelo '{nombre_base}' descargado via cobrapy."
    except Exception as e:
        raise ValueError(
            f"No se encontro el modelo '{nombre_base}'. Se busco en: ./{nombre_base}.xml y modelos/{nombre_base}.xml, "
            f"y se intento descargarlo de BiGG (fallo: {e}). Para usarlo sin internet, copia el archivo a modelos/{nombre_base}.xml"
        )


def inyectar_ruta_heterologa(modelo, quimico):
    if quimico == "EX_caft_e":
        caft_c = Metabolite('caft_c', name='Caffeine', formula='C8H10N4O2', compartment='c')
        tbrm_c = Metabolite('tbrm_c', name='Theobromine', formula='C7H8N4O2', compartment='c')
        xan_c = Metabolite('xan_c', name='Xanthine', formula='C5H4N4O2', compartment='c')
        caft_e = Metabolite('caft_e', name='Caffeine', formula='C8H10N4O2', compartment='e')
        xan_e = Metabolite('xan_e', name='Xanthine', formula='C5H4N4O2', compartment='e')
        h_c = modelo.metabolites.get_by_id("h_c") if "h_c" in modelo.metabolites else Metabolite('h_c', name='H+', formula='H', charge=1, compartment='c')
        sam_c = modelo.metabolites.get_by_id("amet_c") if "amet_c" in modelo.metabolites else Metabolite('amet_c', name='S-Adenosylmethionine', formula='C15H23N6O5S', charge=1, compartment='c')
        sah_c = modelo.metabolites.get_by_id("ahcys_c") if "ahcys_c" in modelo.metabolites else Metabolite('ahcys_c', name='S-Adenosylhomocysteine', formula='C14H20N6O5S', compartment='c')

        for met in [caft_c, tbrm_c, xan_c, caft_e, xan_e, h_c, sam_c, sah_c]:
            if met.id not in modelo.metabolites: modelo.add_metabolites([met])

        reacciones = [Reaction('CAFT_RXN1'), Reaction('CAFT_RXN2'), Reaction('EX_caft_e'), Reaction('CAFT_TRANSPORT'), Reaction('EX_xan_e'), Reaction('XAN_TRANSPORT')]
        reacciones[0].add_metabolites({xan_c: -1.0, sam_c: -2.0, tbrm_c: 1.0, sah_c: 2.0, h_c: 2.0})
        reacciones[1].add_metabolites({tbrm_c: -1.0, sam_c: -1.0, caft_c: 1.0, sah_c: 1.0, h_c: 1.0})
        reacciones[2].add_metabolites({caft_e: -1.0})
        reacciones[3].add_metabolites({caft_c: -1.0, caft_e: 1.0})
        reacciones[4].add_metabolites({xan_e: -1.0})
        reacciones[5].add_metabolites({xan_e: -1.0, xan_c: 1.0})

        for r in reacciones:
            if r.id not in modelo.reactions:
                if r.id == "EX_xan_e":
                    r.bounds = (-10, 1000)
                else:
                    r.bounds = (-1000, 1000) if r.id.startswith("EX_") else (0, 1000)
                modelo.add_reactions([r])
        return modelo, "EX_caft_e"
    return None, None


def _clasificar_esencialidad(modelo, gen_biomasa, fraccion, processes=1):
    """Ejecuta single_gene_deletion y clasifica genes segun un fraccion de mu(WT).

    Un gen se considera letal (esencial) si su crecimiento tras el knockout es None/NaN o
    esta por debajo de `fraccion * mu(WT)`. Devuelve (set(esenciales), lista_no_esenciales).

    `processes` se pasa directamente a single_gene_deletion(..., processes=processes) para
    aprovechar varios nucleos en modelos grandes (p. ej. iML1515).
    """
    modelo_id = getattr(modelo, 'id', 'modelo_desconocido')
    if not modelo_id:
        modelo_id = "iML1515" if len(modelo.reactions) > 2000 else f"modelo_{len(modelo.reactions)}rxns"

    ambiente = _detectar_ambiente_modelo(modelo)

    partes_cache = [
        f"{r.id}_{r.bounds}_{r.gene_reaction_rule}" for r in modelo.reactions
    ]
    bounds_str = "".join(partes_cache)
    bounds_str += f"_{fraccion}_{__version__}_{CACHE_SCHEMA}"
    bounds_hash = hashlib.md5(bounds_str.encode()).hexdigest()[:8]

    cache_dir = DIRECTORIO_DATOS / "cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / f"essential_cache_{modelo_id}_{gen_biomasa}_{ambiente}_{bounds_hash}.json"

    if cache_file.exists():
        console.print(f"[cyan]CACHÉ[/cyan] Cargando genes esenciales desde {cache_file.name}...")
        try:
            with open(cache_file, "r", encoding="utf-8") as f:
                return json.load(f)
        except Exception as e:
            console.print(f"[yellow]WARN[/yellow] Error leyendo caché: {e}. Recalculando...")

    console.print("[cyan]INFO[/cyan] Calculando filtro de esencialidad...")

    modelo_wt = modelo.copy()
    modelo_wt.solver = 'glpk'
    modelo_wt.objective = gen_biomasa

    sol_wt = modelo_wt.slim_optimize(error_value=0.0)
    if sol_wt is None or sol_wt < UMBRAL_WT_VIABLE:
        raise ModeloNoViableError(f"El organismo salvaje no crece en este ambiente (biomasa = {sol_wt}).")

    with modelo_wt:
        resultados = single_gene_deletion(modelo_wt, modelo_wt.genes, processes=processes)

    letales = []
    for idx, row in resultados.iterrows():
        gene_id = list(row['ids'])[0] if isinstance(row['ids'], (set, frozenset, list)) else row['ids']
        growth = row['growth']
        if growth is None or pd.isna(growth) or growth < (sol_wt * fraccion):
            letales.append(gene_id)

    todos = [g.id for g in modelo.genes]
    no_esenciales = [g for g in todos if g not in letales]

    try:
        with open(cache_file, "w", encoding="utf-8") as f:
            json.dump(no_esenciales, f)
        console.print(f"[green]OK[/green] Caché guardado en {cache_file.name} ({len(no_esenciales)} genes no esenciales).")
    except Exception as e:
        console.print(f"[yellow]WARN[/yellow] No se pudo guardar el caché: {e}")

    return no_esenciales


def obtener_genes_no_esenciales(modelo, gen_biomasa, fraccion=FRACCION_CRECIMIENTO_MIN, processes=1):
    """Genes cuyo knockout no es letal: grupo de candidatos validos para un diseno.

    Un gen es no esencial si su knockout conserva al menos `fraccion` de mu(WT).
    Por defecto usa FRACCION_CRECIMIENTO_MIN (10 %), el mismo criterio del pool del GA.

    `processes` se pasa directamente a single_gene_deletion(..., processes=processes)
    para paralelizar el filtro de esencialidad en modelos grandes.
    """
    return _clasificar_esencialidad(modelo, gen_biomasa, fraccion, processes=processes)


def agrupar_genes_equivalentes(modelo, genes_candidatos):
    """Agrupa genes que, al apagarse solos, bloquean exactamente el mismo conjunto
    no vacio de reacciones (lower==0 y upper==0). Devuelve {representante: [genes]}."""
    grupos = {}
    firma_por_gen = {}
    for gen in genes_candidatos:
        m = modelo.copy()
        try:
            m.genes.get_by_id(gen).knock_out()
        except Exception:
            continue
        bloqueadas = frozenset(
            r.id for r in m.reactions if r.lower_bound == 0 and r.upper_bound == 0
        )
        if not bloqueadas:
            firma_por_gen[gen] = None
            continue
        firma_por_gen[gen] = bloqueadas

    # agrupar por firma
    por_firma = {}
    for gen, firma in firma_por_gen.items():
        if firma is None:
            continue
        por_firma.setdefault(firma, []).append(gen)

    for firma, genes in por_firma.items():
        if len(genes) == 0:
            continue
        genes_sorted = sorted(genes)
        rep = genes_sorted[0]
        grupos[rep] = genes_sorted

    # genes unicos (sin equivalente) tambien representantes de si mismos con un solo miembro?
    # Solo grupos de equivalencia con >? Especificacion: agrupa genes que producen mismo conjunto.
    # Incluimos grupos de un solo gen para que el mapa cubra todos los candidatos con firma no vacia.
    for gen, firma in firma_por_gen.items():
        if firma is None:
            continue
        # si no esta en ningun grupo de >1, agregar singleton si no presente
        ya = any(gen in v for v in grupos.values())
        if not ya:
            grupos[gen] = [gen]
    return grupos


def normalizar_diseno_equivalente(genes, mapa_equivalencia):
    """Traduce un diseño a su firma canónica (frozenset de representantes)."""
    rep_por_gen = {}
    for rep, gs in mapa_equivalencia.items():
        for g in gs:
            rep_por_gen[g] = rep
    return frozenset(sorted(rep_por_gen.get(g, g) for g in genes))


def genes_esenciales_keio(modelo, gen_biomasa):
    """Genes esenciales al umbral del 5% (FRACCION_LETAL_KEIO) para comparaciones con Keio y la auditoria.

    Independiente del pool de candidatos del GA: un gen es esencial si su knockout reduce el
    crecimiento por debajo del 5% de mu(WT). Devuelve una lista ordenada de IDs de genes esenciales.
    """
    no_esenciales = set(_clasificar_esencialidad(modelo, gen_biomasa, FRACCION_LETAL_KEIO))
    todos = [g.id for g in modelo.genes]
    return sorted(g for g in todos if g not in no_esenciales)


def evaluar_bacteria(modelo_base, genes_apagados, gen_objetivo, gen_biomasa, _cache=None, mu_min=None, modo_fitness="estandar"):
    if modo_fitness not in ("estandar", "robusto_90"):
        raise ValueError(f"modo_fitness desconocido: {modo_fitness}")
    if not genes_apagados:
        raise ValueError("La lista de genes a apagar está vacía. El GA necesita al menos un gen.")
    if gen_objetivo not in modelo_base.reactions:
        raise ValueError(f"El químico objetivo '{gen_objetivo}' no existe en el modelo.")
    if gen_biomasa not in modelo_base.reactions:
        raise ValueError(f"La reacción de biomasa '{gen_biomasa}' no existe en el modelo.")
    for gen_id in genes_apagados:
        if gen_id not in modelo_base.genes:
            raise ValueError(f"El gen '{gen_id}' no existe en el modelo.")

    clave = tuple(sorted(genes_apagados))
    if _cache is not None and clave in _cache:
        return _cache[clave]

    if mu_min is None:
        mu_min = crecimiento_minimo(modelo_base, gen_biomasa)   # falla fuerte si el WT no crece

    resultado = -1e6   # diseno no viable (no conserva mu_min)
    try:
        # Contexto reversible en vez de modelo_base.copy(): copiar un modelo genomico cuesta ~270 ms por
        # evaluacion y el contexto ~1 ms. Al salir se restauran knockouts, objetivo, direccion y cotas.
        with modelo_base as modelo:
            for gen_id in genes_apagados:
                modelo.genes.get_by_id(gen_id).knock_out()
            modelo.objective = gen_biomasa
            sol_biomasa = modelo.optimize()

            if sol_biomasa.status == 'optimal' and sol_biomasa.objective_value is not None and sol_biomasa.objective_value >= mu_min:
                max_biomasa_mut = sol_biomasa.objective_value
                if modo_fitness == "robusto_90":
                    modelo.reactions.get_by_id(gen_biomasa).lower_bound = max_biomasa_mut * 0.9
                    try:
                        fva_res = fva(modelo, [gen_objetivo], fraction_of_optimum=0.9)
                        resultado = round(max(0.0, float(fva_res.minimum.iloc[0])), 6)
                    except EXCEPCIONES_SOLVER as e:
                        logging.warning(f"FVA robusto fallo para {genes_apagados}: {e}")
                        resultado = -1e6
                else:
                    modelo.reactions.get_by_id(gen_biomasa).lower_bound = max_biomasa_mut * 1.0
                    modelo.objective = gen_objetivo
                    modelo.objective_direction = 'min'
                    sol_prod = modelo.optimize()

                    if sol_prod.status == 'optimal' and sol_prod.objective_value is not None:
                        resultado = round(max(0.0, sol_prod.objective_value), 6)
    except EXCEPCIONES_SOLVER as e:
        logging.warning(f"evaluar_bacteria: fallo del solver para {genes_apagados}: {e}")
        if _cache is not None:
            _cache["fallos_solver"] = _cache.get("fallos_solver", 0) + 1

    if _cache is not None:
        _cache[clave] = resultado
    return resultado


def genes_candidatos_activos(modelo, umbral=UMBRAL_ACTIVO):
    sol = modelo.optimize()
    if sol.status != 'optimal' or sol.objective_value is None or sol.objective_value < UMBRAL_WT_VIABLE:
        raise ModeloNoViableError("El organismo salvaje no crece: no hay flujos activos de los que elegir genes candidatos.")
    activas = [r for r, v in sol.fluxes.items() if abs(v) > umbral and not r.startswith("EX_")]
    return sorted({g.id for r in activas if r in modelo.reactions for g in modelo.reactions.get_by_id(r).genes})


def calcular_envolvente_produccion(modelo, quimico, genes_diseno, puntos=6):
    modelo = modelo.copy()
    gen_biomasa = _detectar_gen_biomasa(modelo)
    for gen in genes_diseno:
        if gen in modelo.genes:
            modelo.genes.get_by_id(gen).knock_out()
    sol = modelo.optimize()
    mu_max = sol.objective_value if (sol is not None and sol.status == 'optimal' and sol.objective_value is not None) else 0.0
    # WT reference model for MOMA not needed here
    puntos_out = []
    for i in range(puntos):
        frac = (i / (puntos - 1)) if puntos > 1 else 1.0
        mu = mu_max * frac
        if mu < 1e-9:
            mu = 1e-9
        modelo2 = modelo.copy()
        modelo2.reactions.get_by_id(gen_biomasa).lower_bound = mu
        modelo2.reactions.get_by_id(gen_biomasa).upper_bound = mu
        fva_res = fva(modelo2, [quimico])
        puntos_out.append({"fraccion_mu": frac, "mu": float(mu),
                          "prod_min": float(max(0.0, fva_res.minimum.iloc[0])),
                          "prod_max": float(max(0.0, fva_res.maximum.iloc[0]))})
    return puntos_out


def validar_diseno_fisiologico(modelo, quimico, genes_diseno):
    modelo_orig = modelo.copy()
    gen_biomasa = _detectar_gen_biomasa(modelo_orig)
    # WT reference
    wt_modelo = modelo_orig.copy()
    # mutant
    mut = modelo_orig.copy()
    for gen in genes_diseno:
        if gen in mut.genes:
            mut.genes.get_by_id(gen).knock_out()
    mut.reactions.get_by_id(quimico).bounds = (0, 1000.0)
    # pFBA
    mut.objective = quimico
    mut.objective_direction = 'max'
    sol_pfba = _pfba(mut)
    prod_pfba = float(sol_pfba.fluxes[quimico]) if sol_pfba is not None else 0.0
    # MOMA linear vs WT
    wt_modelo.reactions.get_by_id(quimico).bounds = (0, 1000.0)
    wt_modelo.objective = gen_biomasa
    wt_sol = wt_modelo.optimize()
    try:
        moma_sol = _moma(mut, wt_sol, linear=True)
        prod_moma = float(moma_sol.fluxes[quimico]) if moma_sol is not None else 0.0
    except Exception:
        # fallback: optimize mutant with MOMA not available
        prod_moma = 0.0
    return {"pfba": prod_pfba, "moma_lineal": prod_moma,
            "pfba_produccion": prod_pfba, "moma_lineal_produccion": prod_moma}


def evaluar_acoplamiento_fva(modelo_base, genes_apagados, quimico, gen_biomasa, _cache=None, mu_min=None):
    clave = tuple(sorted(genes_apagados))
    if _cache is not None and clave in _cache:
        return _cache[clave]

    if mu_min is None:
        mu_min = crecimiento_minimo(modelo_base, gen_biomasa)

    m = modelo_base.copy()
    for gen in genes_apagados:
        if gen in m.genes:
            m.genes.get_by_id(gen).knock_out()
    m.objective = gen_biomasa
    sol = m.optimize()
    resultado = 0.0
    if sol.status == 'optimal' and sol.objective_value is not None and sol.objective_value >= mu_min:
        try:
            fva_res = fva(m, [quimico], fraction_of_optimum=1.0)
            resultado = max(0.0, fva_res.minimum.iloc[0])
        except Exception as e:
            logging.warning(f"FVA fallo para {genes_apagados}: {e}")
    if _cache is not None:
        _cache[clave] = resultado
    return resultado


def _evolucionar(pool_genes, k, generaciones, pop_size, fitness_fn, crossover_split=None, descripcion="Evolucionando...", semillas=None, rng=None):
    if rng is None:
        rng = random.Random(random.getrandbits(64))
    if crossover_split is None:
        crossover_split = max(1, k // 2)

    poblacion = []
    vistos = set()
    evaluaciones_unicas = 0

    def _eval(genes):
        nonlocal evaluaciones_unicas
        clave = tuple(sorted(genes))
        if clave in vistos:
            return fitness_fn(genes)
        vistos.add(clave)
        evaluaciones_unicas += 1
        return fitness_fn(genes)

    if semillas:
        semillas_validas = 0
        for s in semillas[:pop_size]:
            s_list = list(s)
            if not s_list:
                continue
            try:
                poblacion.append({"genes": s_list, "fitness": _eval(s_list)})
                semillas_validas += 1
            except ValueError as e:
                logging.warning(f"Semilla descartada: {e}")

        if semillas_validas == 0:
            raise ValueError("Se proporcionaron semillas, pero NINGUNA es v\u00e1lida para este modelo.")

    while len(poblacion) < pop_size:
        gm = rng.sample(pool_genes, min(k, len(pool_genes)))
        poblacion.append({"genes": gm, "fitness": _eval(gm)})

    for _ in track(range(generaciones), description=descripcion):
        poblacion.sort(key=lambda x: x["fitness"], reverse=True)
        mejores = poblacion[:5]
        nueva = mejores.copy()
        while len(nueva) < pop_size:
            p1, p2 = rng.choice(mejores)["genes"], rng.choice(mejores)["genes"]
            hijo = list(dict.fromkeys(p1[:crossover_split] + p2[crossover_split:]))

            objetivo = min(k, len(pool_genes))
            while len(hijo) < objetivo:
                nuevo = rng.choice(pool_genes)
                if nuevo not in hijo:
                    hijo.append(nuevo)

            if rng.random() < 0.1 and hijo:
                idx = rng.randint(0, len(hijo) - 1)
                nuevo_gen = rng.choice(pool_genes)
                if nuevo_gen not in hijo:
                    hijo[idx] = nuevo_gen
                    hijo = list(dict.fromkeys(hijo))

            # vistos: si el hijo ya fue evaluado, forzar mutaciones adicionales (max 20 intentos) para evitar clones
            clave_hijo = tuple(sorted(hijo))
            intentos = 0
            while clave_hijo in vistos and intentos < 20:
                idx = rng.randint(0, len(hijo) - 1)
                nuevo_gen = rng.choice(pool_genes)
                if nuevo_gen not in hijo:
                    hijo[idx] = nuevo_gen
                    hijo = list(dict.fromkeys(hijo))
                clave_hijo = tuple(sorted(hijo))
                intentos += 1

            nueva.append({"genes": hijo, "fitness": _eval(hijo)})
        poblacion = nueva

    mejor = max(poblacion, key=lambda x: x["fitness"])
    mejor["evaluaciones_unicas"] = evaluaciones_unicas
    return mejor


def analizar_termodinamica_cepa(modelo, solucion, quimico):
    if not TERMODINAMICA_DISPONIBLE: return
    flujos = [(r, abs(v)) for r, v in solucion.fluxes.items() if abs(v) > UMBRAL_ACTIVO and not r.startswith("EX_")]
    flujos.sort(key=lambda x: x[1], reverse=True)
    reacciones = [quimico] + [r for r, v in flujos[:10]]
    try: 
        analizar_termodinamica_universal(modelo, reacciones, fluxes=solucion.fluxes)
    except Exception as e:
        console.print(f"[dim]WARN: Termodinamica fallo: {e}[/dim]")


_INORGANICOS_C = {"co2", "hco3", "co3"}   # carbono inorganico: no cuenta como suministro organico
_CAPTACION_ILIMITADA = 999.0                # cotas <= -999 se consideran "sin limite"


def _id_sin_compartimento(met_id):
    return met_id.rsplit("_", 1)[0] if "_" in met_id else met_id


def _carbonos(metabolito):
    try:
        return metabolito.elements.get("C", 0) if metabolito.formula else None
    except Exception:
        return None


def balance_carbono(modelo, quimico, flujo_producto):
    """Balance de carbono del medio, bien definido aunque haya varias fuentes.

    suministro = suma de (cota de captacion x atomos de C) de las fuentes ORGANICAS con cota finita.
    Es un tope (no la captacion real), asi que la fraccion es conservadora. El CO2/HCO3 y las fuentes con
    captacion ilimitada no se contabilizan (clave no_contabilizadas): se listan aparte para que no pasen desapercibidas.
    """
    fuentes, no_contabilizadas, sin_formula = {}, [], []
    for r in modelo.exchanges:
        if r.lower_bound >= 0:
            continue
        met = next(iter(r.metabolites))
        base = _id_sin_compartimento(met.id)
        c = _carbonos(met)
        if c is None:
            sin_formula.append(r.id)
        elif c == 0:
            continue
        elif base in _INORGANICOS_C or r.lower_bound <= -_CAPTACION_ILIMITADA:
            no_contabilizadas.append(r.id)
        else:
            fuentes[r.id] = -r.lower_bound * c
    suministro = sum(fuentes.values())
    c_prod = _carbonos(next(iter(modelo.reactions.get_by_id(quimico).metabolites)))
    producto_c = c_prod * flujo_producto if c_prod is not None else None
    fraccion = (producto_c / suministro) if (producto_c is not None and suministro > 0) else None
    return {"suministro": suministro, "fuentes": fuentes, "no_contabilizadas": no_contabilizadas,
            "sin_formula": sin_formula, "producto_c": producto_c, "fraccion": fraccion}


def analisis_profundo(modelo, gen_biomasa, genes_a_mutar, quimico):
    """Imprime el analisis del diseno y devuelve sus metricas (dict) o None si no es viable / falla."""
    console.print("\n[cyan]INFO[/cyan] Analisis Profundo de la Cepa...")
    metricas = None
    modelo_mut = modelo.copy()

    for gen_id in genes_a_mutar:
        if gen_id in modelo_mut.genes:
            modelo_mut.genes.get_by_id(gen_id).knock_out()

    try:
        modelo_mut.objective = gen_biomasa
        sol_bio = modelo_mut.optimize()
        mu_wt = crecimiento_wt(modelo, gen_biomasa)
        mu_min = FRACCION_CRECIMIENTO_MIN * mu_wt          # mismo criterio que la busqueda (relativo al WT)
        mu_diseno = sol_bio.objective_value if sol_bio.status == 'optimal' and sol_bio.objective_value is not None else 0.0

        if mu_diseno >= mu_min:
            max_bio = sol_bio.objective_value
            
            modelo_mut.reactions.get_by_id(gen_biomasa).lower_bound = max_bio * 1.0
            modelo_mut.objective = quimico
            modelo_mut.objective.direction = 'min'
            sol_g100 = modelo_mut.optimize()
            prod_g100 = max(0.0, sol_g100.objective_value) if sol_g100.status == 'optimal' else 0.0

            modelo_mut.reactions.get_by_id(gen_biomasa).lower_bound = max_bio * 0.9
            modelo_mut.objective = quimico
            modelo_mut.objective.direction = 'min'
            sol_g90 = modelo_mut.optimize()
            prod_g90 = max(0.0, sol_g90.objective_value) if sol_g90.status == 'optimal' else 0.0

            modelo_mut.objective = quimico
            modelo_mut.objective.direction = 'max'
            sol_m90 = modelo_mut.optimize()
            prod_m90 = max(0.0, sol_m90.objective_value) if sol_m90.status == 'optimal' else 0.0

            retencion = (prod_g90 / prod_g100 * 100) if prod_g100 > 0 else 0.0

            console.print(f"   -> Crecimiento del diseño: [bold]{max_bio:.4f}[/bold] h-1 ({100 * max_bio / mu_wt:.0f}% del WT, mu(WT) = {mu_wt:.4f})")
            console.print(f"   -> Fitness (Garantizado @100%): [bold cyan]{prod_g100:.4f}[/bold cyan] mmol/gDW/h")
            base_wt = linea_base_wt(modelo, quimico, gen_biomasa)
            console.print(f"   -> Linea base del WT: {base_wt:.4f} mmol/gDW/h | mejora sobre el WT: [bold green]{prod_g100 - base_wt:+.4f}[/bold green]")
            bal = balance_carbono(modelo, quimico, prod_g100)
            if bal["fraccion"] is not None:
                console.print(f"   -> Carbono en producto: [bold green]{bal['producto_c']:.1f}[/bold green] C-mmol/gDW/h = "
                              f"[bold green]{100 * bal['fraccion']:.1f}%[/bold green] del C organico suministrado "
                              f"({bal['suministro']:.1f} C-mmol/gDW/h, tope del medio)")
                principales = sorted(bal["fuentes"].items(), key=lambda kv: kv[1], reverse=True)[:4]
                console.print("      [dim]Fuentes: " + ", ".join(f"{k[3:-2]} {v:.0f}" for k, v in principales) + " (C-mmol)[/dim]")
            else:
                console.print("   -> Balance de carbono: [dim]n/d (falta formula del producto o el medio no tiene fuentes organicas finitas)[/dim]")
            if bal["no_contabilizadas"]:
                console.print(f"      [dim]No contabilizadas (CO2/inorganico o captacion ilimitada): {', '.join(i[3:-2] for i in bal['no_contabilizadas'])}[/dim]")
            if bal["sin_formula"]:
                console.print(f"      [yellow]WARN[/yellow] [dim]Sin formula (no contabilizadas): {', '.join(bal['sin_formula'])}[/dim]")
            # Rendimiento clasico por glucosa: solo si la glucosa es (casi) toda la fuente de carbono
            glc_c = bal["fuentes"].get("EX_glc__D_e", 0.0)
            if glc_c > 0 and bal["suministro"] > 0 and glc_c / bal["suministro"] >= 0.95:
                glc_uptake = abs(modelo.reactions.EX_glc__D_e.lower_bound)
                console.print(f"   -> Rendimiento sobre glucosa: [bold green]{prod_g100 / glc_uptake:.3f}[/bold green] mol/mol "
                              f"[dim](captacion de glucosa {glc_uptake} mmol/gDW/h)[/dim]")
            console.print(f"   -> Retención @90%: [bold magenta]{retencion:.1f}%[/bold magenta] (Min@90%: {prod_g90:.4f})")
            console.print(f"   -> Cota Superior (@90% max): [bold yellow]{prod_m90:.4f}[/bold yellow] mmol/gDW/h")
            
            if sol_m90.status == 'optimal':
                carga = sol_m90.fluxes.abs().sum()
                console.print(f"   -> Carga Metabolica (Max@90%): [bold magenta]{carga:.2f}[/bold magenta]")
                
            metricas = {
                "mu_diseno": max_bio, "mu_wt": mu_wt, "fraccion_mu_wt": max_bio / mu_wt,
                "produccion_garantizada_100": prod_g100, "linea_base_wt": base_wt, "mejora_sobre_wt": prod_g100 - base_wt,
                "produccion_minima_90": prod_g90,
                "retencion_90_pct": retencion, "cota_superior_90": prod_m90,
                "balance_carbono": {"suministro_c_mmol": bal["suministro"], "producto_c_mmol": bal["producto_c"],
                                    "fraccion_suministro": bal["fraccion"], "fuentes_c_mmol": bal["fuentes"],
                                    "no_contabilizadas": bal["no_contabilizadas"]},
            }
            analizar_termodinamica_cepa(modelo_mut, sol_g100, quimico)
        else:
            console.print(f"[yellow]WARN[/yellow] El diseno no es viable: crecimiento {mu_diseno:.4f} h-1 < minimo exigido {mu_min:.4f} h-1 "
                          f"(estado: {sol_bio.status}); no hay analisis que mostrar.")
    except Exception as e:
        console.print(f"[yellow]WARN[/yellow] Analisis fallo: {e}")
    return metricas


def minimizar_diseno(genes, fitness_fn, tol=1e-6, max_exhaustivo=8):
    """Subconjunto MAS PEQUENO de `genes` con el mismo fitness (o mejor): elimina los genes pasajeros.

    La busqueda (GA) fija k genes, pero a menudo bastan 1 o 2: los demas son pasajeros que no aportan nada y
    reportarlos como parte del diseno seria enganoso. Hasta `max_exhaustivo` genes se prueban todos los
    subconjuntos por tamano creciente (desempate determinista por orden alfabetico); con mas genes se usa
    eliminacion voraz. Un diseno sin acoplamiento (fitness <= 0) se devuelve sin cambios.
    """
    genes = list(dict.fromkeys(genes))
    objetivo = fitness_fn(genes)
    if objetivo <= 0 or len(genes) <= 1:
        return genes
    if len(genes) <= max_exhaustivo:
        for r in range(1, len(genes)):
            for sub_ in itertools.combinations(sorted(genes), r):
                if fitness_fn(list(sub_)) >= objetivo - tol:
                    return [g for g in genes if g in sub_]
        return genes
    actuales = list(genes)
    reducido = True
    while reducido and len(actuales) > 1:
        reducido = False
        for g in sorted(actuales):
            candidato = [x for x in actuales if x != g]
            if fitness_fn(candidato) >= objetivo - tol:
                actuales, reducido = candidato, True
                break
    return actuales


def buscar_diseno(modelo, quimico, k, generaciones, poblacion, rng, crossover_split=None, mutaciones=None, colapsar_equivalentes=False, modo_fitness="estandar"):
    modelo = modelo.copy()
    if mutaciones is not None:
        k = mutaciones
    gen_biomasa = _detectar_gen_biomasa(modelo)
    modelo.reactions.get_by_id(quimico).bounds = (0, 1000.0)

    todos_los_genes = sorted(obtener_genes_no_esenciales(modelo, gen_biomasa))
    reacciones_bloqueadas = {}
    grupos = agrupar_genes_equivalentes(modelo, todos_los_genes) if colapsar_equivalentes else {}
    if colapsar_equivalentes and grupos:
        pool = sorted(grupos.keys())
    else:
        pool = todos_los_genes
    mu_min = _anunciar_umbral(modelo, gen_biomasa)
    cache = {}
    mejor = _evolucionar(
        pool, k, generaciones, poblacion,
        lambda g: evaluar_bacteria(modelo, g, quimico, gen_biomasa, _cache=cache, mu_min=mu_min, modo_fitness=modo_fitness),
        crossover_split=crossover_split,
        rng=rng,
    )
    linea_base = linea_base_wt(modelo, quimico, gen_biomasa)
    genes_busqueda = list(mejor["genes"])
    ev = lambda g: evaluar_bacteria(modelo, list(g), quimico, gen_biomasa, _cache={}, mu_min=mu_min, modo_fitness=modo_fitness)
    genes_minimos = minimizar_diseno(genes_busqueda, ev)
    fitness = ev(genes_minimos)
    for gen in genes_minimos:
        try:
            m = modelo.copy()
            m.genes.get_by_id(gen).knock_out()
            reacciones_bloqueadas[gen] = frozenset(r.id for r in m.reactions if r.lower_bound == 0 and r.upper_bound == 0)
        except Exception:
            reacciones_bloqueadas[gen] = frozenset()
    return {"genes_busqueda": genes_busqueda, "genes_minimos": genes_minimos, "fitness": fitness,
            "fitness_busqueda": mejor["fitness"],
            "linea_base": linea_base, "mu_min": mu_min, "evaluaciones_unicas": len(cache),
            "fallos_solver": cache.get("fallos_solver", 0),
            "grupos_equivalentes_colapsados": grupos,
            "reacciones_bloqueadas": reacciones_bloqueadas}


def busqueda_aleatoria(modelo, quimico, k, presupuesto_evaluaciones, rng, mutaciones=None, cache=None):
    """Busqueda aleatoria no interactiva de disenos de k knockouts (control aleatorio).

    Muestra combinaciones aleatorias UNICAS de k genes del pool de candidatos
    (`obtener_genes_no_esenciales`) hasta completar exactamente
    `presupuesto_evaluaciones` evaluaciones unicas (o agotar el espacio
    combinatorio), aplica `minimizar_diseno` al mejor hallado y devuelve un
    diccionario con el mismo formato que `buscar_diseno`.
    """
    if rng is None:
        rng = random.Random(random.getrandbits(64))
    modelo = modelo.copy()
    if mutaciones is not None:
        k = mutaciones
    gen_biomasa = _detectar_gen_biomasa(modelo)
    modelo.reactions.get_by_id(quimico).bounds = (0, 1000.0)

    todos_los_genes = sorted(obtener_genes_no_esenciales(modelo, gen_biomasa))
    mu_min = _anunciar_umbral(modelo, gen_biomasa)

    pool = todos_los_genes
    espacio = math.comb(len(pool), k) if k > 0 and len(pool) >= k else 0
    tope = min(presupuesto_evaluaciones, espacio)

    vistos = set()
    cache = {} if cache is None else cache
    mejor_genes = None
    mejor_fitness = -1e6
    evaluaciones = 0

    def _eval(genes):
        nonlocal evaluaciones
        clave = tuple(sorted(genes))
        vistos.add(clave)
        evaluaciones += 1
        return evaluar_bacteria(modelo, list(genes), quimico, gen_biomasa, _cache=cache, mu_min=mu_min)

    while evaluaciones < tope:
        combo = tuple(sorted(rng.sample(pool, k)))
        if combo in vistos:
            continue
        f = _eval(list(combo))
        if f > mejor_fitness:
            mejor_fitness = f
            mejor_genes = list(combo)

    if mejor_genes is None:
        mejor_genes, mejor_fitness = [], -1e6

    linea_base = linea_base_wt(modelo, quimico, gen_biomasa)
    ev = lambda g: evaluar_bacteria(modelo, list(g), quimico, gen_biomasa, _cache={}, mu_min=mu_min)
    if mejor_genes:
        genes_minimos = minimizar_diseno(mejor_genes, ev)
        fitness = ev(genes_minimos)
    else:
        genes_minimos, fitness = [], -1e6
    return {"genes_busqueda": mejor_genes, "genes_minimos": genes_minimos, "fitness": fitness,
            "fitness_busqueda": mejor_fitness,
            "linea_base": linea_base, "mu_min": mu_min, "evaluaciones_unicas": evaluaciones,
            "fallos_solver": cache.get("fallos_solver", 0)}


def escanear_parejas_completas(modelo, quimico, gen_biomasa=None, mu_min=None, max_combinaciones=1_000_000, colapsar_equivalentes=False):
    """Escaneo exhaustivo no interactivo de parejas (k=2) sobre el pool de genes no esenciales.

    Evalua TODAS las combinaciones de 2 genes del pool con `evaluar_bacteria` (contexto
    reversible: NO copia el modelo en cada iteracion). Devuelve el ranking de las mejores
    parejas que superan `linea_base + max(1e-6, 0.01 * abs(linea_base))`, junto con el
    numero de pares evaluados. Lanza `ValueError` si `math.comb(len(pool), 2)` supera
    `max_combinaciones`.
    """
    if gen_biomasa is None:
        gen_biomasa = _detectar_gen_biomasa(modelo)
    m = modelo.copy()
    if quimico not in m.reactions:
        raise ValueError(f"El quimico objetivo '{quimico}' no existe en el modelo.")
    m.reactions.get_by_id(quimico).bounds = (0, 1000.0)
    if mu_min is None:
        mu_min = crecimiento_minimo(m, gen_biomasa)

    pool = sorted(obtener_genes_no_esenciales(m, gen_biomasa))
    grupos = agrupar_genes_equivalentes(m, pool) if colapsar_equivalentes else {}
    if colapsar_equivalentes and grupos:
        pool = sorted(grupos.keys())
    n = math.comb(len(pool), 2) if len(pool) >= 2 else 0
    if n > max_combinaciones:
        raise ValueError(
            f"Demasiadas combinaciones de parejas (k=2): {n:,} combinaciones sobre "
            f"{len(pool)} genes no esenciales exceden max_combinaciones={max_combinaciones:,}. "
            "Reduce max_combinaciones o filtra mas agresivamente el pool de candidatos."
        )

    linea_base = linea_base_wt(m, quimico, gen_biomasa)
    umbral = linea_base + max(1e-6, 0.01 * abs(linea_base))

    resultados = []
    try:
        from rich.progress import Progress, SpinnerColumn, BarColumn, TextColumn, TimeElapsedColumn, ETAColumn
        _rich = True
    except Exception:
        _rich = False
    total = n
    if _rich:
        with Progress(SpinnerColumn(), TextColumn("[progress.description]{task.description}"), BarColumn(), TextColumn("{task.percentage:>3.0f}%"), TimeElapsedColumn(), ETAColumn()) as progress:
            task = progress.add_task("Escaneando parejas", total=total)
            for combo in itertools.combinations(pool, 2):
                fitness = evaluar_bacteria(m, list(combo), quimico, gen_biomasa, mu_min=mu_min)
                resultados.append({"genes": list(combo), "fitness": fitness})
                progress.advance(task)
    else:
        done = 0
        pct_step = max(1, total // 20)
        for combo in itertools.combinations(pool, 2):
            fitness = evaluar_bacteria(m, list(combo), quimico, gen_biomasa, mu_min=mu_min)
            resultados.append({"genes": list(combo), "fitness": fitness})
            done += 1
            if done % pct_step == 0 or done == total:
                print(f"Escaneando parejas: {done}/{total} ({100*done/total:.0f}%)", flush=True)

    resultados.sort(key=lambda r: (-r["fitness"], tuple(r["genes"])))
    superan = [r for r in resultados if r["fitness"] > umbral]

    return {
        "linea_base": linea_base,
        "umbral": umbral,
        "evaluadas": n,
        "pool": len(pool),
        "superan_linea_base": len(superan),
        "top10": [{"genes": r["genes"], "fitness": round(r["fitness"], 6)} for r in resultados[:10]],
        "parejas": [{"genes": r["genes"], "fitness": round(r["fitness"], 6)} for r in superan],
        "mejor_pareja": (
            {"genes": resultados[0]["genes"], "fitness": round(resultados[0]["fitness"], 6)}
            if resultados else None
        ),
    }


def _diseno_supera_linea_base(res, tolerancia=1e-6):
    """True si el diseno (ya minimizado) supera la linea base del WT por mas de `tolerancia`."""
    return res["fitness"] > res.get("linea_base", 0.0) + tolerancia


def _rechazar_diseno_en_linea_base(res, metodo):
    linea_base = res.get("linea_base", 0.0)
    console.print(f"\n[yellow]WARN[/yellow] {metodo.upper()} no supera la linea base del WT "
                  f"({linea_base:.4f} mmol/gDW/h; el organismo silvestre ya produce eso): "
                  f"fitness={res['fitness']:.4f}. No hay diseno que analizar. "
                  "Prueba con mas generaciones, poblacion o genes a apagar.")


def _finalizar_diseno(modelo, modelo_id, quimico, res, metodo, seed, parametros_extra=None,
                      generar_mapa=False):
    """Valida el umbral y hace el post-proceso de un diseno de buscar_diseno.

    No anuncia exito ni analiza si el diseno minimizado no supera la linea base del WT por
    mas de 1e-6. Devuelve {"genes", "fitness", "linea_base", "exito"}.
    """
    genes = list(res["genes_minimos"])
    fitness = float(res["fitness"])
    linea_base = float(res.get("linea_base", 0.0))
    if fitness <= -1e5:
        console.print("\n[red]ERROR[/red] Ningun diseno conservo el crecimiento minimo exigido "
                      "(fitness = -1e6). Reduce los genes a apagar o revisa el medio.")
        return {"genes": [], "fitness": fitness, "linea_base": linea_base, "exito": False}
    if not _diseno_supera_linea_base(res):
        _rechazar_diseno_en_linea_base(res, metodo)
        return {"genes": genes, "fitness": fitness, "linea_base": linea_base, "exito": False}

    console.print(f"\n[green]OK[/green] {metodo.upper()} completado. Fitness (FVA-min@100%): "
                  f"{fitness:.4f} | linea base del WT: {linea_base:.4f}\n")

    id_uniprot = _taxon_uniprot(modelo_id)
    tabla = Table(title="Genes a apagar (Knockouts)")
    tabla.add_column("ID (BiGG)", style="cyan")
    tabla.add_column("Nombre Real", style="magenta")
    tabla.add_column("Funcion Proteica", style="green")
    for g in genes:
        if g in modelo.genes:
            nombre_local = modelo.genes.get_by_id(g).name
            nombre_real, funcion = (nombre_local, "Modelo local") if (nombre_local and nombre_local != g) else traducir_gen_uniprot(g, id_uniprot)
            tabla.add_row(g, nombre_real, funcion[:50] + "..." if len(funcion) > 50 else funcion)
        else:
            tabla.add_row(g, "Desconocido", "No en modelo")
    console.print(tabla)

    if REPORTE_DISPONIBLE:
        try: generar_documento_markdown(modelo, modelo_id, quimico, genes, fitness)
        except Exception as e: console.print(f"[yellow]WARN[/yellow] Reporte fallo: {e}")
    try: _exportar_resultado_json(modelo_id, quimico, metodo, genes, fitness, seed, parametros_extra or {})
    except Exception as e:
        logging.warning(f"No se pudo exportar el resultado JSON: {e}")
    analisis_profundo(modelo, _detectar_gen_biomasa(modelo), genes, quimico)

    if generar_mapa:
        if MAPA_DISPONIBLE:
            try: generar_mapa_universal(modelo_id, quimico)
            except Exception as e:
                logging.warning(f"No se pudo generar el mapa metabolico: {e}")

    return {"genes": genes, "fitness": fitness, "linea_base": linea_base, "exito": True}


def _seleccionar_medio_y_curacion(modelo_id):
    """Pide medio y curacion al arrancar el menu. Devuelve los arg. para configurar_ambiente."""
    opciones_medio = listar_medios(modelo_id)
    if opciones_medio:
        default = obtener_medio(modelo_id)[0]
        nombre = Prompt.ask("Medio de cultivo", choices=opciones_medio + ["archivo"], default=default)
        if nombre == "archivo":
            nombre_medio, medio = None, None
        else:
            nombre_medio, medio = obtener_medio(modelo_id, nombre)
    else:
        nombre_medio, medio = None, None

    opciones_curacion = listar_curaciones(modelo_id)
    if opciones_curacion:
        nombre = Prompt.ask("Curacion de reacciones", choices=opciones_curacion + ["ninguna"], default="ninguna")
        if nombre == "ninguna":
            nombre_curacion, curacion = None, None
        else:
            nombre_curacion, curacion = obtener_curacion(modelo_id, nombre)
    else:
        nombre_curacion, curacion = None, None
    return nombre_medio, medio, nombre_curacion, curacion


def _ruta_modelo_local(modelo_id):
    """Ruta del archivo del modelo, con el mismo orden de busqueda que cargar_modelo_universal (None si es bundle)."""
    modelo_id = str(modelo_id).strip()
    if modelo_id in _MODELOS_BUNDLED:
        return None
    base = modelo_id[:-4] if modelo_id.endswith(".xml") else modelo_id
    for ruta in (modelo_id, f"{base}.xml", f"modelos/{modelo_id}", f"modelos/{base}.xml"):
        if os.path.isfile(ruta):
            return ruta
    return None


def construir_proveniencia(modelo_id, modelo, ambiente, nombre_medio, gen_biomasa, seed, parametros=None,
                           nombre_curacion=None, curacion=None):
    """Todo lo necesario para reproducir y citar una corrida: version, entorno, modelo (hash), medio y umbral."""
    import cobra as _cobra
    versiones = {"python": platform.python_version(), "plataforma": platform.platform(), "cobra": _cobra.__version__}
    for nombre in ("optlang", "numpy", "pandas"):
        try:
            versiones[nombre] = __import__(nombre).__version__
        except Exception:
            versiones[nombre] = "n/d"
    ruta = _ruta_modelo_local(modelo_id)
    mu_wt = crecimiento_wt(modelo, gen_biomasa)
    return {
        "version_herramienta": __version__,
        "entorno": versiones,
        "solver": modelo.solver.interface.__name__.split(".")[-1],
        "modelo": {"id": modelo_id, "archivo": ruta, "sha256": _sha256_archivo(ruta) if ruta else None,
                   "reacciones": len(modelo.reactions), "metabolitos": len(modelo.metabolites), "genes": len(modelo.genes)},
        "ambiente": ambiente,
        "medio": {"nombre": nombre_medio or "del_archivo_SBML", "efectivo": medio_efectivo(modelo)},
        "curacion": ({"nombre": nombre_curacion or "personalizada", "reacciones": {k: list(v) for k, v in (curacion or {}).items()}}
                     if (nombre_curacion or curacion) else None),
        "biomasa": gen_biomasa,
        "crecimiento": {"mu_wt": mu_wt, "fraccion_minima": FRACCION_CRECIMIENTO_MIN,
                        "mu_minimo_exigido": FRACCION_CRECIMIENTO_MIN * mu_wt},
        "semilla": seed,
        "parametros_busqueda": parametros or {},
        "termodinamica_disponible": TERMODINAMICA_DISPONIBLE,
    }


def _exportar_resultado_json(modelo_id, quimico, metodo, genes, fitness, seed, parametros_extra=None,
                             metricas=None, proveniencia=None, genes_busqueda=None):
    reportes_dir = DIRECTORIO_DATOS / "reportes"
    if not reportes_dir.exists(): reportes_dir.mkdir(parents=True, exist_ok=True)
    fecha = datetime.now()
    resultado = {"fecha": fecha.isoformat(), "modelo": modelo_id, "quimico": quimico, "metodo": metodo, "fitness": round(fitness, 6), "genes_knockout": list(genes), "seed": seed, "parametros": parametros_extra or {}}
    if genes_busqueda is not None and list(genes_busqueda) != list(genes):
        resultado["genes_busqueda"] = list(genes_busqueda)
        resultado["genes_pasajeros"] = [g for g in genes_busqueda if g not in genes]
    if metricas is not None: resultado["metricas"] = metricas
    if proveniencia is not None: resultado["proveniencia"] = proveniencia
    ruta = str(DIRECTORIO_DATOS / "reportes" / f"{metodo}_{modelo_id}_{quimico}_{fecha.strftime('%Y%m%d_%H%M%S')}.json")
    with open(ruta, "w", encoding="utf-8") as f:
        json.dump(resultado, f, indent=2, default=lambda o: float(o) if hasattr(o, "__float__") else str(o))
    fila = {"fecha": fecha.strftime("%Y-%m-%d %H:%M:%S"), "modelo": modelo_id, "quimico": quimico, "metodo": metodo, "fitness": round(fitness, 6), "genes": ";".join(genes), "seed": seed, "metodo_fitness": metodo}
    df = pd.DataFrame([fila])
    df.to_csv(_RUTA_HISTORIAL_CSV, mode="a", header=not os.path.exists(_RUTA_HISTORIAL_CSV), index=False)
    return ruta


def exportar_cepa_sbml(modelo, genes_diseno, ruta_salida, metadatos=None):
    """Aplica los knockouts de `genes_diseno` sobre una copia del modelo, anota
    notas (genes eliminados, medio, curacion, version y metadatos extra) y guarda
    el modelo resultante como SBML (.xml) con cobra.io.write_sbml_model."""
    genes_diseno = list(dict.fromkeys(genes_diseno))
    m = modelo.copy()
    for g in genes_diseno:
        if g in m.genes:
            m.genes.get_by_id(g).knock_out()
    notas = {
        "herramienta": "MetaboEngineer Pro",
        "version": __version__,
        "fecha": datetime.now().isoformat(timespec="seconds"),
        "genes_knockout": genes_diseno,
        "n_knockouts": len(genes_diseno),
    }
    if metadatos:
        for clave, valor in metadatos.items():
            notas[str(clave)] = valor
    m.notes = notas
    m.annotation = {
        "metaboengineer_version": __version__,
        "genes_knockout": ",".join(genes_diseno),
        "fecha": notas["fecha"],
    }
    ruta = Path(ruta_salida)
    if not ruta.suffix:
        ruta = ruta.with_suffix(".xml")
    ruta.parent.mkdir(parents=True, exist_ok=True)
    write_sbml_model(m, str(ruta))
    return str(ruta)


def mostrar_historial():
    if not os.path.exists(_RUTA_HISTORIAL_CSV): return
    df = pd.read_csv(_RUTA_HISTORIAL_CSV)
    if df.empty: return
    console.print(df.tail(10).to_string())


def disenar_cepa_ia(modelo, nombre_organismo, modelo_id, seed=None):
    quimico = Prompt.ask("Quimico objetivo", default="EX_succ_e").strip()
    if quimico not in modelo.reactions: return

    gens = IntPrompt.ask("Generaciones", default=10)
    pop_size = IntPrompt.ask("Poblacion", default=20)
    mutaciones = IntPrompt.ask("Genes a apagar", default=4)

    rng = random.Random(seed)
    res = buscar_diseno(modelo, quimico, mutaciones, gens, pop_size, rng, crossover_split=3)
    return _finalizar_diseno(modelo, modelo_id, quimico, res, "ia", seed,
                            {"gens": gens, "mut": mutaciones})


def optknock_algoritmo(modelo, nombre_organismo, modelo_id, seed=None):
    rng = random.Random(seed)
    quimico = Prompt.ask("Quimico objetivo", default="EX_succ_e").strip()
    if quimico not in modelo.reactions: return

    max_mutaciones = IntPrompt.ask("Genes a apagar?", default=3); generaciones = IntPrompt.ask("Generaciones?", default=15); pop_size = IntPrompt.ask("Poblacion?", default=30)
    gen_biomasa = _detectar_gen_biomasa(modelo)
    modelo.reactions.get_by_id(quimico).bounds = (0, 1000.0)

    genes_candidatos = genes_candidatos_activos(modelo)
    if len(genes_candidatos) < 2: return

    mu_min = _anunciar_umbral(modelo, gen_biomasa)
    _cache_eval = {}
    mejor = _evolucionar(
        genes_candidatos, max_mutaciones, generaciones, pop_size,
        lambda g: evaluar_acoplamiento_fva(modelo, g, quimico, gen_biomasa, _cache=_cache_eval, mu_min=mu_min),
        crossover_split=2,
        rng=rng,
    )

    if mejor["fitness"] <= -1e5:
        console.print("\n[red]ERROR[/red] Ningun diseno conservo el crecimiento minimo exigido (fitness = -1e6). Reduce los genes a apagar o revisa el medio.")
        return mejor

    if mejor["fitness"] > 0:
        console.print(f"\n[green]OK[/green] OptKnock exitoso. Ratio FVA: {mejor['fitness']:.4f}")
        try: _exportar_resultado_json(modelo_id, quimico, "optknock", mejor["genes"], mejor["fitness"], seed)
        except Exception as e:
            logging.warning(f"No se pudo exportar el resultado JSON: {e}")
        analisis_profundo(modelo, gen_biomasa, mejor["genes"], quimico)
    else:
        console.print("\n[red]ERROR[/red] No se encontro acoplamiento.")
        
    return mejor


def optknock_exacto(modelo, nombre_organismo, modelo_id, seed=None):
    """Enumeracion exhaustiva de combinaciones de k genes (no es un MILP). Tope estricto: k <= 3."""
    quimico = Prompt.ask("Quimico objetivo", default="EX_succ_e").strip()
    if quimico not in modelo.reactions: return

    max_knockouts = IntPrompt.ask("Número de genes a apagar (k)?", default=2)
    if max_knockouts > 3:
        raise ValueError(f"k={max_knockouts} excede el tope estricto k<=3 (combinatoria explosiva).")

    gen_biomasa = _detectar_gen_biomasa(modelo)
    modelo.reactions.get_by_id(quimico).bounds = (0, 1000.0)

    mu_min = _anunciar_umbral(modelo, gen_biomasa)   # falla fuerte si el WT no crece
    console.print("\n[cyan]INFO[/cyan] Evaluando combinaciones entre los candidatos activos...")
    sol_wt = modelo.optimize()

    reacciones_activas = [r for r, v in sol_wt.fluxes.items() if abs(v) > UMBRAL_ACTIVO and not r.startswith("EX_")]
    genes_activos = sorted({g.id for r in reacciones_activas if r in modelo.reactions for g in modelo.reactions.get_by_id(r).genes})

    n_genes = len(genes_activos)
    total_combinaciones = math.comb(n_genes, max_knockouts) if n_genes >= max_knockouts else 0
    if total_combinaciones > 2_000_000:
        raise ValueError(
            f"Demasiadas combinaciones exactas ({total_combinaciones:,} > 2_000_000) "
            f"para k={max_knockouts} sobre {n_genes} genes candidatos: reduce k."
        )

    mejor_fitness = -1e6
    mejor_combo = ()
    console.print(f"   -> Evaluando {total_combinaciones:,} combinaciones exactas (k={max_knockouts}, genes={n_genes})...")

    # Iterar directo sobre el iterador: no materializar list(...) de combinaciones.
    for combo in itertools.combinations(genes_activos, max_knockouts):
        # evaluar_bacteria usa un contexto reversible: no copia el modelo en cada combinacion.
        fitness = evaluar_bacteria(modelo, list(combo), quimico, gen_biomasa, mu_min=mu_min)
        if fitness > mejor_fitness:
            mejor_fitness = fitness
            mejor_combo = combo

    if mejor_combo:
        console.print("\n[bold green]Mejor combinación encontrada (enumeración de candidatos)[/bold green]")
        console.print(f"Genes: {', '.join(mejor_combo)}")
        console.print(f"Fitness: {mejor_fitness:.4f}")
        try: _exportar_resultado_json(modelo_id, quimico, "optknock_exacto", list(mejor_combo), mejor_fitness, seed)
        except Exception as e:
            logging.warning(f"No se pudo exportar el resultado JSON: {e}")
        analisis_profundo(modelo, gen_biomasa, list(mejor_combo), quimico)
    else:
        console.print("[red]No se encontró acoplamiento.[/red]")


# Alias retrocompatible para scripts antiguos
optknock_exacto_milp = optknock_exacto


def _optknock_exacto_referencia(modelo, quimico, gen_biomasa, mu_min, k, max_combinaciones):
    """Enumeracion exhaustiva acotada (k <= 3 y comb <= 2_000_000) como referencia exacta de OptKnock.

    Reutiliza `evaluar_bacteria` (contexto reversible: no copia el modelo en cada
    combinacion). Devuelve (genes_exactos, fitness_exacto, "optknock_exacto").
    """
    if k > 3:
        raise ValueError(f"k={k} excede el tope k <= 3 de optknock_exacto.")
    pool = sorted(obtener_genes_no_esenciales(modelo, gen_biomasa))
    n = math.comb(len(pool), k) if len(pool) >= k else 0
    if n > max_combinaciones:
        raise ValueError(
            f"Demasiadas combinaciones exactas ({n:,} > {max_combinaciones:,}) para k={k} "
            f"sobre {len(pool)} genes no esenciales: reduce k o aumenta max_combinaciones."
        )
    mejor_fitness = -1e6
    mejor_combo = ()
    for combo in itertools.combinations(pool, k):
        # evaluar_bacteria usa un contexto reversible: no copia el modelo en cada iteracion.
        fitness = evaluar_bacteria(modelo, list(combo), quimico, gen_biomasa, mu_min=mu_min)
        if fitness > mejor_fitness:
            mejor_fitness = fitness
            mejor_combo = combo
    return list(mejor_combo), mejor_fitness, "optknock_exacto"


def _straindesign_exacto(modelo, quimico, gen_biomasa, mu_min, max_time):
    """Busqueda exacta OptKnock/MCS con straindesign si esta instalado.

    Devuelve (genes_exactos, fitness_exacto, "straindesign") o lanza si straindesign
    no esta disponible / falla (el llamante cae a optknock_exacto).
    """
    import straindesign as _sd

    compute = getattr(_sd, "compute_strain_designs", None)
    if compute is None:
        raise RuntimeError("straindesign no expone compute_strain_designs")

    diseños = None
    for kwargs in ({"target": quimico, "max_time": max_time},
                   {"objective": quimico, "max_time": max_time},
                   {"product": quimico, "max_time": max_time}):
        try:
            diseños = compute(modelo, **kwargs)
            break
        except TypeError:
            continue
    if diseños is None:
        diseños = compute(modelo, quimico, max_time)

    mejor = None
    for d in diseños or []:
        genes = list(getattr(d, "genes", d.get("genes", [])) if not isinstance(d, dict) else d.get("genes", []))
        fitness = float(getattr(d, "fitness", d.get("fitness", -1e6)) if not isinstance(d, dict) else d.get("fitness", -1e6))
        if mejor is None or fitness > mejor[1]:
            mejor = (genes, fitness)
    if mejor is None:
        return [], -1e6, "straindesign"
    return list(mejor[0]), mejor[1], "straindesign"


def comparar_con_metodo_exacto(modelo, quimico, genes_ga, k, mu_min=None, max_time=60,
                               max_combinaciones=2_000_000, gen_biomasa=None):
    """Compara el diseno del GA (genes_ga) frente al optimo exacto de k knockouts.

    a) Si straindedesign está instalado, ejecuta una busqueda exacta OptKnock/MCS
       (straindesign.compute_strain_designs) con max_time sobre el mismo medio y mu_min.
    b) Si no, usa optknock_exacto acotado (k <= 3 y comb <= 2_000_000) como referencia
       exacta en modelos pequeños (p. ej. textbook).

    Devuelve {"metodo_exacto", "genes_exactos", "fitness_exacto", "fitness_ga",
    "brecha_optimalidad"} donde brecha_optimalidad = fitness_exacto - fitness_ga.
    """
    if gen_biomasa is None:
        gen_biomasa = _detectar_gen_biomasa(modelo)
    if mu_min is None:
        mu_min = crecimiento_minimo(modelo, gen_biomasa)
    if quimico not in modelo.reactions:
        raise ValueError(f"El quimico objetivo '{quimico}' no existe en el modelo.")
    modelo = modelo.copy()
    modelo.reactions.get_by_id(quimico).bounds = (0.0, 1000.0)

    fitness_ga = evaluar_bacteria(modelo, list(genes_ga), quimico, gen_biomasa, mu_min=mu_min)

    try:
        import straindesign as _sd  # noqa: F401
    except Exception:
        _sd = None

    if _sd is not None:
        try:
            genes_exactos, fitness_exacto, metodo = _straindesign_exacto(modelo, quimico, gen_biomasa, mu_min, max_time)
        except Exception as e:
            logging.warning(f"straindens fallo ({e}): se usa optknock_exacto como referencia exacta.")
            genes_exactos, fitness_exacto, metodo = _optknock_exacto_referencia(modelo, quimico, gen_biomasa, mu_min, k, max_combinaciones)
    else:
        genes_exactos, fitness_exacto, metodo = _optknock_exacto_referencia(modelo, quimico, gen_biomasa, mu_min, k, max_combinaciones)

    brecha = round(float(fitness_exacto) - float(fitness_ga), 6)
    return {
        "metodo_exacto": metodo,
        "genes_exactos": [str(g) for g in genes_exactos],
        "fitness_exacto": round(float(fitness_exacto), 6),
        "fitness_ga": round(float(fitness_ga), 6),
        "brecha_optimalidad": brecha,
    }


def analisis_integral(modelo, nombre_organismo, modelo_id, seed=None):
    quimico = Prompt.ask("Quimico objetivo", default="EX_succ_e").strip()
    if quimico not in modelo.reactions: return

    gens = IntPrompt.ask("Generaciones", default=10)
    pop_size = IntPrompt.ask("Poblacion", default=20)
    mutaciones = IntPrompt.ask("Genes a apagar", default=4)

    rng = random.Random(seed)
    res = buscar_diseno(modelo, quimico, mutaciones, gens, pop_size, rng, crossover_split=3)
    return _finalizar_diseno(modelo, modelo_id, quimico, res, "integral", seed, {}, generar_mapa=True)


def main():
    console.clear(); console.print(Panel.fit(f"[bold green]MetaboEngineer Pro v{__version__}[/bold green]", style="bold green"))
    setup_logger(); _sincronizar_indice()

    console.print("\n[bold]Selecciona el organismo base:[/bold]")
    for key, val in ORGANISMOS.items(): console.print(f"  {key}. {val['nombre']}")

    cacheados = listar_modelos_cacheados()
    claves_cache = []
    if cacheados:
        console.print("\n[bold cyan]Modelos en cache:[/bold cyan]")
        for i, (mid, meta) in enumerate(cacheados.items(), start=1):
            console.print(f"  \\[c{i}] {mid} — {meta['reacciones']} reacciones")
            claves_cache.append(f"c{i}")
        claves_cache.append("c0"); console.print("  \\[c0] Seleccion normal")

    try:
        opcion = Prompt.ask("Opcion", choices=list(ORGANISMOS.keys()) + claves_cache, default="2")
    except (EOFError, KeyboardInterrupt): return

    if opcion.startswith("c") and opcion != "c0":
        modelo_id = list(cacheados.keys())[int(opcion[1:]) - 1]
        nombre_organismo = modelo_id
    else:
        if opcion == "c0": opcion = Prompt.ask("Opcion", choices=list(ORGANISMOS.keys()), default="2")
        OTRO_KEY = next((k for k, v in ORGANISMOS.items() if v["id"] is None), None)
        if opcion == OTRO_KEY:
            modelo_id = Prompt.ask("ID del modelo").strip()
            if not modelo_id: return
            nombre_organismo = modelo_id
        else:
            modelo_id = ORGANISMOS[opcion]["id"]
            nombre_organismo = ORGANISMOS[opcion]["nombre"]

    ambiente = Prompt.ask("Condición ambiental", choices=["aerobio", "anaerobio"], default="aerobio")
    seed = preguntar_seed()

    with console.status("[bold yellow]Cargando modelo...[/bold yellow]"):
        try:
            modelo, msg = cargar_modelo_universal(modelo_id)
        except Exception as e:
            console.print(Panel(str(e), title="ERROR", border_style="red")); return
    console.print(f"[green]OK[/green] {msg} | {len(modelo.reactions)} reacciones\n")

    try:
        nombre_medio, medio, nombre_curacion, curacion = _seleccionar_medio_y_curacion(modelo_id)
        modelo = configurar_ambiente(modelo, ambiente, medio=medio, nombre_medio=nombre_medio,
                                     curacion=curacion, nombre_curacion=nombre_curacion)
    except Exception as e:
        console.print(Panel(str(e), title="ERROR", border_style="red")); return

    while True:
        console.print(f"\n[bold]--- MENU (v{__version__}) ---[/bold]")
        console.print("1. FBA | 2. IA | 3. Integral | 4. Historial | 5. Limpiar Cache | 6. Inyectar Cafeína | 7. Enumeración Exhaustiva (k≤2) | 8. Salir")
        try:
            op = Prompt.ask("\nSelecciona una opcion", choices=["1", "2", "3", "4", "5", "6", "7", "8"])
        except (EOFError, KeyboardInterrupt): break

        if op == "1":
            try:
                sol = modelo.optimize()
                if sol.status == 'optimal': console.print(f"[green]OK[/green] Crecimiento: {sol.objective_value:.4f} h-1")
            except Exception as e:
                console.print(Panel(str(e), title="ERROR", border_style="red"))
        elif op == "2":
            try: disenar_cepa_ia(modelo, nombre_organismo, modelo_id, seed)
            except Exception as e: console.print(Panel(str(e), title="ERROR", border_style="red"))
        elif op == "3":
            try: analisis_integral(modelo, nombre_organismo, modelo_id, seed)
            except Exception as e: console.print(Panel(str(e), title="ERROR", border_style="red"))
        elif op == "4": mostrar_historial()
        elif op == "5": limpiar_cache_uniprot()
        elif op == "6":
            modelo, _ = inyectar_ruta_heterologa(modelo, "EX_caft_e")
            console.print("[green]OK[/green] Ruta de cafeína inyectada.")
        elif op == "7":
            try: optknock_exacto(modelo, nombre_organismo, modelo_id, seed)
            except Exception as e: console.print(Panel(str(e), title="ERROR", border_style="red"))
        elif op == "8": break


if __name__ == "__main__":
    main()

def _detectar_biomasa(modelo):
    for r in modelo.reactions:
        if "biomass" in r.id.lower() or "growth" in r.id.lower():
            return r.id
    return None


def analizar_sensibilidad(modelo, quimico, genes_diseno, captaciones=(5.0, 10.0, 15.0),
                          fracciones_crecimiento=(0.05, 0.10, 0.25, 0.50),
                          factores_atpm=(0.5, 1.0, 1.5)):
    genes_diseno = list(genes_diseno)
    modelo0 = modelo.copy()
    gen_biomasa = _detectar_biomasa(modelo0)
    carbon_rxn = "EX_glc__D_e" if "EX_glc__D_e" in [r.id for r in modelo0.reactions] else None
    if carbon_rxn is None:
        cands = [r for r in modelo0.exchanges if r.lower_bound < 0]
        carbon_rxn = cands[0].id if cands else None
    atpm_id = "ATPM" if "ATPM" in [r.id for r in modelo0.reactions] else None

    def mu_wt(carbon_val, atpm_factor, base_model):
        mc = base_model.copy()
        with mc:
            if carbon_rxn:
                mc.reactions.get_by_id(carbon_rxn).lower_bound = -carbon_val
            if atpm_id:
                r = mc.reactions.get_by_id(atpm_id)
                r.lower_bound = r.lower_bound * atpm_factor
            mc.objective = gen_biomasa
            sol = mc.optimize()
            return float(sol.objective_value) if sol.status == "optimal" and sol.objective_value is not None else 0.0

    escenarios = []
    base_carbon = 10.0
    # captaciones
    for c in captaciones:
        mw = mu_wt(c, 1.0, modelo0)
        mu_min = 0.10 * mw
        mc = modelo0.copy()
        with mc:
            if carbon_rxn:
                mc.reactions.get_by_id(carbon_rxn).lower_bound = -c
            for g in genes_diseno:
                mc.genes.get_by_id(g).knock_out()
            mc.reactions.get_by_id(gen_biomasa).lower_bound = mu_min
            mc.objective = quimico
            mc.objective_direction = "min"
            sol = mc.optimize()
            prod = float(sol.objective_value) if sol.status == "optimal" and sol.objective_value is not None else 0.0
            escenarios.append({"tipo": "captacion_carbono", "captacion": c, "mu_wt": mw,
                              "produccion_garantizada": round(max(0.0, prod), 6),
                              "supera_linea_base": prod > 0})
    # fracciones
    for f in fracciones_crecimiento:
        mw = mu_wt(base_carbon, 1.0, modelo0)
        mu_min = f * mw
        mc = modelo0.copy()
        with mc:
            if carbon_rxn:
                mc.reactions.get_by_id(carbon_rxn).lower_bound = -base_carbon
            for g in genes_diseno:
                mc.genes.get_by_id(g).knock_out()
            mc.reactions.get_by_id(gen_biomasa).lower_bound = mu_min
            mc.objective = quimico
            mc.objective_direction = "min"
            sol = mc.optimize()
            prod = float(sol.objective_value) if sol.status == "optimal" and sol.objective_value is not None else 0.0
            escenarios.append({"tipo": "fraccion_crecimiento", "fraccion": f, "mu_wt": mw,
                              "produccion_garantizada": round(max(0.0, prod), 6),
                              "supera_linea_base": prod > 0})
    # atpm
    for factor in factores_atpm:
        mw = mu_wt(base_carbon, factor, modelo0)
        mu_min = 0.10 * mw
        mc = modelo0.copy()
        with mc:
            if carbon_rxn:
                mc.reactions.get_by_id(carbon_rxn).lower_bound = -base_carbon
            if atpm_id:
                r = mc.reactions.get_by_id(atpm_id); r.lower_bound = r.lower_bound * factor
            for g in genes_diseno:
                mc.genes.get_by_id(g).knock_out()
            mc.reactions.get_by_id(gen_biomasa).lower_bound = mu_min
            mc.objective = quimico
            mc.objective_direction = "min"
            sol = mc.optimize()
            prod = float(sol.objective_value) if sol.status == "optimal" and sol.objective_value is not None else 0.0
            escenarios.append({"tipo": "atpm", "factor_atpm": factor, "mu_wt": mw,
                              "produccion_garantizada": round(max(0.0, prod), 6),
                              "supera_linea_base": prod > 0})
    return {"escenarios": escenarios, "mu_wt": None, "mu_diseno": None,
            "produccion_garantizada": None, "supera_linea_base": None}

def preflight_modelo(modelo, verificar_bloqueadas=True):
    """Chequeo 0: inspecciona el modelo sin modificarlo y devuelve dict de calidad."""
    internas = []
    excluidas = set(list(getattr(modelo, "exchanges", [])) + list(getattr(modelo, "demands", [])) + list(getattr(modelo, "sinks", [])))
    for r in modelo.reactions:
        if r in excluidas:
            continue
        if "biomass" in r.id.lower():
            continue
        internas.append(r)

    from cobra.manipulation.validate import check_mass_balance as _cmb
    desbalance = _cmb(modelo)
    desb_ids = []
    for r in internas:
        if r in desbalance:
            desb_ids.append(r.id)

    bloqueadas = []
    if verificar_bloqueadas:
        try:
            from cobra.flux_analysis import find_blocked_reactions
            bloqueadas = list(find_blocked_reactions(modelo))
        except Exception:
            bloqueadas = []

    ciclos = []
    for r in internas:
        if r.lower_bound < 0 and r.upper_bound > 0:
            met_ids = " ".join(m.id for m in r.metabolites).lower()
            if ("atp" in met_ids or "nad" in met_ids or "amid" in r.id.lower()
                    or "hydrol" in r.id.lower() or "amidase" in r.id.lower()):
                ciclos.append(r.id)

    resumen = "OK"
    msgs = []
    if desb_ids:
        resumen = "WARN"
        msgs.append(f"{len(desb_ids)} reacciones internas desbalanceadas")
    if bloqueadas:
        if resumen == "OK":
            resumen = "WARN"
        msgs.append(f"{len(bloqueadas)} reacciones bloqueadas")
    if ciclos:
        if resumen == "OK":
            resumen = "WARN"
        msgs.append(f"{len(ciclos)} posibles ciclos futiles")

    return {
        "reacciones_desbalanceadas": desb_ids,
        "reacciones_bloqueadas": {"cantidad": len(bloqueadas), "ids": list(bloqueadas)},
        "posibles_ciclos_futiles": ciclos,
        "resumen_estado": resumen,
        "mensajes": msgs,
    }
