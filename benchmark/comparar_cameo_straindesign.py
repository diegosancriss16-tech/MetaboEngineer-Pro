"""Benchmark comparativo cameo / straindesign / MetaboEngineer-Pro (Protocolo Seccion B)."""
import argparse
import json
import logging
import os
import sys
import subprocess
import time
from collections import Counter
from datetime import datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import metabo_engineer as me
try:
    import medios as med
except Exception:
    med = None

# Compat para cameo con numpy >= 1.24 (numpy.trapz se elimino) y collections.abc.
# Debe ejecutarse ANTES de importar cameo: su __init__ importa numpy.trapz en tiempo de carga.
import numpy as _np
if not hasattr(_np, "trapz"):
    _np.trapz = getattr(_np, "trapezoid", None)
import collections as _col
if not hasattr(_col, "Mapping"):
    import collections.abc as _abc  # py>=3.10 compat para cameo/grako viejos
    _col.Mapping = _abc.Mapping

try:
    import cameo
    CAMEO_OK = True
except Exception as e:  # pragma: no cover
    cameo = None
    CAMEO_OK = False
    CAMEO_ERR = repr(e)

try:
    import straindesign as sd
    STRAINDESIGN_OK = True
except Exception as e:  # pragma: no cover
    sd = None
    STRAINDESIGN_OK = False
    STRAINDESIGN_ERR = repr(e)


ESCENARIOS = {
    "icn900": {
        "modelo": "modelos/iCN900.xml",
        "producto": "EX_ac_e",
        "ambiente": "anaerobio",
        "medios": ["cdmm_like", "mdm"],
        "curaciones": [None, "amid_irreversible"],
    },
    "iml1515": {
        "modelo": "modelos/iML1515.xml",
        "producto": "EX_succ_e",
        "ambiente": "anaerobio",
        "medios": [None],
        "curaciones": [None],
    },
    "textbook": {
        # Modelo de prueba de COBRApy (e_coli_core); no hay archivo XML propio.
        "modelo": "textbook",
        "producto": "EX_lac__D_e",
        "ambiente": "anaerobio",
        "medios": [None],
        "curaciones": [None],
    },
}


def linea_base(modelo, producto, ambiente, medio, curacion):
    modelo_id = getattr(modelo, "id", "") or ""
    if isinstance(medio, str) and med is not None:
        try:
            _nombre_medio, medio = med.obtener_medio(modelo_id, medio)
        except Exception:
            medio = None
    if isinstance(curacion, str):
        try:
            _nombre_curacion, curacion = me.obtener_curacion(getattr(modelo, "id", None) or "", curacion)
        except Exception:
            curacion = None
    modelo = me.configurar_ambiente(modelo, ambiente, medio=medio, curacion=curacion) if hasattr(me, "configurar_ambiente") else modelo
    try:
        biomasa = me._detectar_gen_biomasa(modelo)
    except Exception:
        biomasa = "BIOMASS_Ec_iML1515_core_75p37M" if "iML" in getattr(modelo, "id", "") else "BIOMASS__5"
    lb = me.linea_base_wt(modelo, producto, biomasa)
    return modelo, biomasa, lb


def _genes_de_diseno(d):
    """Extrae una lista de IDs de genes de un diseno de cualquier herramienta."""
    if d is None:
        return None
    if isinstance(d, (str, bytes)):
        return None
    if isinstance(d, (list, tuple, set, frozenset)):
        return [str(g) for g in d]
    if isinstance(d, dict):
        for clave in ("genes_minimos", "genes", "gene_ids", "knockouts", "kos", "gene_list", "genes_busqueda"):
            v = d.get(clave)
            if v is None:
                continue
            if isinstance(v, (str, bytes)):
                return [str(v)]
            if isinstance(v, (list, tuple, set, frozenset)):
                return [str(g) for g in v]
            return [str(v)]
    for attr in ("genes_minimos", "genes", "gene_ids", "knockouts", "gene_list"):
        v = getattr(d, attr, None)
        if v is None:
            continue
        if isinstance(v, (str, bytes)):
            return [str(v)]
        if isinstance(v, (list, tuple, set, frozenset)):
            return [str(g) for g in v]
        return [str(v)]
    return None


def _resolver_genes(modelo, genes):
    """Resuelve identificadores de genetico; acepta tambien nombres de gen.

    StrainDesign puede devolver nombres de gen (p. ej. 'gltA') en lugar de IDs
    (p. ej. 'b1241'); se resuelven por nombre cuando el mapeo es univoco.
    """
    resueltos = []
    for g in genes:
        if g in modelo.genes:
            resueltos.append(g)
            continue
        iguales = [gen.id for gen in modelo.genes if getattr(gen, "name", None) == g]
        if len(iguales) == 1:
            resueltos.append(iguales[0])
        else:
            resueltos.append(g)
    return resueltos


def _max_produccion_con_crecimiento(m, producto, biomasa, mu_min, fraccion_optimo):
    """Dentro de un contexto de modelo (ya con knockouts): maximo de `producto` exigiendo crecimiento
    >= max(mu_min, fraccion_optimo * crecimiento_maximo_del_propio_modelo). 0.0 si no es viable."""
    m.objective = biomasa
    m.objective_direction = "max"
    sol_biomasa = m.optimize()
    if not (sol_biomasa.status == "optimal" and sol_biomasa.objective_value is not None
            and sol_biomasa.objective_value >= mu_min - 1e-9):
        return 0.0
    exigido = max(float(mu_min), float(fraccion_optimo) * float(sol_biomasa.objective_value))
    m.reactions.get_by_id(biomasa).lower_bound = exigido
    m.objective = producto
    m.objective_direction = "max"
    sol_prod = m.optimize()
    if sol_prod.status == "optimal" and sol_prod.objective_value is not None:
        return round(max(0.0, float(sol_prod.objective_value)), 6)
    return 0.0


def evaluar_criterio_optimista(modelo, producto, biomasa, genes, mu_min, fraccion_optimo=1.0):
    """Criterio B (optimista): apaga los genes y maximiza la produccion exigiendo que el mutante crezca
    al menos `fraccion_optimo` de SU PROPIO crecimiento maximo (y nunca menos que mu_min).

    Con fraccion_optimo=1.0 es la produccion maxima compatible con el crecimiento optimo del mutante:
    siempre >= criterio A (FVA-minimo), y comparable con `linea_base_b` (mismo calculo sin knockouts).
    Devuelve 0.0 si el mutante no es viable. No modifica el criterio A (evaluar_bacteria).
    """
    if isinstance(genes, str):
        genes = [genes]
    genes = [str(g) for g in (genes or [])]
    genes = _resolver_genes(modelo, genes)
    if not genes:
        return 0.0
    try:
        with modelo as m:
            for g in genes:
                m.genes.get_by_id(g).knock_out()
            return _max_produccion_con_crecimiento(m, producto, biomasa, float(mu_min or 0.0), fraccion_optimo)
    except Exception:  # defensa del evaluador optimista: no viable => 0.0
        return 0.0


def linea_base_b(modelo, producto, biomasa, mu_min, fraccion_optimo=1.0):
    """Linea base del criterio B: el MISMO calculo que `evaluar_criterio_optimista` sin ningun knockout
    (silvestre). Un diseno solo mejora si supera este valor, no el techo ni la linea base de A."""
    try:
        with modelo as m:
            return _max_produccion_con_crecimiento(m, producto, biomasa, float(mu_min or 0.0), fraccion_optimo)
    except Exception:
        return 0.0


def calcular_techo(modelo, producto, mu_min):
    """Techo del criterio B: maximizar `producto` sin knockouts con crecimiento >= mu_min.

    No modifica el modelo de entrada. Lanza ValueError si el producto no existe y
    devuelve 0.0 si el problema no es viable con ese umbral de crecimiento.
    """
    if producto not in modelo.reactions:
        raise ValueError(f"El producto '{producto}' no existe en el modelo.")
    mu_min = float(mu_min)
    m = modelo.copy()
    biomasa = me._detectar_gen_biomasa(m)
    m.reactions.get_by_id(biomasa).lower_bound = max(0.0, mu_min)
    m.objective = producto
    m.objective_direction = "max"
    sol = m.optimize()
    if sol.status == "optimal" and sol.objective_value is not None:
        return round(max(0.0, float(sol.objective_value)), 6)
    return 0.0


def evaluar_diseno(modelo, producto, biomasa, genes, mu_min, lb, lb_b=None):
    """Reevalua un diseno con me.evaluar_bacteria (criterio A) y criterio B (optimista).

    `lb` es la linea base de A; `lb_b` la de B (por defecto, igual que `lb`, por compatibilidad)."""
    lb_b = float(lb or 0.0) if lb_b is None else float(lb_b)
    if isinstance(genes, str):
        genes = [genes]
    genes = [str(g) for g in (genes or [])]
    genes = _resolver_genes(modelo, genes)
    registro = {"genes": genes, "produccion": 0.0, "produccion_max": 0.0, "mejora": 0.0 - float(lb or 0.0),
                "mejora_max": 0.0 - lb_b,
                "valido": False, "valido_max": False, "rev_artefacto": None, "rev_dependiente": False, "error": None}
    if not genes:
        return registro
    try:
        produccion = float(me.evaluar_bacteria(modelo, list(genes), producto, biomasa, mu_min=mu_min) or 0.0)
    except Exception as e:  # pragma: no cover - defensa del evaluador
        registro["error"] = repr(e)
        return registro
    produccion_max = float(evaluar_criterio_optimista(modelo, producto, biomasa, list(genes), mu_min) or 0.0)
    registro["produccion"] = round(produccion, 6)
    registro["produccion_max"] = round(produccion_max, 6)
    mejora = produccion - float(lb or 0.0)
    registro["mejora"] = round(mejora, 6)
    mejora_max = produccion_max - lb_b
    registro["mejora_max"] = round(mejora_max, 6)
    registro["valido"] = mejora > 1e-9
    registro["valido_max"] = mejora_max > 1e-9
    try:
        r = me.analisis_reversibilidad(modelo, producto, biomasa, list(genes), mu_min=mu_min)
        # None = no verificado (la verificacion no pudo calcularse), nunca se almacena como False.
        registro["rev_artefacto"] = r.get("artefacto_probable")
        registro["rev_dependiente"] = bool(r.get("dependiente", False))
    except Exception as e:  # pragma: no cover - defensa del analisis de reversibilidad
        logging.warning(f"analisis_reversibilidad fallo para {genes}: {e}")
    return registro


def juez_unico(disenos, modelo, producto, biomasa, lb, mu_min, lb_b=None):
    out = []
    for d in disenos:
        out.append(evaluar_diseno(modelo, producto, biomasa, _genes_de_diseno(d), mu_min, lb, lb_b=lb_b))
    return out


def _reproducibilidad(runs):
    """Fraccion de disenes unicos hallados en 2 o mas ejecuciones independientes."""
    apariciones = Counter()
    for run in runs:
        for gs in {frozenset(g) for g in (run or []) if g}:
            apariciones[gs] += 1
    unicos = len(apariciones)
    if unicos == 0:
        return 0.0
    reproducibles = sum(1 for c in apariciones.values() if c >= 2)
    return reproducibles / unicos


def _fila(herramienta, escenario, medio, curacion, runs, tiempo_s, modelo, producto, biomasa, mu_min, lb,
          estado_notas="", techo=None, lb_b=None):
    evaluados = []
    vistos = set()
    for run in runs:
        for genes in (run or []):
            if genes:
                clave = frozenset(str(g) for g in genes)
                if clave in vistos:
                    continue
                vistos.add(clave)
                evaluados.append(evaluar_diseno(modelo, producto, biomasa, genes, mu_min, lb, lb_b=lb_b))
    n = len(evaluados)
    con_error = [e for e in evaluados if e.get("error")]
    if n and len(con_error) == n:    # un 0.0 por error del juez NO es una produccion de 0.0
        estado_notas = f"no se pudo comparar (los {n} disenos no se pudieron evaluar: {con_error[0]['error']})"
    elif con_error:
        estado_notas = (str(estado_notas or "") + f" {len(con_error)} de {n} disenos con error de evaluacion").strip()
    # "no se pudo comparar" => no hay metricas numericas honestas que reportar: "—" en lugar de ceros engañosos.
    sin_metricas = n == 0 or str(estado_notas or "").startswith("no se pudo comparar")
    if not sin_metricas:
        tasa = 100.0 * sum(1 for e in evaluados if e["valido"]) / n
        tasa_b = 100.0 * sum(1 for e in evaluados if e["valido_max"]) / n
        mejor = max(e["produccion"] for e in evaluados)
        mejor_b = max(e["produccion_max"] for e in evaluados)
        frac_dep = sum(1 for e in evaluados if e["rev_dependiente"]) / n
        arte_verificados = [e for e in evaluados if e["rev_artefacto"] is not None]
        frac_arte = (sum(1 for e in arte_verificados if e["rev_artefacto"]) / len(arte_verificados)) if arte_verificados else None
        reprod = _reproducibilidad(runs)
    else:
        tasa = mejor = tasa_b = mejor_b = frac_dep = frac_arte = reprod = None
    porcentaje_techo = None
    if techo is not None and float(techo) > 0 and mejor_b is not None:
        porcentaje_techo = round(100.0 * float(mejor_b) / float(techo), 2)
    medio_disp = medio if medio is not None else "anaerobio"
    if escenario == "icn900":
        escenario_medio = f"{escenario} / {medio_disp} ({'sin curacion' if not curacion else curacion})"
    else:
        escenario_medio = f"{escenario} / {medio_disp}"
    return {
        "herramienta": herramienta,
        "escenario": escenario,
        "medio": medio,
        "curacion": curacion,
        "escenario_medio": escenario_medio,
        "disenos": evaluados,
        "disenos_evaluados": int(n),
        "tasa_mayor_base": None if tasa is None else round(float(tasa), 2),
        "tasa_mayor_base_b": None if tasa_b is None else round(float(tasa_b), 2),
        "dep_reversibilidad": None if frac_dep is None else round(float(frac_dep), 4),
        "artefacto_probable": None if frac_arte is None else round(float(frac_arte), 4),
        "mejor_produccion": None if mejor is None else round(float(mejor), 6),
        "mejor_produccion_b": None if mejor_b is None else round(float(mejor_b), 6),
        "techo": None if techo is None else round(float(techo), 6),
        "porcentaje_techo": porcentaje_techo,
        "linea_base_b": None if techo is None else round(float(techo), 6),
        "reproducibilidad": None if reprod is None else round(float(reprod), 4),
        "tiempo_s": round(float(tiempo_s), 4),
        "estado_notas": estado_notas,
    }


def _parsear_genes_cameo(v):
    """Lista PLANA de IDs de gen a partir de una celda de cameo. Acepta lista/tupla/conjunto, estructuras
    ANIDADAS (cameo 0.13.6 entrega p. ej. (('CD630_31700',),): antes str(g) de la tupla interna daba
    "('CD630_31700',)" como gen inexistente) y texto como "('s0001', 'b3736')"."""
    import re
    vacios = ("nan", "none", "")
    if v is None:
        return []
    if isinstance(v, str):
        txt = v.strip()
        if "'" in txt or '"' in txt:
            v = re.findall(r"""['"]([^'"]+)['"]""", txt)          # "('a', 'b')", "frozenset({'a'})", '["a"]'
        else:
            v = [t for t in re.split(r"[\s,;()\[\]{}]+", txt) if t]
        # un texto que ya es un ID suelto es la hoja de la recursion
        return [t for t in v if t.lower() not in vacios]
    if isinstance(v, (list, tuple, set, frozenset)):
        out = []
        for g in v:
            out.extend(_parsear_genes_cameo(g))
        return out
    return [str(v)] if str(v).lower() not in vacios else []


def _ejecutar_cameo(modelo, producto, semilla, max_evaluations=500, max_knockouts=4, biomasa=None, substrate=None):
    try:
        import cobra.manipulation.delete as _cobra_delete
        if not hasattr(_cobra_delete, "find_gene_knockout_reactions"):
            import re as _re  # cobra >= 0.29 elimino este helper: reposicion lo indispensable para OptGene
            def _find_gene_knockout_reactions(model, genes=None, reaction_list=None):
                if reaction_list is None:
                    reaction_list = model.reactions
                knockouts = set(genes or [])
                resultado = []
                for rxn in reaction_list:
                    rule = (rxn.gene_reaction_rule or "").strip()
                    if not rule:
                        continue
                    expresion = []
                    for tok in _re.findall(r"\(|\)|and|or|not|[^\s\(\)]+", rule, flags=_re.I):
                        t = tok.lower()
                        if t in ("and", "or", "not"):
                            expresion.append(t)
                        elif tok in ("(", ")"):
                            expresion.append(tok)
                        else:
                            activo = any(g.id == tok for g in rxn.genes) and tok not in knockouts
                            expresion.append("True" if activo else "False")
                    try:
                        activo_reaccion = eval(" ".join(expresion), {"__builtins__": {}}, {})
                    except Exception:
                        continue
                    if not activo_reaccion:
                        resultado.append(rxn)
                return resultado
            _cobra_delete.find_gene_knockout_reactions = _find_gene_knockout_reactions
        try:
            from cameo.strain_design.heuristic.evolutionary.optimization import OptGene
        except Exception:
            from cameo.strain_design import OptGene
        if substrate is None:
            for candidato in ("EX_glc__D_e", "EX_glc__D__e", "EX_glc_e"):
                if candidato in modelo.reactions:
                    substrate = candidato
                    break
        opt = OptGene(model=modelo)
        res = opt.run(target=producto, biomass=biomasa, substrate=substrate, max_evaluations=max_evaluations,
                      max_knockouts=max_knockouts, seed=semilla)
        disenos = []
        df = getattr(res, "data_frame", None)
        if df is not None and len(df):
            col = "genes" if "genes" in df.columns else ("knockouts" if "knockouts" in df.columns else None)
            if col is not None:
                for v in df[col]:
                    if v is None:
                        continue
                    genes = _parsear_genes_cameo(v)
                    if genes:
                        disenos.append(genes)
        return disenos, None, None
    except Exception as e:
        return [], "ERROR_CAMEO", repr(e)



def _ejecutar_straindesign(modelo_o_path, producto, biomasa, k_exact, timeout=90):
    import tempfile
    tmp_path = None
    try:
        if isinstance(modelo_o_path, str):
            modelo_path = modelo_o_path
        else:
            import cobra as _cobra
            _fd, tmp_path = tempfile.mkstemp(suffix=".xml")
            os.close(_fd)
            _cobra.io.write_sbml_model(modelo_o_path, tmp_path)
            modelo_path = tmp_path

        def _run(max_cost):
            script = (
                "import cobra, straindesign as sd, json, sys\n"
                "m = cobra.io.read_sbml_model(%r)\n"
                "module = sd.SDModule(m, 'optknock', inner_objective=%r, outer_objective=%r)\n"
                "sols = sd.compute_strain_designs(m, sd_modules=[module], max_cost=%d, time_limit=60, gene_kos=True, compress=True)\n"
                "out = []\n"
                "for g in getattr(sols, 'gene_sd', []) or []:\n"
                "    genes = None\n"
                "    if isinstance(g, dict):\n"
                "        genes = [k for k, v in g.items() if isinstance(v, (int, float)) and v < 0]\n"
                "        if not genes:\n"
                "            genes = list(g.keys())\n"
                "    if genes is None and isinstance(g, (list, tuple, set, frozenset)):\n"
                "        genes = list(g)\n"
                "    if genes is None:\n"
                "        genes = getattr(g, 'genes', None)\n"
                "    if genes is None:\n"
                "        genes = getattr(g, 'gene_ids', None)\n"
                "    if genes is not None:\n"
                "        out.append([str(x) for x in genes])\n"
                "print(json.dumps(out))\n"
            ) % (modelo_path, biomasa, producto, max_cost)
            try:
                cp = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=timeout)
                if cp.returncode != 0:
                    return [], "CRASH_SOLVER", (cp.stderr or cp.stdout or "").strip()
                try:
                    return json.loads((cp.stdout or "[]").strip() or "[]"), None, None
                except Exception as e:
                    return [], "PARSE_SOLUTIONS", repr(e)
            except subprocess.TimeoutExpired:
                return [], "CRASH_SOLVER", "timeout"
            except Exception as e:
                return [], "CRASH_SOLVER", repr(e)

        disenos, estado, mensaje = _run(k_exact)
        if not disenos and k_exact != 3:
            disenos2, estado2, mensaje2 = _run(3)
            if disenos2:
                disenos, estado, mensaje = disenos2, None, None
            elif estado is None:
                estado, mensaje = estado2, mensaje2
        return disenos, estado, mensaje
    finally:
        if tmp_path:
            try:
                os.remove(tmp_path)
            except OSError:
                pass


def generar_reporte(resultados, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    json_path = os.path.join(out_dir, f"comparacion_{ts}.json")
    md_path = os.path.join(out_dir, f"comparacion_{ts}.md")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(resultados, f, indent=2, default=str)
    lineas = [
        "# Comparacion de herramientas",
        "",
        "| Escenario / Medio | Herramienta | Disenos evaluados | Tasa > base (criterio A) | Tasa > base (criterio B) | Dep. reversibilidad (%) | Artefacto probable (%) | Produccion garantizada (criterio A) | Produccion maxima (criterio B) | Techo | % del techo | Reproducibilidad | Tiempo (s) | Estado / Notas |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in resultados:
        def num(k, d=0.0):
            v = r.get(k, d)
            if v is None:
                    return "-"
            try:
                if v == -1000000.0 or v == -1000000:
                    return "-"
            except Exception:
                pass
            return v
        lineas.append(
            f"| {r.get('escenario_medio') or ''} | {r.get('herramienta')} | {num('disenos_evaluados')} | "
            f"{num('tasa_mayor_base')} | {num('tasa_mayor_base_b')} | {num('dep_reversibilidad')} | {num('artefacto_probable')} | "
            f"{num('mejor_produccion')} | {num('mejor_produccion_b')} | {num('techo')} | {num('porcentaje_techo')} | {num('reproducibilidad')} | {num('tiempo_s')} | {num('estado_notas', '')} |"
        )
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lineas) + "\n")
    return json_path, md_path


def run_escenario(nombre, semillas, k_heur=4, k_exact=2):
    cfg = ESCENARIOS[nombre]
    cfg_modelo = cfg["modelo"]
    if cfg_modelo == "textbook":
        from cobra.io import load_model
        modelo_path = None
        modelo_base = load_model("textbook")
    else:
        modelo_path = os.path.join(ROOT, cfg_modelo)
        modelo_base = me.cargar_modelo_universal(modelo_path)[0]
    resultados = []
    for medio in cfg["medios"]:
        for cur in cfg["curaciones"]:
            modelo = modelo_base.copy()
            modelo, biomasa, lb = linea_base(modelo, cfg["producto"], cfg["ambiente"], medio, cur)
            try:
                with modelo:
                    modelo.objective = biomasa
                    sol_wt = modelo.optimize()
                mu_wt = float(sol_wt.objective_value or 0.0)
            except Exception:
                mu_wt = float(lb or 0.0)
            mu_min = 0.1 * mu_wt if mu_wt > 0 else 0.0
            techo = calcular_techo(modelo, cfg["producto"], mu_min)
            lb_b = linea_base_b(modelo, cfg["producto"], biomasa, mu_min)
            print(f"[Techo criterio B] {nombre}/{medio}/{cur}: {techo:.6f}", flush=True)

            # cameo OptGene
            t0 = time.time()
            runs_cameo = []
            c_estado, c_mensaje = None, None
            if CAMEO_OK:
                for s in range(1, semillas + 1):
                    try:
                        r = _ejecutar_cameo(modelo, cfg["producto"], s, biomasa=biomasa)
                        if isinstance(r, tuple):
                            d, st, msg = r
                            if st:
                                runs_cameo.append([])
                                if c_estado is None:
                                    c_estado, c_mensaje = st, msg
                            else:
                                runs_cameo.append(d or [])
                        else:
                            runs_cameo.append(r or [])
                    except Exception:
                        runs_cameo.append([])
            t_cameo = time.time() - t0
            if not CAMEO_OK:
                estado_cameo = "no se pudo comparar (cameo no esta instalado: " + CAMEO_ERR + ")"
            elif c_mensaje:
                estado_cameo = "no se pudo comparar (cameo fallo: " + c_mensaje + ")"
            elif not any(runs_cameo):
                estado_cameo = "no se pudo comparar (OptGene no encontro knockouts validos en k<=4)"
            else:
                estado_cameo = ""
            resultados.append(_fila("cameo", nombre, medio, cur, runs_cameo, t_cameo,
                                    modelo, cfg["producto"], biomasa, mu_min, lb,
                                    estado_notas=estado_cameo, techo=techo, lb_b=lb_b))
            print("[Herramienta 4/4: cameo OptGene] OK", flush=True)

            # StrainDesign compute_strain_designs (se ejecuta sobre el modelo ya configurado: ambiente + medio + curacion)
            t0 = time.time()
            disenos_sd, estado_sd, mensaje_sd = [], None, None
            if STRAINDESIGN_OK:
                disenos_sd, estado_sd, mensaje_sd = _ejecutar_straindesign(
                    modelo if modelo_path is None else modelo_path, cfg["producto"], biomasa, k_exact)
            t_sd = time.time() - t0
            disenos_sd = disenos_sd or []
            if estado_sd:
                estado_sd_nota = "no se pudo comparar (StrainDesign fallo del solver: " + str(mensaje_sd) + ")"
            elif not disenos_sd:
                estado_sd_nota = "no se pudo comparar (StrainDesign no encontro soluciones en k<=3 con GLPK)"
            else:
                estado_sd_nota = ""
            res_sd = _fila("StrainDesign", nombre, medio, cur, [disenos_sd], t_sd,
                           modelo, cfg["producto"], biomasa, mu_min, lb,
                           estado_notas=estado_sd_nota, techo=techo, lb_b=lb_b)
            n_sd = res_sd["disenos_evaluados"]
            if estado_sd:
                res_sd["estado_notas"] = "no se pudo comparar (StrainDesign fallo del solver: " + str(mensaje_sd) + ")"
                res_sd["estado"] = estado_sd
                res_sd["mensaje"] = mensaje_sd
            elif not disenos_sd:
                res_sd["estado_notas"] = "no se pudo comparar (StrainDesign no encontro soluciones en k<=3 con GLPK)"
            elif n_sd == 0:
                res_sd["estado_notas"] = (
                    f"no se pudo comparar (StrainDesign devolvio {len(disenos_sd)} "
                    f"diseno(s) sin knockouts evaluables; 0 disenos evaluados; crudo={str(disenos_sd[:2])[:160]})"
                )
            elif res_sd["tasa_mayor_base"] == 0.0:
                res_sd["estado_notas"] = f"{n_sd} disenos evaluados con FVA-minimo garantizado = 0.0 bajo el juez unico"
            else:
                res_sd["estado_notas"] = ""
            resultados.append(res_sd)
            print("[Herramienta 1/4: StrainDesign] OK", flush=True)

            # MetaboEngineer-Pro
            t0 = time.time()
            runs_me = []
            for s in range(1, semillas + 1):
                print(f"[MetaboEngineer semilla {s}/{semillas}]...", flush=True)
                import random
                rng = random.Random(s)
                try:
                    d = me.buscar_diseno(modelo, cfg["producto"], k=4, generaciones=15, poblacion=40, rng=rng)
                    genes = d.get("genes_minimos") if isinstance(d, dict) else None
                    if isinstance(genes, str):
                        genes = [genes]
                    genes = genes if genes else (d.get("genes_busqueda") if isinstance(d, dict) else None)
                    # Cada corrida es una LISTA DE DISENOS (como en cameo/StrainDesign): [[g1, g2, ...]].
                    # Antes se agregaba la lista plana de genes y _fila la partia en un diseno por gen.
                    runs_me.append([list(genes)] if genes else None)
                except Exception as e:
                    logging.warning(f"MetaboEngineer semilla {s} fallo en {nombre}: {e!r}")
                    runs_me.append(None)
            try:
                print("[Herramienta 3/4: MetaboEngineer Parejas]...", flush=True)
                try:    # exhaustivo sobre todos los no esenciales; si son demasiadas, poda por flujo (y se dice)
                    p = me.escanear_parejas_completas(modelo, cfg["producto"], gen_biomasa=biomasa, mu_min=mu_min,
                                                      max_combinaciones=50000, poda="ninguna")
                except ValueError as e_tope:
                    print(f"[AVISO] parejas sin poda exceden el tope ({e_tope}); se usa poda='activos'.", flush=True)
                    p = me.escanear_parejas_completas(modelo, cfg["producto"], gen_biomasa=biomasa, mu_min=mu_min,
                                                      max_combinaciones=50000, poda="activos")
                # escanear_parejas_completas devuelve un DICT ({"parejas": [...], "top10": [...], ...}); antes se
                # iteraba el dict (= sus claves) y las parejas nunca entraban al benchmark.
                parejas = [list(d["genes"]) for d in
                           ((p or {}).get("parejas") or (p or {}).get("top10") or [])[:10] if d.get("genes")]
                if parejas:
                    runs_me.append(parejas)          # una corrida (la exhaustiva) con varios disenos
            except Exception as e:
                logging.warning(f"MetaboEngineer parejas fallo en {nombre}: {e!r}")
                print(f"[AVISO] MetaboEngineer parejas no se pudo ejecutar ({e!r}); el resultado NO incluye parejas.", flush=True)
            t_me = time.time() - t0
            runs_me = [r for r in runs_me if r]
            resultados.append(_fila("MetaboEngineer-Pro", nombre, medio, cur, runs_me, t_me,
                                    modelo, cfg["producto"], biomasa, mu_min, lb,
                                    techo=techo, lb_b=lb_b))
            medio_disp = medio if medio is not None else "anaerobio"
            if nombre == "icn900":
                escenario_medio = f"{nombre} / {medio_disp} ({'sin curacion' if not cur else cur})"
            else:
                escenario_medio = f"{nombre} / {medio_disp}"
            resultados.append({
                "herramienta": "Silvestre (criterio B)",
                "escenario": nombre,
                "medio": medio,
                "curacion": cur,
                "escenario_medio": escenario_medio,
                "disenos": [],
                "disenos_evaluados": 1,
                "tasa_mayor_base": None,
                "tasa_mayor_base_b": None,   # el silvestre no es un diseno: no mejora a si mismo
                "dep_reversibilidad": None,
                "artefacto_probable": None,
                "mejor_produccion": None,
                "mejor_produccion_b": round(float(lb_b), 6),            # medido, no asumido
                "techo": round(float(techo), 6),
                "porcentaje_techo": (round(100.0 * float(lb_b) / float(techo), 2) if float(techo) > 0 else None),
                "linea_base_b": round(float(lb_b), 6),
                "reproducibilidad": None,
                "tiempo_s": 0.0,
                "estado_notas": "línea base B (medida): silvestre sin knockouts, produccion maxima a su crecimiento optimo",
            })
    return resultados



def autoprueba_herramienta(nombre):
    """Autoprueba de una herramienta externa sobre textbook aerobio.

    Producto EX_ac_e, biomasa Biomass_Ecoli_core, max_evaluations=5000.
    Devuelve (ok, disenos, estado, mensaje). Exige al menos 1 diseno.
    """
    from cobra.io import load_model
    modelo = load_model("textbook")
    biomasa = "Biomass_Ecoli_core"
    producto = "EX_ac_e"
    modelo = me.configurar_ambiente(modelo, "anaerobio") if hasattr(me, "configurar_ambiente") else modelo
    if nombre.lower().startswith("cameo"):
        disenos, estado, mensaje = _ejecutar_cameo(modelo, producto, 1, max_evaluations=5000, biomasa=biomasa)
    elif nombre.lower().startswith("strain"):
        disenos, estado, mensaje = _ejecutar_straindesign(modelo, producto, biomasa, 2)
    else:
        disenos, estado, mensaje = [], "HERRAMIENTA_DESCONOCIDA", nombre
    ok = bool(disenos) and estado is None
    return ok, (disenos or []), estado, mensaje

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--escenario", choices=["icn900", "iml1515", "textbook", "todos"], default="todos")
    ap.add_argument("--semillas", type=int, default=5)
    args = ap.parse_args()
    escenarios = ["icn900", "iml1515", "textbook"] if args.escenario == "todos" else [args.escenario]
    all_res = []
    out_dir = os.path.join(ROOT, "resultados", "comparacion_herramientas")
    for e in escenarios:
        all_res.extend(run_escenario(e, args.semillas))
        # save report immediately after each scenario
        generar_reporte(all_res, out_dir)
        print("OK", out_dir, flush=True)


if __name__ == "__main__":
    main()



