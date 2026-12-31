# -*- coding: utf-8 -*-
"""
Verificacion termodinamica de direcciones de flujo y deteccion de artefactos de reversibilidad.

Aqui vive `analisis_reversibilidad` (antes en metabo_engineer.py) junto con
`_verificar_direccion`, para que tanto `metabo_engineer.py` como `auditoria.py`
dependan de este modulo y `metabo_engineer.py` NO importe `auditoria`.
"""

import logging
import os

logger = logging.getLogger(__name__)


def _estricto_desde_entorno():
    """True si la variable de entorno METABO_ESTRICTO vale exactamente '1'; por omision falso."""
    return str(os.environ.get("METABO_ESTRICTO", "")).strip() == "1"


def _verificar_direccion(cfg, reaccion_id, flujo, cache):
    """(DG' tal como esta escrita, veredicto del sentido de flujo).

    Sin eQuilibrator devuelve (None, 'sin_dato'); nunca lanza al llamante.
    """
    try:
        import modulo_termodinamica_v2 as termo
        if "cc" not in cache:
            cache["cc"] = termo.crear_cc()
        dg, _ = termo.dg_prima_reaccion(cfg, reaccion_id, cache["cc"])
        multi = termo.es_multicompartimento(cfg.reactions.get_by_id(reaccion_id))
        return dg, termo.clasificar_direccion(dg, flujo, multi)
    except Exception:  # noqa: BLE001 - eQuilibrator es opcional, no se puede verificar
        return None, "sin_dato"


def analisis_reversibilidad(modelo, gen_objetivo, gen_biomasa, genes, mu_min=None, umbral_persistencia=0.5,
                            tol=1e-6, estricto=None):
    """Detecta disenos cuya 'mejora' se explica por quitar el flujo INVERSO de una reaccion reversible del WT.

    Para cada reaccion reversible (lb < 0 < ub) que el diseno elimina, se recalcula la linea base del WT prohibiendole el
    sentido inverso (lb = 0). Si con eso la mejora del diseno desaparece (persistencia < umbral), el efecto es un artefacto de
    reversibilidad (p. ej. un sumidero del producto que corre al reves), no un acoplamiento real. Solo se prueba prohibir el
    sentido inverso. Devuelve un dict serializable; `dependiente` es True si alguna reaccion explica la mejora.

    `artefacto_probable` es True, False o None:
        - True/False: se pudo calcular (verificacion == "ok").
        - None: no se pudo calcular (verificacion == "error" o "no_calculada", con "motivo" y la lista "fallos").

    Si `estricto` es None se lee de la variable de entorno METABO_ESTRICTO ("1" = verdadero; por omision falso).
    En modo estricto cualquier excepcion se vuelve a lanzar.
    """
    import metabo_engineer as me

    genes = list(genes)
    if estricto is None:
        estricto = _estricto_desde_entorno()
    if mu_min is None:
        mu_min = me.crecimiento_minimo(modelo, gen_biomasa)
    base = me.linea_base_wt(modelo, gen_objetivo, gen_biomasa)
    fit = me.evaluar_bacteria(modelo, genes, gen_objetivo, gen_biomasa, mu_min=mu_min)
    mejora = fit - base
    res = {"genes": genes, "fitness": fit, "linea_base_wt": base, "mejora": mejora, "reacciones": [],
           "dependiente": False, "artefacto_probable": False, "verificacion": "ok", "motivo": None, "fallos": []}
    if mejora <= tol:
        return res
    originales = {r.id: r.bounds for r in modelo.reactions}
    with modelo:
        for g in genes:
            modelo.genes.get_by_id(g).knock_out()
        desactivadas = [r.id for r in modelo.reactions
                        if r.bounds == (0.0, 0.0) and originales[r.id] != (0.0, 0.0)]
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
                base2 = me.linea_base_wt(modelo, gen_objetivo, gen_biomasa)
            except me.ModeloNoViableError:
                continue
        mejora2 = fit - base2
        persistencia = mejora2 / mejora
        res["reacciones"].append({"reaccion": rid, "flujo_wt": float(flujos.get(rid, 0.0)),
                                  "linea_base_si_irreversible": base2, "mejora_si_irreversible": mejora2,
                                  "persistencia": persistencia})
        if persistencia < umbral_persistencia:
            res["dependiente"] = True

    cache = {}
    artefacto = False
    for x in res["reacciones"]:
        if x["persistencia"] < umbral_persistencia:
            try:
                _, veredicto = _verificar_direccion(modelo, x["reaccion"], x["flujo_wt"], cache)
                x["veredicto"] = veredicto
                if veredicto is not None and veredicto not in ("favorable", "no_interpretable"):
                    artefacto = True
            except Exception as e:  # noqa: BLE001 - se registra y se decide segun estricto
                res["fallos"].append({"lugar": f"_verificar_direccion({x['reaccion']})", "mensaje": str(e)})
                res["verificacion"] = "error"
                res["motivo"] = str(e)
                if estricto:
                    raise
                x["veredicto"] = None
                res["artefacto_probable"] = None
        else:
            x["veredicto"] = None
    if res["artefacto_probable"] is not None:
        res["artefacto_probable"] = artefacto
    return res
