# -*- coding: utf-8 -*-
"""Auditoria de MetaboEngineer Pro: ejecuta las funciones REALES de la herramienta sobre un modelo y un producto.

A diferencia de un script que reimplementa la logica por su cuenta, aqui cada chequeo llama al mismo codigo que
usa el CLI, y puede FALLAR de verdad. Si un chequeo base falla (p. ej. el WT no crece), los que dependen de el se
marcan OMITIDO en lugar de ejecutarse sobre un modelo muerto (que era el origen de los fallos en cascada).

Uso:
    python auditoria.py -m iCN900 -q EX_ac_e --ambiente anaerobio --semillas 10
    python auditoria.py -m textbook -q EX_succ_e --semillas 3 --generaciones 3 --poblacion 8

Salida: tabla en consola + reportes/auditoria_<modelo>_<producto>_<fecha>.md y .json (con proveniencia).
Codigo de salida: 0 = OK o CON AVISOS, 1 = algun chequeo FALLO.
"""
import argparse
import contextlib
import io
import json
import math
import os
import random
import statistics
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime

import metabo_engineer as me
DIRECTORIO_DATOS = me.DIRECTORIO_DATOS
from verificacion_termodinamica import _verificar_direccion, clasificar_artefacto
from cli_experto import evaluador_de
import medios as _medios
from medios import obtener_curacion, obtener_medio

OK, FALLO, OMITIDO, AVISO = "OK", "FALLO", "OMITIDO", "AVISO"
TOL = 1e-6
NO_VIABLE = -1e5          # evaluar_bacteria devuelve -1e6 para un diseno que no conserva el crecimiento minimo


def _silencio():
    """Oculta la salida (barras de progreso, INFO) de las funciones de la herramienta durante la auditoria."""
    return contextlib.redirect_stdout(io.StringIO())


def _ejecutar(nombre, fn):
    """Corre un chequeo; cualquier excepcion es un FALLO registrado, nunca un crash de la auditoria."""
    t0 = time.time()
    try:
        estado, detalle, datos = fn()
    except Exception as e:                                    # noqa: BLE001 - la auditoria no debe caerse
        estado, detalle, datos = FALLO, f"{type(e).__name__}: {e}", {}
    return {"nombre": nombre, "estado": estado, "detalle": detalle,
            "segundos": round(time.time() - t0, 2), "datos": datos}


def _omitido(nombre, motivo):
    return {"nombre": nombre, "estado": OMITIDO, "detalle": motivo, "segundos": 0.0, "datos": {}}


def _wilson(k, n, z=1.96):
    """Intervalo de confianza de Wilson (95 %) para una proporcion k/n."""
    if n == 0:
        return 0.0, 0.0
    p = k / n
    den = 1 + z * z / n
    centro = (p + z * z / (2 * n)) / den
    mitad = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, centro - mitad), min(1.0, centro + mitad)


def _fraccion_mu(modelo, genes, gen_biomasa, mu_wt):
    with modelo:
        for g in genes:
            modelo.genes.get_by_id(g).knock_out()
        modelo.objective = gen_biomasa
        return modelo.slim_optimize(error_value=0.0) / mu_wt


def _resolver_medio_curacion(modelo_id, nombre_medio, nombre_curacion, config_medios, base):
    """Resuelve medio y curacion con la misma logica del chequeo '2. Medio y WT viable'."""
    if config_medios:
        from medios import cargar_configuracion_yaml
        cfg_yaml = cargar_configuracion_yaml(config_medios, base)
        medios_yaml = cfg_yaml["medios"]
        if not medios_yaml:
            raise ValueError(f"El YAML '{config_medios}' no define ningun medio.")
        nombre_yaml = nombre_medio or next(iter(medios_yaml))
        if nombre_yaml not in medios_yaml:
            raise ValueError(f"Medio '{nombre_yaml}' no esta en el YAML '{config_medios}'. "
                             f"Disponibles: {', '.join(sorted(medios_yaml))}.")
        med = medios_yaml[nombre_yaml]["limites"]
        nombre_medio_eff = f"{nombre_yaml} (yaml: {config_medios})"
        curaciones_yaml = cfg_yaml["curaciones"]
        if curaciones_yaml:
            nombre_cur = nombre_curacion or next(iter(curaciones_yaml))
            if nombre_cur not in curaciones_yaml:
                raise ValueError(f"Curacion '{nombre_cur}' no esta en el YAML '{config_medios}'. "
                                 f"Disponibles: {', '.join(sorted(curaciones_yaml))}.")
            curacion = curaciones_yaml[nombre_cur]["reacciones"]
            nombre_curacion_eff = f"{nombre_cur} (yaml: {config_medios})"
        else:
            nombre_cur, curacion = None, None
            nombre_curacion_eff = None
    else:
        nombre_medio_eff, med = obtener_medio(modelo_id, nombre_medio)
        nombre_cur, curacion = obtener_curacion(modelo_id, nombre_curacion)
        nombre_curacion_eff = nombre_cur
    return nombre_medio_eff, med, nombre_curacion_eff, curacion


def _reconstruir_ctx_auditoria(modelo_id, quimico, ambiente, nombre_medio, nombre_curacion, config_medios):
    """Reconstruye (y configura) el modelo de auditoria desde cero.

    Recibe solo primitivas serializables: lo usan los trabajadores de
    ProcessPoolExecutor, para que cada procese tenga su propia copia del modelo
    y los resultados sean deterministas por semilla.
    """
    base = me.cargar_modelo_universal(modelo_id)[0]
    bio = me._detectar_gen_biomasa(base)
    nombre_medio_eff, med, nombre_curacion_eff, curacion = _resolver_medio_curacion(
        modelo_id, nombre_medio, nombre_curacion, config_medios, base)
    with _silencio():
        cfg = me.configurar_ambiente(base, ambiente, medio=med, nombre_medio=nombre_medio_eff,
                                     curacion=curacion, nombre_curacion=nombre_curacion_eff)
    mu_wt = me.crecimiento_wt(cfg, bio)
    mu_min = me.crecimiento_minimo(cfg, bio)
    linea_base = me.linea_base_wt(cfg, quimico, bio)
    return cfg, bio, mu_wt, mu_min, linea_base, nombre_medio_eff, nombre_curacion_eff, curacion


def _fila_semilla(cfg, bio, mu_wt, mu_min, linea_base, quimico, semilla, generaciones, poblacion, mutaciones):
    """Una semilla de la busqueda multi-semilla (mismo codigo que la antigua una_semilla)."""
    with _silencio():
        rng = random.Random(semilla)
        res = me.buscar_diseno(cfg.copy(), quimico, mutaciones, generaciones, poblacion, rng)
    mejor = {"genes": res["genes_busqueda"], "fitness": res["fitness_busqueda"]}
    ev = evaluador_de("ia", cfg, quimico, bio, mu_min)
    exito = mejor["fitness"] > linea_base + TOL
    minimos = me.minimizar_diseno(mejor["genes"], ev) if exito else list(mejor["genes"])
    fit_min = ev(minimos) if exito else mejor["fitness"]
    return {"semilla": semilla, "fitness_busqueda": mejor["fitness"], "genes_busqueda": list(mejor["genes"]),
            "genes_minimos": minimos, "fitness_minimo": fit_min,
            "exito": exito, "mejora_sobre_wt": (fit_min - linea_base) if exito else 0.0,
            "fraccion_mu_wt": _fraccion_mu(cfg, minimos, bio, mu_wt) if exito else None,
            "evaluaciones_unicas": res["evaluaciones_unicas"]}


def _audit_worker_semilla(payload):
    """Worker de ProcessPoolExecutor: recibe un payload serializable y devuelve una fila."""
    (modelo_id, quimico, ambiente, nombre_medio, nombre_curacion, config_medios,
     semilla, generaciones, poblacion, mutaciones) = payload
    try:
        cfg, bio, mu_wt, mu_min, linea_base, nombre_medio_eff, nombre_curacion_eff, curacion = \
            _reconstruir_ctx_auditoria(modelo_id, quimico, ambiente, nombre_medio,
                                       nombre_curacion, config_medios)
        fila = _fila_semilla(cfg, bio, mu_wt, mu_min, linea_base, quimico,
                             semilla, generaciones, poblacion, mutaciones)
        fila["_medio"] = nombre_medio_eff
        fila["_curacion"] = nombre_curacion_eff
        return fila
    except Exception as e:  # noqa: BLE001 - una semilla fallida no tumba las demas
        return {"semilla": semilla, "error": f"{type(e).__name__}: {e}", "exito": False}


def auditar(modelo_id, quimico, ambiente="anaerobio", nombre_medio=None, semillas=10, generaciones=10,
            poblacion=20, mutaciones=4, escaneo=True, modelo=None, progreso=None, nombre_curacion=None, parejas=False,
            parejas_completas=False, config_medios=None, comparar_exacto=False, workers=1, exportar_sbml=False):
    """Ejecuta la auditoria completa y devuelve un dict con los chequeos, los datos y el veredicto.

    `modelo` permite inyectar un modelo ya cargado (pruebas); si es None se carga con cargar_modelo_universal.
    `progreso` es una funcion opcional que recibe cada chequeo al terminar (para mostrarlo en vivo).
    `workers` ejecuta las semillas en paralelo con ProcessPoolExecutor cuando > 1 (determinismo por semilla).
    `exportar_sbml` guarda la mejor cepa disenada como SBML en reportes/.
    """
    ctx = {}                                   # estado compartido entre chequeos
    checks = []

    def registrar(chk):
        checks.append(chk)
        if progreso:
            progreso(chk)
        return chk

    # ---- 0. Preflight de calidad del modelo ----
    def preflight():
        m = modelo if modelo is not None else me.cargar_modelo_universal(modelo_id)[0]
        ctx["base"] = m
        ctx["bio"] = me._detectar_gen_biomasa(m)
        res = me.preflight_modelo(m)
        estado = OK if res["resumen_estado"] == "OK" else AVISO
        det = "; ".join(res["mensajes"]) if res["mensajes"] else "Modelo sin incidencias detectadas"
        return estado, det, res
    registrar(_ejecutar("0. Preflight de calidad del modelo", preflight))

    # ---- 1. Carga e integridad del modelo ----
    def carga():
        m = ctx.get("base", modelo if modelo is not None else me.cargar_modelo_universal(modelo_id)[0])
        ctx["base"] = m
        ctx["bio"] = me._detectar_gen_biomasa(m)
        en_objetivo = m.reactions.get_by_id(ctx["bio"]).objective_coefficient != 0
        det = f"{len(m.reactions)} reacciones, {len(m.metabolites)} metabolitos, {len(m.genes)} genes; biomasa = {ctx['bio']}"
        if not en_objetivo:
            return AVISO, det + " (la biomasa detectada NO es el objetivo del modelo)", {}
        return OK, det, {}
    carga_chk = registrar(_ejecutar("1. Carga del modelo", carga))
    if carga_chk["estado"] == FALLO:
        return _cerrar(modelo_id, quimico, ambiente, checks, ctx, {}, nombre_medio)

    # ---- 2. Medio y crecimiento del WT ----
    def medio_wt():
        if config_medios:
            from medios import cargar_configuracion_yaml
            cfg_yaml = cargar_configuracion_yaml(config_medios, ctx["base"])
            medios_yaml = cfg_yaml["medios"]
            if not medios_yaml:
                raise ValueError(f"El YAML '{config_medios}' no define ningun medio.")
            nombre_yaml = nombre_medio or next(iter(medios_yaml))
            if nombre_yaml not in medios_yaml:
                raise ValueError(f"Medio '{nombre_medio}' no esta en el YAML '{config_medios}'. "
                                 f"Disponibles: {', '.join(sorted(medios_yaml))}.")
            med = medios_yaml[nombre_yaml]["limites"]
            ctx["nombre_medio"] = f"{nombre_yaml} (yaml: {config_medios})"
            curaciones_yaml = cfg_yaml["curaciones"]
            if curaciones_yaml:
                nombre_cur = nombre_curacion or next(iter(curaciones_yaml))
                if nombre_cur not in curaciones_yaml:
                    raise ValueError(f"Curacion '{nombre_cur}' no esta en el YAML '{config_medios}'. "
                                     f"Disponibles: {', '.join(sorted(curaciones_yaml))}.")
                curaciones_yaml[nombre_cur]["reacciones"]
                ctx["nombre_curacion"] = f"{nombre_cur} (yaml: {config_medios})"
                ctx["config_medios_usado"] = config_medios
            else:
                ctx["nombre_curacion"] = None
                ctx["config_medios_usado"] = config_medios
        else:
            nombre, med = obtener_medio(modelo_id, nombre_medio)
            ctx["nombre_medio"] = nombre
            ctx["nombre_curacion"], ctx["curacion"] = obtener_curacion(modelo_id, nombre_curacion)
        with _silencio():
            ctx["cfg"] = me.configurar_ambiente(ctx["base"], ambiente, medio=med, nombre_medio=ctx["nombre_medio"],
                                                curacion=ctx["curacion"], nombre_curacion=ctx["nombre_curacion"])
        ctx["mu_wt"] = me.crecimiento_wt(ctx["cfg"], ctx["bio"])
        n = len(me.medio_efectivo(ctx["cfg"]))
        cur = f", curacion '{ctx['nombre_curacion']}'" if ctx["nombre_curacion"] else ""
        return OK, f"medio '{ctx['nombre_medio'] or 'del archivo SBML'}'{cur}, mu(WT) = {ctx['mu_wt']:.4f} h-1, {n} intercambios con captacion", \
            {"mu_wt": ctx["mu_wt"], "intercambios_con_captacion": n}
    wt_chk = registrar(_ejecutar("2. Medio y WT viable", medio_wt))
    wt_ok = wt_chk["estado"] == OK

    # ---- 3. Un modelo sin nutrientes debe fallar con un error claro (no en silencio) ----
    def proteccion():
        m = ctx["base"].copy()
        for ex in m.exchanges:
            if ex.lower_bound < 0:
                ex.lower_bound = 0.0
        for r in m.reactions:
            if "ATPM" in r.id.upper() or "NGAM" in r.id.upper():
                r.lower_bound = 0.0
        try:
            with _silencio():
                me.configurar_ambiente(m, ambiente)
        except (me.ModeloNoViableError, RuntimeError) as e:
            return OK, f"un modelo sin nutrientes falla con {type(e).__name__}", {}
        return FALLO, "un modelo sin nutrientes NO lanzo error: la herramienta seguiria con un organismo muerto", {}
    registrar(_ejecutar("3. Proteccion contra modelo muerto", proteccion))

    # ---- 4. El producto existe y el WT puede producirlo ----
    def producto():
        cfg = ctx["cfg"]
        if quimico not in cfg.reactions:
            raise KeyError(f"'{quimico}' no es una reaccion del modelo")
        cfg.reactions.get_by_id(quimico).bounds = (0, 1000.0)
        with cfg:
            cfg.objective = quimico
            cfg.objective.direction = "max"
            maximo = cfg.slim_optimize(error_value=0.0)
        ctx["prod_max_wt"] = maximo
        if maximo < TOL:
            return FALLO, f"el WT no puede producir {quimico} en este medio (maximo = 0): ningun diseno es posible", {}
        ctx["linea_base"] = me.linea_base_wt(cfg, quimico, ctx["bio"])
        det = (f"{quimico}: produccion maxima del WT = {maximo:.2f} mmol/gDW/h; linea base del WT (garantizada sin KO) = "
               f"{ctx['linea_base']:.4f}")
        if ctx["linea_base"] > TOL:
            det += " -> el WT ya produce el compuesto: un diseno solo cuenta si SUPERA esa linea base"
        return OK, det, {"produccion_maxima_wt": maximo, "linea_base_wt": ctx["linea_base"]}
    prod_chk = registrar(_ejecutar("4. Producto alcanzable", producto) if wt_ok else _omitido("4. Producto alcanzable", "el WT no es viable"))
    prod_ok = prod_chk["estado"] == OK

    # ---- 5. Esencialidad: la herramienta vs un calculo independiente gen a gen ----
    def esencialidad():
        cfg, bio = ctx["cfg"], ctx["bio"]
        todos = [g.id for g in cfg.genes]
        with _silencio():
            no_esenciales = set(todos) - set(me.genes_esenciales_keio(cfg, bio))
        esenciales_herramienta = set(todos) - no_esenciales
        umbral = ctx["mu_wt"] * me.FRACCION_LETAL_KEIO
        independiente = set()
        for g in cfg.genes:
            with cfg:
                g.knock_out()
                cfg.objective = bio
                if cfg.slim_optimize(error_value=0.0) < umbral:
                    independiente.add(g.id)
        ctx["no_esenciales"] = sorted(no_esenciales)
        datos = {"genes": len(todos), "esenciales": len(esenciales_herramienta), "no_esenciales": len(no_esenciales),
                 "porcentaje_esenciales": round(100 * len(esenciales_herramienta) / max(len(todos), 1), 1)}
        if esenciales_herramienta != independiente:
            dif = sorted(esenciales_herramienta ^ independiente)
            return FALLO, f"la herramienta y el calculo independiente discrepan en {len(dif)} genes (p. ej. {dif[:5]})", datos
        if not esenciales_herramienta:
            return AVISO, "0 genes esenciales: inusual en un modelo genomico (revisa las reglas GPR)", datos
        return OK, (f"{datos['esenciales']} esenciales de {datos['genes']} ({datos['porcentaje_esenciales']}%); "
                    "coincide con el calculo independiente"), datos
    esen_chk = registrar(_ejecutar("5. Esencialidad (cruce del motor de esencialidad)", esencialidad) if wt_ok
                         else _omitido("5. Esencialidad (cruce del motor de esencialidad)", "el WT no es viable"))
    base_ok = wt_ok and prod_ok and esen_chk["estado"] != FALLO
    if base_ok:
        ctx["mu_min"] = me.crecimiento_minimo(ctx["cfg"], ctx["bio"])

    # ---- 6. Escaneo exhaustivo de knockouts unicos ----
    def escaneo_unicos():
        ev = evaluador_de("ia", ctx["cfg"], quimico, ctx["bio"], ctx["mu_min"])
        res = {g: ev([g]) for g in ctx["no_esenciales"]}
        ctx["escaneo"] = res
        viables = {g: f for g, f in res.items() if f > NO_VIABLE}
        base = ctx["linea_base"]
        umbral = base + max(1e-6, 0.01 * abs(base))
        acoplados = {g: f for g, f in viables.items() if f > umbral}
        top = sorted(acoplados.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
        niveles = Counter(round(f, 4) for f in acoplados.values()).most_common(5)
        pool = set(me.obtener_genes_no_esenciales(ctx["cfg"], ctx["bio"]))
        pool_no_viables = sorted(g for g in pool if g not in viables)
        datos = {"evaluados": len(res), "viables": len(viables), "linea_base_wt": base, "superan_linea_base": len(acoplados),
                 "superan": {g: round(f, 6) for g, f in acoplados.items()},
                 "top10": [{"gen": g, "fitness": f} for g, f in top],
                 "niveles_mas_frecuentes": [{"fitness": v, "genes": n} for v, n in niveles],
                 "pool": len(pool), "pool_no_viables": len(pool_no_viables),
                 "no_viables_pool": len(pool_no_viables),
                 "pool_no_viables_genes": pool_no_viables}
        if not acoplados:
            return AVISO, f"ningun knockout unico supera la linea base del WT ({base:.4f}; {len(res)} evaluados)", datos
        return OK, (f"{len(res)} KO unicos evaluados; {len(viables)} conservan el crecimiento minimo; "
                    f"{len(acoplados)} superan la linea base del WT ({base:.4f}); mejor = {top[0][1]:.4f} ({top[0][0]})"), datos
    if not escaneo:
        registrar(_omitido("6. Escaneo exhaustivo de KO unicos", "desactivado (--sin-escaneo)"))
    elif base_ok:
        registrar(_ejecutar("6. Escaneo exhaustivo de KO unicos", escaneo_unicos))
    else:
        registrar(_omitido("6. Escaneo exhaustivo de KO unicos", "falló un chequeo base"))

    # ---- 7. Busqueda multi-semilla (misma funcion que el CLI) + minimizacion ----
    def busqueda():
        filas, errores = [], []
        if workers > 1:
            # Medio/curacion resueltos una vez para la proveniencia del reporte.
            try:
                _nm_res, _med_res, _nc_res, _cur_res = _resolver_medio_curacion(
                    modelo_id, nombre_medio, nombre_curacion, config_medios, ctx["base"])
                ctx["nombre_medio"] = _nm_res
                ctx["nombre_curacion"] = _nc_res
                ctx["curacion"] = _cur_res
            except Exception:
                pass
            payloads = [(modelo_id, quimico, ambiente, nombre_medio, nombre_curacion, config_medios,
                         s, generaciones, poblacion, mutaciones) for s in range(1, semillas + 1)]
            with ProcessPoolExecutor(max_workers=workers) as pool:
                for res in pool.map(_audit_worker_semilla, payloads):
                    if isinstance(res, dict) and res.get("error"):
                        errores.append({"semilla": res["semilla"], "error": res["error"]})
                    else:
                        filas.append(res)
        else:
            for s in range(1, semillas + 1):
                try:
                    filas.append(_fila_semilla(ctx["cfg"], ctx["bio"], ctx["mu_wt"], ctx["mu_min"],
                                               ctx["linea_base"], quimico, s,
                                               generaciones, poblacion, mutaciones))
                except Exception as e:  # noqa: BLE001 - una semilla fallida no tumba las demas
                    errores.append({"semilla": s, "error": f"{type(e).__name__}: {e}"})
        ctx["filas"] = filas
        if not filas:
            return FALLO, f"todas las semillas fallaron (p. ej. {errores[0]['error'] if errores else 'sin detalle'})", {"errores": errores}
        exitosas = [f for f in filas if f["exito"]]
        valores = [f["fitness_minimo"] if f["exito"] else ctx["linea_base"] for f in filas]
        grupos = None
        if exitosas:
            grupos = exitosas[0].get("grupos") if isinstance(exitosas[0], dict) else None
        # intentar obtener grupos del resultado de buscar_diseno guardado? no guardado. Recalcular.
        import metabo_engineer as me2
        try:
            todos = me2.obtener_genes_no_esenciales(ctx["cfg"].copy(), ctx["bio"])
            grupos = me2.agrupar_genes_equivalentes(ctx["cfg"].copy(), todos)
        except Exception:
            grupos = {}
        disenos = Counter(me2.normalizar_diseno_equivalente(f["genes_minimos"], grupos) for f in exitosas)
        lo, hi = _wilson(len(exitosas), len(filas))
        datos = {"semillas": semillas, "exitosas": len(exitosas), "tasa_exito": len(exitosas) / len(filas),
                 "ic95_tasa_exito": [lo, hi], "linea_base_wt": ctx["linea_base"], "errores": errores,
                 "fitness_mediana": statistics.median(valores), "fitness_max": max(valores), "fitness_min": min(valores),
                 "fitness_mediana_exitosas": statistics.median([f["fitness_minimo"] for f in exitosas]) if exitosas else None,
                 "disenos_minimos_distintos": [{"genes": list(k), "semillas": n} for k, n in disenos.most_common()],
                 "por_semilla": filas}
        det = (f"{len(exitosas)}/{len(filas)} semillas superan la linea base del WT ({100 * datos['tasa_exito']:.0f} %, "
               f"IC95 % {100 * lo:.0f}-{100 * hi:.0f} %); fitness mediana {datos['fitness_mediana']:.2f}, "
               f"maximo {datos['fitness_max']:.2f}; {len(disenos)} diseno(s) minimo(s) distinto(s)")
        if errores:
            return AVISO, det + f"; {len(errores)} semilla(s) con error", datos
        if not exitosas:
            return AVISO, det + " (con este presupuesto la busqueda no supera al WT)", datos
        return OK, det, datos
    if base_ok:
        registrar(_ejecutar("7. Busqueda multi-semilla", busqueda))
    else:
        registrar(_omitido("7. Busqueda multi-semilla", "falló un chequeo base"))

    # ---- 8. ¿La busqueda iguala al mejor knockout unico? ----
    def contra_escaneo():
        mejor_unico = max((f for f in ctx["escaneo"].values()), default=0.0)
        mejor_busqueda = max((f["fitness_minimo"] for f in ctx["filas"]), default=0.0)
        datos = {"mejor_ko_unico": mejor_unico, "mejor_busqueda": mejor_busqueda}
        if mejor_busqueda > mejor_unico + TOL:
            return OK, f"la busqueda encontro combinaciones mejores que cualquier KO unico ({mejor_busqueda:.4f} vs {mejor_unico:.4f})", datos
        if abs(mejor_busqueda - mejor_unico) <= TOL:
            return OK, f"la busqueda iguala al mejor KO unico ({mejor_unico:.4f}); no hallo combinaciones superiores", datos
        return AVISO, (f"la busqueda ({mejor_busqueda:.4f}) NO alcanzo el mejor KO unico ({mejor_unico:.4f}): "
                       "presupuesto insuficiente, aumenta generaciones, poblacion o semillas"), datos
    if "escaneo" in ctx and ctx.get("filas"):
        registrar(_ejecutar("8. Busqueda vs escaneo de KO unicos", contra_escaneo))
    else:
        registrar(_omitido("8. Busqueda vs escaneo de KO unicos", "requiere los chequeos 6 y 7"))

    # ---- 9. Reproducibilidad: misma semilla, mismo resultado ----
    def reproducibilidad():
        primera = ctx["filas"][0]
        otra = _fila_semilla(ctx["cfg"], ctx["bio"], ctx["mu_wt"], ctx["mu_min"],
                             ctx["linea_base"], quimico, primera["semilla"],
                             generaciones, poblacion, mutaciones)
        iguales = (otra["genes_busqueda"] == primera["genes_busqueda"]
                   and abs(otra["fitness_busqueda"] - primera["fitness_busqueda"]) <= TOL)
        if iguales:
            return OK, f"la semilla {primera['semilla']} repetida da exactamente el mismo diseno y fitness", {}
        return FALLO, f"la semilla {primera['semilla']} dio resultados distintos en dos ejecuciones", {"primera": primera, "segunda": otra}
    if ctx.get("filas"):
        registrar(_ejecutar("9. Reproducibilidad", reproducibilidad))
    else:
        registrar(_omitido("9. Reproducibilidad", "requiere el chequeo 7"))

    # ---- 10. ¿La mejora depende del sentido de flujo de una reaccion reversible? ----
    def reversibilidad():
        cfg, bio = ctx["cfg"], ctx["bio"]
        base = ctx["linea_base"]
        disenos, vistos = [], set()
        for g, f in sorted(ctx.get("escaneo", {}).items(), key=lambda kv: (-kv[1], kv[0])):
            if f > base + TOL and round(f, 4) not in vistos and len(vistos) < 5:      # un gen por nivel de fitness
                vistos.add(round(f, 4))
                disenos.append((g,))
        ya = set(disenos)
        distintos = 0
        for fila in sorted((x for x in ctx.get("filas", []) if x["exito"]), key=lambda x: -x["fitness_minimo"]):
            clave = tuple(sorted(fila["genes_minimos"]))
            if clave not in ya and distintos < 3:
                ya.add(clave)
                disenos.append(clave)
                distintos += 1
        if not disenos:
            return OMITIDO, "no hay disenos que analizar", {}
        analisis = [me.analisis_reversibilidad(cfg, quimico, bio, list(d), ctx["mu_min"]) for d in disenos]
        ctx["fallos"] = [f for r in analisis for f in r.get("fallos", [])]
        cache = {}
        for r in analisis:
            for x in r["reacciones"]:
                if x["persistencia"] < 0.5:                      # la mejora desaparece si no puede correr al reves
                    x["dg_prima_escrita"], x["veredicto"] = _verificar_direccion(cfg, x["reaccion"], x["flujo_wt"], cache)
                else:
                    x["dg_prima_escrita"], x["veredicto"] = None, None
            # True = evidencia EN CONTRA (desfavorable/marginal); None = NO VERIFICADO (sin DG'): nunca se lee como "no hay artefacto".
            r["artefacto_probable"], r["verificacion"] = clasificar_artefacto(
                [x["veredicto"] for x in r["reacciones"] if x["veredicto"] is not None])
            # 'no_interpretable' = reaccion entre compartimentos (p. ej. ATP sintasa): el DG' sin potencial de membrana no
            # dice nada ni a favor ni en contra. No es evidencia de artefacto: se informa como revision manual.
            r["revision_manual"] = (r["artefacto_probable"] is False) and any(x["veredicto"] == "no_interpretable" for x in r["reacciones"])
        vistos_f = {(f.get("lugar"), f.get("mensaje")) for f in ctx["fallos"]}
        ctx["fallos"] = ctx["fallos"] + [f for f in cache.get("errores", []) if (f.get("lugar"), f.get("mensaje")) not in vistos_f]
        dependientes = [r for r in analisis if r["dependiente"]]
        sospechosos = [r for r in analisis if r["artefacto_probable"] is True]
        no_verificados = [r for r in dependientes if r["artefacto_probable"] is None]
        revision = [r for r in dependientes if r["revision_manual"]]
        legitimos = [r for r in dependientes if r["artefacto_probable"] is False and not r["revision_manual"]]
        datos = {"disenos_analizados": len(analisis), "disenos_marcados": len(sospechosos), "disenos_dependientes": len(dependientes),
                 "disenos_no_verificados": len(no_verificados),
                 "disenos_revision_manual": len(revision), "analisis": analisis,
                 "termodinamica_disponible": me.TERMODINAMICA_DISPONIBLE, "fallos": ctx["fallos"]}

        def _txt(r):
            rx = min((x for x in r["reacciones"] if x["veredicto"] is not None), key=lambda x: x["persistencia"])
            dg = "" if rx["dg_prima_escrita"] is None else f", DG' escrito {rx['dg_prima_escrita']:+.1f} kJ/mol"
            return (f"{'+'.join(r['genes'])} (mejora {r['mejora']:+.2f} -> {rx['mejora_si_irreversible']:+.2f} si {rx['reaccion']} no puede "
                    f"correr al reves; sentido del WT: {rx['veredicto']}{dg})")
        if sospechosos:
            nota = " Hay disenos con sentido de flujo desfavorable o sin verificar: posible artefacto de reversibilidad."
            sin = any(x["veredicto"] == "sin_dato" for r in sospechosos for x in r["reacciones"])
            if sin:
                nota += " (Sin DG' para alguno: instala eQuilibrator o verifica a mano.)"
            det = f"{len(sospechosos)} de {len(analisis)} disenos dependen del sentido de una reaccion reversible: " + "; ".join(_txt(r) for r in sospechosos) + "." + nota
            if no_verificados:
                det += f" Ademas {len(no_verificados)} dependen de una reaccion reversible cuya termodinamica NO se pudo verificar."
            if revision:
                det += (f" Ademas {len(revision)} dependen de una reaccion entre compartimentos (DG' no interpretable): revision manual: "
                        + "; ".join(_txt(r) for r in revision) + ".")
            if legitimos:
                det += f" Ademas {len(legitimos)} dependen de un sentido termodinamicamente favorable (legitimo)."
            return AVISO, det, datos
        if no_verificados:
            motivo = ctx["fallos"][0]["mensaje"] if ctx["fallos"] else "sin DG' para alguna reaccion"
            det = (f"{len(no_verificados)} de {len(analisis)} disenos dependen del sentido de una reaccion reversible y NO SE PUDO VERIFICAR "
                   f"su termodinamica ({motivo}). No se confirma ni se descarta un artefacto: "
                   + "; ".join(_txt(r) for r in no_verificados) + ". Instala eQuilibrator o verifica a mano.")
            return AVISO, det, datos
        if revision:
            det = (f"{len(revision)} de {len(analisis)} disenos dependen del sentido de una reaccion reversible que cruza compartimentos "
                   "(p. ej. la ATP sintasa), donde el DG' sin potencial de membrana no es interpretable: REVISION MANUAL "
                   "(no se confirma ni se descarta un artefacto): " + "; ".join(_txt(r) for r in revision) + ".")
            if legitimos:
                det += f" Ademas {len(legitimos)} dependen de un sentido termodinamicamente favorable (legitimo)."
            return AVISO, det, datos
        if legitimos:
            return OK, (f"{len(analisis)} disenos analizados; {len(legitimos)} dependen del sentido de una reaccion reversible, pero ese sentido es "
                        "termodinamicamente favorable (legitimo): " + "; ".join(_txt(r) for r in legitimos)), datos
        return OK, f"{len(analisis)} disenos analizados: ninguno depende del sentido de flujo de una reaccion reversible", datos
    if ctx.get("escaneo") or ctx.get("filas"):
        registrar(_ejecutar("10. Dependencia de la reversibilidad", reversibilidad))
    else:
        registrar(_omitido("10. Dependencia de la reversibilidad", "requiere los chequeos 6 o 7"))

    # ---- 11. Control de busqueda aleatoria (mismo presupuesto promedio que el GA) ----
    CONTROL_REPETICIONES = 5

    def control_aleatorio():
        filas = ctx.get("filas")
        if not filas:
            return OMITIDO, "requiere el chequeo 7 (busqueda multi-semilla)", {}
        evaluaciones = [f["evaluaciones_unicas"] for f in filas]
        if not evaluaciones:
            return OMITIDO, "sin datos de presupuesto del GA", {}
        presupuesto = round(statistics.mean(evaluaciones))
        k = mutaciones
        mejor_ga = max((f["fitness_minimo"] for f in filas), default=0.0)

        ejecuciones = []
        master = random.Random(1)
        for rep in range(CONTROL_REPETICIONES):
            rep_rng = random.Random(master.randint(0, 999999))
            with _silencio():
                res = me.busqueda_aleatoria(ctx["cfg"].copy(), quimico, k, presupuesto, rep_rng)
            ejecuciones.append({"repeticion": rep + 1, "fitness": res["fitness"],
                                "genes": list(res["genes_minimos"]),
                                "exito": res["fitness"] > ctx["linea_base"] + TOL,
                                "evaluaciones_unicas": res["evaluaciones_unicas"]})

        exitos = sum(1 for e in ejecuciones if e["exito"])
        tasa = exitos / len(ejecuciones)
        mejor = max(ejecuciones, key=lambda e: e["fitness"])
        datos = {"k": k, "presupuesto_evaluaciones": presupuesto,
                 "evaluaciones_ga_por_semilla": evaluaciones,
                 "repeticiones": CONTROL_REPETICIONES, "exitos": exitos,
                 "tasa_exito_aleatorio": tasa,
                 "mejor_fitness_aleatorio": mejor["fitness"],
                 "mejores_genes_aleatorio": mejor["genes"],
                 "fitness_mediano_aleatorio": statistics.median([e["fitness"] for e in ejecuciones]),
                 "linea_base_wt": ctx["linea_base"],
                 "mejor_fitness_ga": mejor_ga,
                 "ventaja_ga_sobre_aleatorio": mejor_ga - mejor["fitness"],
                 "ejecuciones": ejecuciones}
        det = (f"control aleatorio k={k}, presupuesto={presupuesto} evaluaciones unicas: "
               f"tasa de exito {100 * tasa:.0f} % ({exitos}/{len(ejecuciones)}), "
               f"mejor fitness aleatorio {mejor['fitness']:.4f} vs GA {mejor_ga:.4f} "
               f"(linea base WT {ctx['linea_base']:.4f})")
        return OK, det, datos
    if ctx.get("filas"):
        registrar(_ejecutar("11. Control de busqueda aleatoria", control_aleatorio))
    else:
        registrar(_omitido("11. Control de busqueda aleatoria", "requiere el chequeo 7"))

    # ---- 12. (opcional) Parejas exhaustivas: el mejor KO unico + cada gen del modelo ----
    def pareja_exhaustiva():
        res, base = ctx["escaneo"], ctx["linea_base"]
        g1, f1 = sorted(res.items(), key=lambda kv: (-kv[1], kv[0]))[0]
        if f1 <= base + TOL:
            return OMITIDO, "ningun KO unico supera la linea base: no hay pareja que ampliar", {}
        ev = evaluador_de("ia", ctx["cfg"], quimico, ctx["bio"], ctx["mu_min"])
        pares = {g: ev([g1, g]) for g in ctx["no_esenciales"] if g != g1}
        top = sorted(pares.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
        mejoran = sum(1 for f in pares.values() if f > f1 + TOL)
        mejor_g, mejor_f = top[0]
        mb = max((x["fitness_minimo"] for x in ctx.get("filas", [])), default=None)
        datos = {"gen_base": g1, "fitness_base": f1, "evaluadas": len(pares), "mejoran": mejoran,
                 "mejor_pareja": {"genes": [g1, mejor_g], "fitness": mejor_f}, "mejor_busqueda": mb,
                 "top10": [{"gen": g, "fitness": f, "fraccion_mu_wt": _fraccion_mu(ctx["cfg"], [g1, g], ctx["bio"], ctx["mu_wt"])}
                           for g, f in top]}
        det = (f"{len(pares)} parejas con {g1} (el mejor KO unico, {f1:.4f}); {mejoran} socios lo mejoran; mejor pareja = {g1} + {mejor_g} "
               f"= {mejor_f:.4f}. (Es el optimo entre las parejas que incluyen {g1}, no el optimo global de parejas.)")
        if mb is not None and mb < mejor_f - TOL:
            return AVISO, det + f" La busqueda ({mb:.4f}) NO alcanzo esa pareja: presupuesto insuficiente.", datos
        return OK, det, datos
    def parejas_exhaustivas_completas():
        filas = ctx.get("filas")
        if not filas:
            return OMITIDO, "requiere el chequeo 7 (busqueda multi-semilla)", {}
        with _silencio():
            res = me.escanear_parejas_completas(ctx["cfg"], quimico, ctx["bio"], ctx["mu_min"])
        mejor_ga = max((f["fitness_minimo"] for f in filas), default=0.0)
        mejor = res["mejor_pareja"]
        datos = {"evaluadas": res["evaluadas"], "pool": res["pool"], "linea_base_wt": res["linea_base"],
                 "umbral": res["umbral"], "superan_linea_base": res["superan_linea_base"],
                 "mejor_pareja": mejor, "top10": res["top10"], "mejor_busqueda": mejor_ga,
                 "parejas": res["parejas"]}
        det = (f"{res['evaluadas']:,} parejas (k=2) evaluadas sobre {res['pool']} genes no esenciales; "
               f"mejor pareja = {', '.join(mejor['genes'])} = {mejor['fitness']:.4f} "
               f"({res['superan_linea_base']} superan la linea base del WT). ")
        if mejor is not None and mejor["fitness"] > mejor_ga + TOL:
            det += f"La busqueda ({mejor_ga:.4f}) NO alcanzo el optimo exacto de parejas ({mejor['fitness']:.4f})."
            return AVISO, det, datos
        return OK, det + f"La busqueda iguala o supera el optimo exacto ({mejor_ga:.4f}).", datos
    if parejas:
        if ctx.get("escaneo"):
            registrar(_ejecutar("12. Parejas exhaustivas con el mejor KO unico", pareja_exhaustiva))
        else:
            registrar(_omitido("12. Parejas exhaustivas con el mejor KO unico", "requiere el escaneo de KO unicos (chequeo 6)"))

    if parejas_completas:
        if ctx.get("escaneo"):
            registrar(_ejecutar("13. Parejas exhaustivas completas (k=2)", parejas_exhaustivas_completas))
        else:
            registrar(_omitido("13. Parejas exhaustivas completas (k=2)", "requiere el escaneo de KO unicos (chequeo 6)"))

    # ---- 14. Comparacion con metodo exacto (OptKnock/MCS vs GA) ----
    def comparacion_exacto():
        filas = ctx.get("filas")
        if not filas:
            return OMITIDO, "requiere el chequeo 7 (busqueda multi-semilla)", {}
        mejor = max(filas, key=lambda f: f["fitness_minimo"])
        k = mutaciones
        with _silencio():
            cmp_res = me.comparar_con_metodo_exacto(
                ctx["cfg"], quimico, mejor["genes_minimos"], k,
                mu_min=ctx["mu_min"], gen_biomasa=ctx["bio"])
        ctx["comparacion_exacto"] = cmp_res
        gap = cmp_res["brecha_optimalidad"]
        datos = {"comparacion_exacto": cmp_res,
                 "genes_exactos": cmp_res["genes_exactos"], "fitness_exacto": cmp_res["fitness_exacto"],
                 "fitness_ga": cmp_res["fitness_ga"], "brecha_optimalidad": cmp_res["brecha_optimalidad"],
                 "metodo_exacto": cmp_res["metodo_exacto"]}
        if gap <= TOL:
            return OK, (f"el metodo exacto ({cmp_res['metodo_exacto']}) iguala al GA: "
                        f"{cmp_res['fitness_exacto']:.4f} = {cmp_res['fitness_ga']:.4f} mmol/gDW/h"), datos
        return AVISO, (f"brecha de optimalidad {gap:.4f} mmol/gDW/h: exacto {cmp_res['fitness_exacto']:.4f} "
                       f"({', '.join(cmp_res['genes_exactos'])}) vs GA {cmp_res['fitness_ga']:.4f} "
                       f"({', '.join(mejor['genes_minimos'])})"), datos
    if comparar_exacto:
        registrar(_ejecutar("14. Comparacion con metodo exacto", comparacion_exacto))

    parametros = {"semillas": semillas, "generaciones": generaciones, "poblacion": poblacion,
                  "mutaciones": mutaciones, "escaneo": escaneo, "parejas": parejas,
                  "parejas_completas": parejas_completas, "config_medios": config_medios,
                  "comparar_exacto": comparar_exacto, "workers": workers}
    if exportar_sbml:
        try:
            exitosas = [f for f in ctx.get("filas", []) if f.get("exito")]
            if exitosas:
                mejor = max(exitosas, key=lambda f: f["fitness_minimo"])
                ruta_sbml = os.path.join("reportes", f"cepa_{modelo_id}_{quimico}_{datetime.now():%Y%m%d_%H%M%S}.xml")
                me.exportar_cepa_sbml(
                    ctx["cfg"], mejor["genes_minimos"], ruta_sbml,
                    metadatos={"semilla": mejor["semilla"], "fitness": mejor["fitness_minimo"],
                               "quimico": quimico, "ambiente": ambiente,
                               "medio": ctx.get("nombre_medio"), "curacion": ctx.get("nombre_curacion"),
                               "version": me.__version__},
                )
                parametros["exportar_sbml"] = ruta_sbml
                print(f"\n[OK] Cepa disenada exportada a SBML: {ruta_sbml}")
        except Exception as e:  # noqa: BLE001
            print(f"\n[WARN] No se pudo exportar la cepa a SBML: {e}")
    return _cerrar(modelo_id, quimico, ambiente, checks, ctx, parametros, nombre_medio)


def _cerrar(modelo_id, quimico, ambiente, checks, ctx, parametros, nombre_medio):
    estados = [c["estado"] for c in checks]
    veredicto = "FALLO" if FALLO in estados else ("CON AVISOS" if AVISO in estados else "OK")
    resultado = {"fecha": datetime.now().isoformat(timespec="seconds"), "modelo": modelo_id, "quimico": quimico,
                 "ambiente": ambiente, "veredicto": veredicto, "parametros": parametros,
                 "linea_base_wt": ctx.get("linea_base"), "checks": checks,
                 "medio": nombre_medio or ctx.get("nombre_medio"),
                 "curacion": ctx.get("nombre_curacion")}
    if "cfg" in ctx and "bio" in ctx:
        try:
            resultado["proveniencia"] = me.construir_proveniencia(modelo_id, ctx["cfg"], ambiente, ctx.get("nombre_medio"),
                                                                  ctx["bio"], None, parametros,
                                                                  nombre_curacion=ctx.get("nombre_curacion"), curacion=ctx.get("curacion"),
                                                                  fallos=ctx.get("fallos"))
            if ctx.get("config_medios_usado"):
                resultado["proveniencia"].setdefault("medio", {})["origen"] = f"yaml:{ctx['config_medios_usado']}"
        except Exception as e:                                # noqa: BLE001
            resultado["proveniencia"] = {"error": f"{type(e).__name__}: {e}"}
    if ctx.get("comparacion_exacto") is not None:
        resultado["comparacion_exacto"] = ctx["comparacion_exacto"]
    return resultado


def escribir_reporte(resultado, directorio="reportes"):
    """Guarda el reporte en Markdown y JSON. Devuelve (ruta_md, ruta_json)."""
    os.makedirs(directorio, exist_ok=True)
    medio = resultado.get("medio") or ""
    curacion = resultado.get("curacion") or ""

    def _seguro(texto):
        return "".join(c if c.isalnum() or c in "-_" else "_" for c in str(texto))

    partes = ["auditoria", _seguro(resultado["modelo"]), _seguro(resultado["quimico"])]
    if medio:
        partes.append(_seguro(medio))
    if curacion:
        partes.append(_seguro(curacion))
    partes.append(datetime.now().strftime("%Y%m%d_%H%M%S"))
    nombre_base = "_".join(partes)

    base = os.path.join(directorio, nombre_base)
    n = 0
    candidato = base
    while os.path.exists(candidato + ".md") or os.path.exists(candidato + ".json"):
        n += 1
        candidato = base + f"_{n}"
    if n:
        base = candidato
    L = [f"# Auditoria de MetaboEngineer Pro: {resultado['modelo']} -> {resultado['quimico']}", "",
         f"- Fecha: {resultado['fecha']}", f"- Ambiente: {resultado['ambiente']}",
         f"- **Veredicto: {resultado['veredicto']}**", ""]
    prov = resultado.get("proveniencia")
    if prov and "error" not in prov:
        L += ["## Entorno y proveniencia", "",
              f"- Herramienta v{prov['version_herramienta']} | Python {prov['entorno']['python']} | cobra {prov['entorno']['cobra']} | solver {prov['solver']}",
              f"- Modelo: {prov['modelo']['id']} (sha256 {str(prov['modelo']['sha256'])[:16]}...), {prov['modelo']['genes']} genes",
              f"- Medio: {prov['medio']['nombre']} ({len(prov['medio']['efectivo'])} intercambios con captacion)",
              f"- Crecimiento: mu(WT) = {prov['crecimiento']['mu_wt']:.4f}; minimo exigido a un diseno = "
              f"{prov['crecimiento']['mu_minimo_exigido']:.4f} ({prov['crecimiento']['fraccion_minima']:.0%} del WT)",
              f"- Chequeos no verificados: {len(prov.get('fallos') or [])}", ""]
    L += ["## Chequeos", "", "| # | Chequeo | Estado | Detalle | Tiempo (s) |", "|---|---|---|---|---|"]
    for i, c in enumerate(resultado["checks"], 1):
        L.append(f"| {i} | {c['nombre']} | **{c['estado']}** | {c['detalle']} | {c['segundos']} |")
    L.append("")
    for c in resultado["checks"]:
        d = c["datos"]
        if c["nombre"].startswith("6.") and d.get("top10"):
            L += ["## Mejores knockouts unicos", "", "| Gen | Fitness (mmol/gDW/h) |", "|---|---|"]
            L += [f"| {t['gen']} | {t['fitness']:.4f} |" for t in d["top10"]]
            L += ["", "Niveles de fitness mas frecuentes: " + ", ".join(f"{n['fitness']} ({n['genes']} genes)" for n in d["niveles_mas_frecuentes"]), ""]
        if c["nombre"].startswith("10.") and d.get("analisis"):
            L += ["## Dependencia de la reversibilidad", "",
                  "| Diseno | Mejora sobre el WT | Reaccion reversible eliminada | Flujo WT | Linea base si irreversible | Mejora si irreversible | Persistencia | DG' escrito (kJ/mol) | Sentido del WT |",
                  "|---|---|---|---|---|---|---|---|---|"]
            for r in d["analisis"]:
                if not r["reacciones"]:
                    L.append(f"| {'+'.join(r['genes'])} | {r['mejora']:+.2f} | (ninguna reversible) | - | - | - | - | - | - |")
                for x in r["reacciones"]:
                    dg = "-" if x.get("dg_prima_escrita") is None else f"{x['dg_prima_escrita']:+.1f}"
                    L.append(f"| {'+'.join(r['genes'])} | {r['mejora']:+.2f} | {x['reaccion']} | {x['flujo_wt']:+.2f} | "
                             f"{x['linea_base_si_irreversible']:.2f} | {x['mejora_si_irreversible']:+.2f} | {100 * x['persistencia']:.0f} % | "
                             f"{dg} | {x.get('veredicto') or '-'} |")
            L.append("")
        if c["nombre"].startswith("11.") and d:
            L += ["## Control de busqueda aleatoria", "",
                  f"- Genes a apagar (k): {d['k']} | presupuesto (promedio del GA): {d['presupuesto_evaluaciones']} evaluaciones unicas",
                  f"- Repeticiones: {d['repeticiones']} | tasa de exito aleatoria: {100 * d['tasa_exito_aleatorio']:.0f} % ({d['exitos']}/{d['repeticiones']})",
                  f"- Mejor fitness aleatorio: {d['mejor_fitness_aleatorio']:.4f} | mejor fitness GA: {d['mejor_fitness_ga']:.4f} | linea base WT: {d['linea_base_wt']:.4f}",
                  f"- Genes del mejor control aleatorio: {', '.join(d['mejores_genes_aleatorio']) or '-'}", ""]
        if c["nombre"].startswith("12.") and d.get("top10"):
            L += [f"## Parejas exhaustivas con {d['gen_base']}", "", "| Socio | Fitness | mu / mu(WT) |", "|---|---|---|"]
            L += [f"| {t['gen']} | {t['fitness']:.4f} | {t['fraccion_mu_wt']:.2f} |" for t in d["top10"]]
            L.append("")
        if c["nombre"].startswith("13.") and d:
            L += ["## Parejas exhaustivas completas (k=2)", "",
                  f"- Pares evaluados: {d['evaluadas']:,} (k=2 sobre {d['pool']} genes no esenciales)",
                  f"- Linea base WT: {d['linea_base_wt']:.4f} | umbral de mejora: {d['umbral']:.4f}",
                  f"- Parejas que superan la linea base: {d['superan_linea_base']}",
                  f"- Mejor pareja (optimo exacto): {', '.join(d['mejor_pareja']['genes'])} = {d['mejor_pareja']['fitness']:.4f}",
                  f"- Mejor diseno encontrado por la busqueda (GA): {d['mejor_busqueda']:.4f}", ""]
            if d.get("top10"):
                L += ["| Pareja | Fitness | Supera linea base |", "|---|---|---|"]
                L += [f"| { '+'.join(t['genes']) } | {t['fitness']:.4f} | {'si' if t['fitness'] > d['umbral'] else 'no'} |" for t in d["top10"]]
                L.append("")
        if c["nombre"].startswith("14.") and d.get("comparacion_exacto"):
            x = d["comparacion_exacto"]
            L += ["## Comparacion con metodo exacto", "",
                  f"- Metodo exacto: {x['metodo_exacto']}",
                  f"- Genes exactos (k={len(x['genes_exactos'])}): {', '.join(x['genes_exactos']) or '-'}",
                  f"- Fitness exacto: {x['fitness_exacto']:.4f} mmol/gDW/h",
                  f"- Fitness GA: {x['fitness_ga']:.4f} mmol/gDW/h",
                  f"- Brecha de optimalidad (exacto - GA): {x['brecha_optimalidad']:+.4f} mmol/gDW/h", ""]
        if c["nombre"].startswith("7.") and d.get("por_semilla"):
            lo, hi = d["ic95_tasa_exito"]
            L += ["## Busqueda por semilla", "",
                  f"Tasa de exito (supera la linea base del WT = {d['linea_base_wt']:.4f}): {d['exitosas']}/{d['semillas']} = "
                  f"{100 * d['tasa_exito']:.1f} % (IC 95 % de Wilson: {100 * lo:.1f}-{100 * hi:.1f} %).", "",
                  "| Semilla | Fitness busqueda | Genes minimos | Fitness minimo | Mejora vs WT | mu / mu(WT) |", "|---|---|---|---|---|---|"]
            for f in d["por_semilla"]:
                mu = "-" if f["fraccion_mu_wt"] is None else f"{f['fraccion_mu_wt']:.2f}"
                L.append(f"| {f['semilla']} | {f['fitness_busqueda']:.4f} | {', '.join(f['genes_minimos']) or '-'} | {f['fitness_minimo']:.4f} | {f['mejora_sobre_wt']:+.4f} | {mu} |")
            L.append("")
    with open(base + ".md", "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    with open(base + ".json", "w", encoding="utf-8") as f:
        json.dump(resultado, f, indent=2, default=lambda o: float(o) if hasattr(o, "__float__") else str(o))
    return base + ".md", base + ".json"


def _chk(res, prefijo):
    return next((c for c in res["checks"] if c["nombre"].startswith(prefijo)), None)


def comparar_medios(modelo_id, quimico, ambiente, nombres, progreso=None, **kw):
    """Ejecuta la auditoria completa en cada medio de `nombres` y devuelve la lista de resultados (uno por medio)."""
    resultados = []
    for nombre in nombres:
        if progreso:
            progreso(f"\n=== Medio '{nombre}' ===")
        res = auditar(modelo_id, quimico, ambiente, nombre, progreso=progreso, **kw)
        res["medio"] = nombre
        resultados.append(res)
    return resultados


def genes_robustos(resultados):
    """Knockouts unicos que superan la linea base del WT en TODOS los medios: {gen: {medio: fitness}}."""
    conjuntos, por_medio = [], {}
    for r in resultados:
        c6 = _chk(r, "6.")
        if not c6 or "superan" not in c6["datos"]:
            return {}                                          # un medio sin escaneo: no se puede afirmar nada
        por_medio[r["medio"]] = c6["datos"]["superan"]
        conjuntos.append(set(c6["datos"]["superan"]))
    comunes = set.intersection(*conjuntos) if conjuntos else set()
    return {g: {m: por_medio[m][g] for m in por_medio} for g in sorted(comunes)}


def _resumen_medio(res):
    c2, c5, c6, c7, c10 = _chk(res, "2."), _chk(res, "5."), _chk(res, "6."), _chk(res, "7."), _chk(res, "10.")
    fila = {"medio": res["medio"], "veredicto": res["veredicto"], "mu_wt": c2["datos"].get("mu_wt") if c2 else None,
            "linea_base_wt": res.get("linea_base_wt"), "esenciales": c5["datos"].get("esenciales") if c5 else None,
            "superan_linea_base": None, "mejor_ko_unico": None, "busqueda": None,
            "reversibilidad_marcados": (c10["datos"].get("disenos_marcados") if c10 and c10["datos"] else None),
            "reversibilidad_analizados": (c10["datos"].get("disenos_analizados") if c10 and c10["datos"] else None)}
    if c6 and c6["datos"].get("top10") is not None:
        fila["superan_linea_base"] = c6["datos"]["superan_linea_base"]
        fila["mejor_ko_unico"] = c6["datos"]["top10"][0] if c6["datos"]["top10"] else None
    if c7 and c7["datos"].get("por_semilla"):
        d = c7["datos"]
        mejor = max(d["por_semilla"], key=lambda f: f["fitness_minimo"])
        niveles = Counter(round(f["fitness_minimo"], 1) for f in d["por_semilla"] if f["exito"]).most_common(3)
        fila["busqueda"] = {"exitosas": d["exitosas"], "semillas": d["semillas"], "ic95": d["ic95_tasa_exito"],
                            "mejor": {"genes": mejor["genes_minimos"], "fitness": mejor["fitness_minimo"],
                                      "fraccion_mu_wt": mejor["fraccion_mu_wt"]},
                            "niveles_frecuentes": [{"fitness": v, "semillas": n} for v, n in niveles]}
    return fila


def escribir_comparacion(resultados, modelo_id, quimico, directorio="reportes"):
    """Tabla comparativa entre medios (Markdown + JSON). Devuelve (ruta_md, ruta_json)."""
    os.makedirs(directorio, exist_ok=True)
    base = os.path.join(directorio, f"comparacion_medios_{modelo_id}_{quimico}_{datetime.now():%Y%m%d_%H%M%S}")
    filas = [_resumen_medio(r) for r in resultados]
    robustos = genes_robustos(resultados)
    L = [f"# Comparacion de medios: {modelo_id} -> {quimico}", "",
         f"- Fecha: {datetime.now().isoformat(timespec='seconds')} | Ambiente: {resultados[0]['ambiente']}",
         f"- Semillas por medio: {resultados[0]['parametros'].get('semillas', '?')} | "
         f"generaciones {resultados[0]['parametros'].get('generaciones', '?')}, poblacion {resultados[0]['parametros'].get('poblacion', '?')}",
         "", "## Resumen por medio", "",
         "| Medio | mu(WT) | Linea base WT | Esenciales | KO unicos > base | Mejor KO unico | Exito busqueda (IC 95 %) | Mejor diseno (busqueda) | mu/mu(WT) | Disenos que dependen de reversibilidad |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for f in filas:
        b = f["busqueda"]
        ko = f["mejor_ko_unico"]
        L.append("| {m} | {mu} | {lb} | {es} | {sp} | {ko} | {ex} | {md} | {fr} | {rv} |".format(
            rv="-" if f["reversibilidad_marcados"] is None else f"{f['reversibilidad_marcados']}/{f['reversibilidad_analizados']}",
            m=f["medio"], mu="-" if f["mu_wt"] is None else f"{f['mu_wt']:.4f}",
            lb="-" if f["linea_base_wt"] is None else f"{f['linea_base_wt']:.4f}",
            es="-" if f["esenciales"] is None else f["esenciales"],
            sp="-" if f["superan_linea_base"] is None else f["superan_linea_base"],
            ko="-" if not ko else f"{ko['gen']} = {ko['fitness']:.2f}",
            ex="-" if not b else f"{b['exitosas']}/{b['semillas']} ({100 * b['ic95'][0]:.0f}-{100 * b['ic95'][1]:.0f} %)",
            md="-" if not b else f"{', '.join(b['mejor']['genes'])} = {b['mejor']['fitness']:.2f}",
            fr="-" if not b or b["mejor"]["fraccion_mu_wt"] is None else f"{b['mejor']['fraccion_mu_wt']:.2f}"))
    L += ["", "## Knockouts unicos que superan la linea base en TODOS los medios", ""]
    if robustos:
        medios_ = [f["medio"] for f in filas]
        L += ["| Gen | " + " | ".join(medios_) + " |", "|---|" + "---|" * len(medios_)]
        L += [f"| {g} | " + " | ".join(f"{v[m]:.2f}" for m in medios_) + " |" for g, v in robustos.items()]
    else:
        L.append("Ninguno (o algun medio se ejecuto sin escaneo de KO unicos).")
    L += ["", "## Niveles de fitness mas frecuentes en la busqueda (semillas exitosas)", ""]
    for f in filas:
        if f["busqueda"]:
            L.append(f"- **{f['medio']}**: " + ", ".join(f"{n['fitness']} ({n['semillas']} semillas)" for n in f["busqueda"]["niveles_frecuentes"]))
    with open(base + ".md", "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    with open(base + ".json", "w", encoding="utf-8") as fh:
        json.dump({"modelo": modelo_id, "quimico": quimico, "resumen": filas, "genes_robustos": robustos,
                   "resultados_completos": resultados}, fh, indent=2,
                  default=lambda o: float(o) if hasattr(o, "__float__") else str(o))
    return base + ".md", base + ".json"


def main(argv=None):
    p = argparse.ArgumentParser(prog="auditoria.py", description="Auditoria de MetaboEngineer Pro sobre un modelo y un producto.")
    p.add_argument("-m", "--modelo", required=True)
    p.add_argument("-q", "--quimico", required=True, help="ID del intercambio del producto, p. ej. EX_ac_e")
    p.add_argument("--ambiente", choices=["aerobio", "anaerobio"], default="anaerobio")
    p.add_argument("--medio", default=None, help="Nombre de un medio definido en medios.py")
    p.add_argument("--curacion", default=None, help="Nombre de una curacion de reacciones definida en medios.py (opcional)")
    p.add_argument("--medios", default=None, help="Compara varios medios: lista separada por comas o 'todos' (los de medios.py)")
    p.add_argument("--semillas", type=int, default=10)
    p.add_argument("--generaciones", type=int, default=10)
    p.add_argument("--poblacion", type=int, default=20)
    p.add_argument("--mutaciones", type=int, default=4)
    p.add_argument("--sin-escaneo", action="store_true", help="Omite el escaneo exhaustivo de KO unicos")
    p.add_argument("--parejas", action="store_true", help="Anade el escaneo exhaustivo de parejas (mejor KO unico + cada gen)")
    p.add_argument("--parejas-completas", action="store_true", help="Anade el escaneo exhaustivo de parejas k=2 (optimo real de k=2) y lo compara con la busqueda (GA)")
    p.add_argument("--sensibilidad", action="store_true", help="Ejecuta analisis de sensibilidad sobre el mejor diseno")
    p.add_argument("--config-medios", default=None, help="Ruta a un YAML con medios y curaciones personalizados (config/medios_personalizados.yaml).")
    p.add_argument("--comparar-exacto", action="store_true", help="Compara el mejor diseno de la busqueda con el optimo exacto de k knockouts (straindesign si esta instalado, optknock_exacto acotado en caso contrario).")
    p.add_argument("--workers", type=int, default=1, help="Ejecuta las semillas en paralelo con ProcessPoolExecutor cuando > 1 (determinismo por semilla).")
    p.add_argument("--exportar-sbml", action="store_true", help="Exporta la mejor cepa disenada a SBML en reportes/.")
    a = p.parse_args(argv)

    mostrar = lambda c: print(c) if isinstance(c, str) else print(f"[{c['estado']:^8}] {c['nombre']} ({c['segundos']} s)\n           {c['detalle']}")
    if a.medios:
        disponibles = _medios.listar_medios(a.modelo)
        nombres = disponibles if a.medios.strip().lower() == "todos" else [n.strip() for n in a.medios.split(",") if n.strip()]
        if not disponibles or not nombres or any(n not in disponibles for n in nombres):
            print(f"[ERROR] Medios no validos para '{a.modelo}'. Definidos en medios.py: {', '.join(disponibles) or '(ninguno)'}", file=sys.stderr)
            return 2
        print(f"COMPARACION DE MEDIOS: {a.modelo} -> {a.quimico} ({a.ambiente}), {len(nombres)} medios x {a.semillas} semillas")
        resultados = comparar_medios(a.modelo, a.quimico, a.ambiente, nombres, progreso=mostrar, semillas=a.semillas,
                                     generaciones=a.generaciones, poblacion=a.poblacion, mutaciones=a.mutaciones,
                                      escaneo=not a.sin_escaneo, parejas=a.parejas, parejas_completas=a.parejas_completas,
                                     nombre_curacion=a.curacion, config_medios=a.config_medios,
                                     comparar_exacto=a.comparar_exacto, workers=a.workers,
                                     exportar_sbml=a.exportar_sbml)
        for r in resultados:
            escribir_reporte(r)
        md, js = escribir_comparacion(resultados, a.modelo, a.quimico)
        print("\nVEREDICTOS: " + ", ".join(f"{r['medio']}={r['veredicto']}" for r in resultados))
        print(f"Tabla comparativa: {md}\nDatos:            {js}")
        return 1 if any(r["veredicto"] == "FALLO" for r in resultados) else 0

    print(f"AUDITORIA: {a.modelo} -> {a.quimico} ({a.ambiente}), {a.semillas} semillas\n")
    res = auditar(a.modelo, a.quimico, a.ambiente, a.medio, a.semillas, a.generaciones, a.poblacion, a.mutaciones,
                   escaneo=not a.sin_escaneo, parejas=a.parejas, parejas_completas=a.parejas_completas, progreso=mostrar, nombre_curacion=a.curacion,
                   config_medios=a.config_medios, comparar_exacto=a.comparar_exacto, workers=a.workers,
                   exportar_sbml=a.exportar_sbml)
    md, js = escribir_reporte(res)
    print(f"\nVEREDICTO: {res['veredicto']}\nReporte: {md}\nDatos:   {js}")
    return 1 if res["veredicto"] == "FALLO" else 0


if __name__ == "__main__":
    sys.exit(main())
