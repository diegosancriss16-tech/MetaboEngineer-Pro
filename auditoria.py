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
import statistics
import sys
import time
import warnings
from collections import Counter
from datetime import datetime
from types import SimpleNamespace

import metabo_engineer as me
from cli_experto import evaluador_de, metodo_ia
from medios import obtener_medio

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


def auditar(modelo_id, quimico, ambiente="anaerobio", nombre_medio=None, semillas=10, generaciones=10,
            poblacion=20, mutaciones=4, escaneo=True, modelo=None, progreso=None):
    """Ejecuta la auditoria completa y devuelve un dict con los chequeos, los datos y el veredicto.

    `modelo` permite inyectar un modelo ya cargado (pruebas); si es None se carga con cargar_modelo_universal.
    `progreso` es una funcion opcional que recibe cada chequeo al terminar (para mostrarlo en vivo).
    """
    ctx = {}                                   # estado compartido entre chequeos
    checks = []

    def registrar(chk):
        checks.append(chk)
        if progreso:
            progreso(chk)
        return chk

    # ---- 1. Carga e integridad del modelo ----
    def carga():
        m = modelo if modelo is not None else me.cargar_modelo_universal(modelo_id)[0]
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
        nombre, med = obtener_medio(modelo_id, nombre_medio)
        ctx["nombre_medio"] = nombre
        with _silencio():
            ctx["cfg"] = me.configurar_ambiente(ctx["base"], ambiente, medio=med, nombre_medio=nombre)
        ctx["mu_wt"] = me.crecimiento_wt(ctx["cfg"], ctx["bio"])
        n = len(me.medio_efectivo(ctx["cfg"]))
        return OK, f"medio '{nombre or 'del archivo SBML'}', mu(WT) = {ctx['mu_wt']:.4f} h-1, {n} intercambios con captacion", \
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
            no_esenciales = set(me.obtener_genes_no_esenciales(cfg, bio))
        esenciales_herramienta = set(todos) - no_esenciales
        umbral = ctx["mu_wt"] * me.UMBRAL_LETALIDAD_RELATIVA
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
    esen_chk = registrar(_ejecutar("5. Esencialidad (cruce independiente)", esencialidad) if wt_ok
                         else _omitido("5. Esencialidad (cruce independiente)", "el WT no es viable"))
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
        acoplados = {g: f for g, f in viables.items() if f > base + TOL}
        top = sorted(acoplados.items(), key=lambda kv: (-kv[1], kv[0]))[:10]
        niveles = Counter(round(f, 4) for f in acoplados.values()).most_common(5)
        datos = {"evaluados": len(res), "viables": len(viables), "linea_base_wt": base, "superan_linea_base": len(acoplados),
                 "top10": [{"gen": g, "fitness": f} for g, f in top],
                 "niveles_mas_frecuentes": [{"fitness": v, "genes": n} for v, n in niveles]}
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
    def una_semilla(seed):
        args = SimpleNamespace(mutaciones=mutaciones, generaciones=generaciones, poblacion=poblacion, seed=seed)
        with _silencio():
            mejor = metodo_ia(ctx["cfg"].copy(), quimico, args)
        ev = evaluador_de("ia", ctx["cfg"], quimico, ctx["bio"], ctx["mu_min"])
        exito = mejor["fitness"] > ctx["linea_base"] + TOL
        minimos = me.minimizar_diseno(mejor["genes"], ev) if exito else list(mejor["genes"])
        fit_min = ev(minimos) if exito else mejor["fitness"]
        return {"semilla": seed, "fitness_busqueda": mejor["fitness"], "genes_busqueda": list(mejor["genes"]),
                "genes_minimos": minimos, "fitness_minimo": fit_min,
                "exito": exito, "mejora_sobre_wt": (fit_min - ctx["linea_base"]) if exito else 0.0,
                "fraccion_mu_wt": _fraccion_mu(ctx["cfg"], minimos, ctx["bio"], ctx["mu_wt"]) if exito else None}

    def busqueda():
        filas, errores = [], []
        for s in range(1, semillas + 1):
            try:
                filas.append(una_semilla(s))
            except Exception as e:                            # noqa: BLE001 - una semilla fallida no tumba las demas
                errores.append({"semilla": s, "error": f"{type(e).__name__}: {e}"})
        ctx["filas"] = filas
        if not filas:
            return FALLO, f"todas las semillas fallaron (p. ej. {errores[0]['error'] if errores else 'sin detalle'})", {"errores": errores}
        exitosas = [f for f in filas if f["exito"]]
        valores = [f["fitness_minimo"] if f["exito"] else ctx["linea_base"] for f in filas]
        disenos = Counter(tuple(sorted(f["genes_minimos"])) for f in exitosas)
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
        otra = una_semilla(primera["semilla"])
        iguales = (otra["genes_busqueda"] == primera["genes_busqueda"]
                   and abs(otra["fitness_busqueda"] - primera["fitness_busqueda"]) <= TOL)
        if iguales:
            return OK, f"la semilla {primera['semilla']} repetida da exactamente el mismo diseno y fitness", {}
        return FALLO, f"la semilla {primera['semilla']} dio resultados distintos en dos ejecuciones", {"primera": primera, "segunda": otra}
    if ctx.get("filas"):
        registrar(_ejecutar("9. Reproducibilidad", reproducibilidad))
    else:
        registrar(_omitido("9. Reproducibilidad", "requiere el chequeo 7"))

    parametros = {"semillas": semillas, "generaciones": generaciones, "poblacion": poblacion,
                  "mutaciones": mutaciones, "escaneo": escaneo}
    return _cerrar(modelo_id, quimico, ambiente, checks, ctx, parametros, nombre_medio)


def _cerrar(modelo_id, quimico, ambiente, checks, ctx, parametros, nombre_medio):
    estados = [c["estado"] for c in checks]
    veredicto = "FALLO" if FALLO in estados else ("CON AVISOS" if AVISO in estados else "OK")
    resultado = {"fecha": datetime.now().isoformat(timespec="seconds"), "modelo": modelo_id, "quimico": quimico,
                 "ambiente": ambiente, "veredicto": veredicto, "parametros": parametros,
                 "linea_base_wt": ctx.get("linea_base"), "checks": checks}
    if "cfg" in ctx and "bio" in ctx:
        try:
            resultado["proveniencia"] = me.construir_proveniencia(modelo_id, ctx["cfg"], ambiente, ctx.get("nombre_medio"),
                                                                  ctx["bio"], None, parametros)
        except Exception as e:                                # noqa: BLE001
            resultado["proveniencia"] = {"error": f"{type(e).__name__}: {e}"}
    return resultado


def escribir_reporte(resultado, directorio="reportes"):
    """Guarda el reporte en Markdown y JSON. Devuelve (ruta_md, ruta_json)."""
    os.makedirs(directorio, exist_ok=True)
    base = os.path.join(directorio, f"auditoria_{resultado['modelo']}_{resultado['quimico']}_{datetime.now():%Y%m%d_%H%M%S}")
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
              f"{prov['crecimiento']['mu_minimo_exigido']:.4f} ({prov['crecimiento']['fraccion_minima']:.0%} del WT)", ""]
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


def main(argv=None):
    warnings.filterwarnings("ignore")
    p = argparse.ArgumentParser(prog="auditoria.py", description="Auditoria de MetaboEngineer Pro sobre un modelo y un producto.")
    p.add_argument("-m", "--modelo", required=True)
    p.add_argument("-q", "--quimico", required=True, help="ID del intercambio del producto, p. ej. EX_ac_e")
    p.add_argument("--ambiente", choices=["aerobio", "anaerobio"], default="anaerobio")
    p.add_argument("--medio", default=None, help="Nombre de un medio definido en medios.py")
    p.add_argument("--semillas", type=int, default=10)
    p.add_argument("--generaciones", type=int, default=10)
    p.add_argument("--poblacion", type=int, default=20)
    p.add_argument("--mutaciones", type=int, default=4)
    p.add_argument("--sin-escaneo", action="store_true", help="Omite el escaneo exhaustivo de KO unicos")
    a = p.parse_args(argv)

    print(f"AUDITORIA: {a.modelo} -> {a.quimico} ({a.ambiente}), {a.semillas} semillas\n")
    mostrar = lambda c: print(f"[{c['estado']:^8}] {c['nombre']} ({c['segundos']} s)\n           {c['detalle']}")
    res = auditar(a.modelo, a.quimico, a.ambiente, a.medio, a.semillas, a.generaciones, a.poblacion, a.mutaciones,
                  escaneo=not a.sin_escaneo, progreso=mostrar)
    md, js = escribir_reporte(res)
    print(f"\nVEREDICTO: {res['veredicto']}\nReporte: {md}\nDatos:   {js}")
    return 1 if res["veredicto"] == "FALLO" else 0


if __name__ == "__main__":
    sys.exit(main())
