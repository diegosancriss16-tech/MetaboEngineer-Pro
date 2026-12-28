"""Benchmark comparativo cameo / straindesign / MetaboEngineer-Pro (Protocolo Seccion B)."""
import argparse
import json
import os
import sys
import time
from datetime import datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import metabo_engineer as me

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
}


def linea_base(modelo, producto, ambiente, medio, curacion):
    if curacion:
        modelo = me.curar_modelo(modelo, curacion) if hasattr(me, "curar_modelo") else modelo
    lb = me.linea_base_wt(modelo, producto, "BIOMASS_Ec_iML1515_core_75p37M" if "iML" in getattr(modelo, "id", "") else "BIOMASS_Cdifficile_iCN900")
    return modelo, lb


def juez_unico(disenos, modelo, producto, biomasa, lb, mu_min):
    out = []
    for d in disenos:
        try:
            r = me.evaluar_bacteria(modelo, list(d), producto, biomasa, mu_min=mu_min)
            out.append({"genes": list(d), "produccion": r.get("produccion"), "mu": r.get("mu"), "valido": r.get("valido", True)})
        except Exception as e:
            out.append({"genes": list(d), "error": repr(e), "valido": False})
    return out


def generar_reporte(resultados, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    json_path = os.path.join(out_dir, f"comparacion_{ts}.json")
    md_path = os.path.join(out_dir, f"comparacion_{ts}.md")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(resultados, f, indent=2, default=str)
    lines = ["# Comparacion de herramientas", "", "| Herramienta | Tasa > base | Fraccion rev-artefacto | Mejor produccion | Reproducibilidad | Tiempo (s) |", "|---|---|---|---|---|---|"]
    for r in resultados:
        lines.append(f"| {r.get('herramienta')} | {r.get('tasa_mayor_base')} | {r.get('frac_rev_artefacto')} | {r.get('mejor_produccion')} | {r.get('reproducibilidad')} | {r.get('tiempo_s')} |")
    with open(md_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    return json_path, md_path


def run_escenario(nombre, semillas, k_heur=4, k_exact=2):
    cfg = ESCENARIOS[nombre]
    modelo_path = os.path.join(ROOT, cfg["modelo"])
    resultados = []
    for medio in cfg["medios"]:
        for cur in cfg["curaciones"]:
            modelo = me.cargar_modelo_universal(modelo_path)[0]
            biomasa = "BIOMASS_Ec_iML1515_core_75p37M" if "iML" in cfg["modelo"] else "BIOMASS_Cdifficile_iCN900"
            modelo, lb = linea_base(modelo, cfg["producto"], cfg["ambiente"], medio, cur)
            mu_wt = lb["mu_wt"] if isinstance(lb, dict) else lb
            mu_min = 0.1 * mu_wt
            # cameo OptGene
            t0 = time.time()
            disenos_cameo = []
            if CAMEO_OK:
                for s in range(1, semillas + 1):
                    print(f"[cameo semilla {s}/{semillas}]...", flush=True)
                    try:
                        # best-effort invocation
                        res = cameo.optimize(modelo, target=cfg["producto"], max_evaluations=1000)
                        if res is not None:
                            disenos_cameo.append(res)
                    except Exception:
                        pass
            t_cameo = time.time() - t0
            resultados.append({"herramienta": "cameo", "escenario": nombre, "medio": medio, "curacion": cur, "disenos": disenos_cameo, "tiempo_s": t_cameo})
            # StrainDesign
            print("[StrainDesign]...", flush=True)
            t0 = time.time()
            disenos_sd = []
            if STRAINDESIGN_OK:
                try:
                    import cobra
                    m = cobra.io.read_sbml_model(modelo_path)
                    module = sd.SDModule(m, "optknock", inner_objective=biomasa, outer_objective=cfg["producto"])
                    sols = sd.compute_strain_designs(m, sd_modules=[module], max_cost=k_exact, time_limit=60, gene_kos=True, compress=True)
                    disenos_sd = list(getattr(sols, "gene_sd", []) or [])
                except Exception:
                    pass
            t_sd = time.time() - t0
            resultados.append({"herramienta": "StrainDesign", "escenario": nombre, "medio": medio, "curacion": cur, "disenos": disenos_sd, "tiempo_s": t_sd})
            # MetaboEngineer GA
            t0 = time.time()
            disenos_me = []
            for s in range(1, semillas + 1):
                print(f"[MetaboEngineer semilla {s}/{semillas}]...", flush=True)
                import random
                rng = random.Random(s)
                try:
                    d = me.buscar_diseno(modelo, cfg["producto"], k=k_heur, generaciones=5, poblacion=10, rng=rng)
                    if d:
                        disenos_me.append(d)
                except Exception:
                    pass
            try:
                p = me.escanear_parejas_completas(modelo, cfg["producto"], gen_biomasa=biomasa, mu_min=mu_min, max_combinaciones=1_000_000)
                disenos_me.extend(p or [])
            except Exception:
                pass
            t_me = time.time() - t0
            resultados.append({"herramienta": "MetaboEngineer-Pro", "escenario": nombre, "medio": medio, "curacion": cur, "disenos": disenos_me, "tiempo_s": t_me})
    return resultados


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--escenario", choices=["icn900", "iml1515", "todos"], default="todos")
    ap.add_argument("--semillas", type=int, default=10)
    args = ap.parse_args()
    escenarios = ["icn900", "iml1515"] if args.escenario == "todos" else [args.escenario]
    all_res = []
    out_dir = os.path.join(ROOT, "resultados", "comparacion_herramientas")
    for e in escenarios:
        all_res.extend(run_escenario(e, args.semillas))
        # save report immediately after each scenario
        generar_reporte(all_res, out_dir)
        print("OK", out_dir, flush=True)


if __name__ == "__main__":
    main()
